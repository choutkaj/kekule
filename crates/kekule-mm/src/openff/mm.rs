//! Lowering of an OpenFF parameterization to a `kekule-mm` system.

use std::fmt;

use crate::{
    DistanceConstraint, FourierTerm, HarmonicAngle, HarmonicBond, MmParameter, MmSystem,
    MmSystemError, PeriodicTorsion, ScaledPair, SigmaMixing,
};
use kekule::topology::{InstanceAtomId, Topology, TopologyAtomIndex};
use kekule::units::MolarEnergy;

use crate::openff::{
    ElectrostaticsMethod, OpenffError, OpenffErrorKind, ParameterAssignment, ParameterizedTopology,
    TorsionParameter, VdwMethod,
};

impl ParameterizedTopology {
    /// Lowers the assignment to a molecular-mechanics system of the same
    /// topology, which [`MmPotential`](crate::MmPotential) evaluates.
    ///
    /// The system is SMIRNOFF's vacuum, nonperiodic Hamiltonian: harmonic
    /// bonds and angles; proper and improper torsions whose Fourier terms
    /// carry `k / idivf`, the three trefoil terms of each improper included;
    /// Lennard-Jones with Lorentz-Berthelot mixing and no cutoff; and Coulomb
    /// with the assigned charges. Pair exceptions whose two scales are both
    /// zero become exclusions, and the others scaled pairs. Constraints
    /// become distance constraints, which evaluation does not apply. Masses
    /// are the topology's standard atomic weights.
    ///
    /// Each list keeps the order of this result: `system.bonds()[i]` is
    /// [`Self::bonds`]`()[i]`, and likewise for the harmonic angles, the
    /// proper and improper torsions, and the constraints, so rule identities
    /// stay readable here by index.
    ///
    /// # Errors
    ///
    /// An [`OpenffError`] of kind [`OpenffErrorKind::Conversion`]:
    ///
    /// - unless the nonperiodic methods are `no-cutoff` vdW and Coulomb;
    /// - for a torsion term whose `idivf` is zero;
    /// - for a term naming an atom outside the topology;
    /// - for a parameter that is not finite, or an assignment inconsistent
    ///   with its topology, with the [`MmSystemError`] as the source.
    ///
    /// # Example
    ///
    /// A water structure with a stretched bond. All nonbonded pairs of water
    /// are 1-2 or 1-3 exceptions, which SMIRNOFF scales to zero, so only the
    /// bond term remains.
    ///
    /// ```
    /// use kekule::{math::Point3, smiles, structure::{Structure, Positions}};
    /// use kekule_mm::MmPotential;
    /// use kekule_mm::openff::{ChargeMethod, ForceField};
    /// use kekule_potentials::{ComponentKey, Potential};
    ///
    /// let force_field = ForceField::from_offxml(
    ///     r#"<SMIRNOFF version="0.3" aromaticity_model="OEAroModel_MDL">
    /// <Bonds version="0.4">
    ///   <Bond smirks="[#8:1]-[#1:2]" length="1*nanometer" k="2*kilojoule_per_mole/nanometer**2"/>
    /// </Bonds>
    /// <Angles version="0.3">
    ///   <Angle smirks="[#1:1]-[#8:2]-[#1:3]" angle="90*degree" k="0*kilojoule_per_mole/radian**2"/>
    /// </Angles>
    /// <ProperTorsions version="0.4"/>
    /// <vdW version="0.4">
    ///   <Atom smirks="[*:1]" sigma="0.3*nanometer" epsilon="0.1*kilojoule_per_mole"/>
    /// </vdW>
    /// <Electrostatics version="0.4"/>
    /// <LibraryCharges version="0.3">
    ///   <LibraryCharge smirks="[#1:1]-[#8:2]-[#1:3]" charge1="0.5*elementary_charge"
    ///     charge2="-1*elementary_charge" charge3="0.5*elementary_charge"/>
    /// </LibraryCharges>
    /// </SMIRNOFF>"#,
    /// )?;
    ///
    /// // Atoms H, O, H: one bond at its 1 nm equilibrium, one stretched to 2 nm.
    /// let topology = smiles::to_topology("[H]O[H]")?;
    /// let points = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 2.0, 0.0]];
    /// let points = points.map(|[x, y, z]| Point3::new(x, y, z)).to_vec();
    /// let structure = Structure::new(topology, Positions::from_nm(points)?)?;
    ///
    /// let parameters = force_field.parameterize(structure.shared_topology(), ChargeMethod::LibraryOnly)?;
    /// let potential = MmPotential::new(parameters.to_mm_system()?);
    /// let energy = potential.energy(structure.as_structure_view())?;
    ///
    /// // k / 2 * (r - length)^2 with r - length = 1 nm. Converting units while
    /// // compiling the OFFXML may round k by an ulp, so read back the stored value.
    /// let k = parameters.bonds()[0].parameter().k();
    /// assert_eq!(energy.component(&ComponentKey::BONDS).unwrap().as_kj_per_mol(), k / 2.0);
    /// assert_eq!(energy.component(&ComponentKey::VAN_DER_WAALS).unwrap().as_kj_per_mol(), 0.0);
    /// assert_eq!(energy.total().as_kj_per_mol(), k / 2.0);
    /// assert_eq!(potential.component_keys().len(), 6);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn to_mm_system(&self) -> Result<MmSystem, OpenffError> {
        self.lower().map_err(OpenffError::from)
    }

    fn lower(&self) -> Result<MmSystem, ConversionFault> {
        let topology = self.topology();
        let settings = self.nonbonded_settings();
        if settings.vdw_nonperiodic_method() != VdwMethod::NoCutoff {
            return Err(ConversionFault::UnsupportedVdwMethod(
                settings.vdw_nonperiodic_method(),
            ));
        }
        if settings.electrostatics_nonperiodic_method() != ElectrostaticsMethod::Coulomb {
            return Err(ConversionFault::UnsupportedElectrostaticsMethod(
                settings.electrostatics_nonperiodic_method(),
            ));
        }
        let mut bonds = Vec::with_capacity(self.bonds().len());
        for term in self.bonds() {
            bonds.push(HarmonicBond::new(
                dense(topology, term.atoms())?,
                term.parameter().k(),
                term.parameter().length(),
            )?);
        }
        let mut angles = Vec::with_capacity(self.angles().len());
        for term in self.angles() {
            angles.push(HarmonicAngle::new(
                dense(topology, term.atoms())?,
                term.parameter().k(),
                term.parameter().angle(),
            )?);
        }
        let propers = torsions(topology, self.proper_torsions())?;
        let impropers = torsions(topology, self.improper_torsions())?;

        let mut sigma = Vec::with_capacity(self.vdw().len());
        let mut epsilon = Vec::with_capacity(self.vdw().len());
        for vdw in self.vdw() {
            sigma.push(vdw.sigma().as_nm());
            epsilon.push(vdw.epsilon().as_kj_per_mol());
        }
        let mut exclusions = Vec::new();
        let mut scaled = Vec::new();
        for exception in self.pair_exceptions() {
            let atoms = dense(topology, exception.atoms())?;
            let (vdw, electrostatics) = (exception.vdw_scale(), exception.electrostatics_scale());
            if vdw == 0.0 && electrostatics == 0.0 {
                exclusions.push(atoms);
            } else {
                scaled.push(ScaledPair::new(atoms, vdw, electrostatics)?);
            }
        }
        let mut constraints = Vec::with_capacity(self.constraints().len());
        for term in self.constraints() {
            constraints.push(DistanceConstraint::new(
                dense(topology, term.atoms())?,
                term.parameter().distance(),
            )?);
        }
        Ok(MmSystem::builder(self.shared_topology())
            .with_bonds(bonds)
            .with_harmonic_angles(angles)
            .with_proper_torsions(propers)
            .with_improper_torsions(impropers)
            .with_lennard_jones(sigma, epsilon, SigmaMixing::Arithmetic)
            .with_charges(self.charges().to_vec())
            .with_exclusions(exclusions)
            .with_scaled_pairs(scaled)
            .with_constraints(constraints)
            .build()?)
    }
}

/// Dense topology indices of qualified atoms.
fn dense<const N: usize>(
    topology: &Topology,
    atoms: [InstanceAtomId; N],
) -> Result<[TopologyAtomIndex; N], ConversionFault> {
    let mut indices = [TopologyAtomIndex::new(0); N];
    for (index, atom) in indices.iter_mut().zip(atoms) {
        *index = topology
            .atom_index(atom)
            .ok_or(ConversionFault::InvalidAtom(atom))?;
    }
    Ok(indices)
}

fn torsions(
    topology: &Topology,
    interactions: &[ParameterAssignment<4, TorsionParameter>],
) -> Result<Vec<PeriodicTorsion>, ConversionFault> {
    let mut result = Vec::with_capacity(interactions.len());
    for term in interactions {
        let mut terms = Vec::with_capacity(term.parameter().terms().len());
        for t in term.parameter().terms() {
            let idivf = t.idivf();
            if !idivf.is_finite() {
                return Err(ConversionFault::System(MmSystemError::InvalidParameter {
                    parameter: MmParameter::TorsionIdivf,
                    value: idivf,
                }));
            }
            if idivf == 0.0 {
                return Err(ConversionFault::ZeroTorsionDivisor);
            }
            terms.push(FourierTerm::new(
                MolarEnergy::from_kj_per_mol(t.k().as_kj_per_mol() / idivf),
                t.periodicity(),
                t.phase(),
            )?);
        }
        result.push(PeriodicTorsion::new(dense(topology, term.atoms())?, terms));
    }
    Ok(result)
}

/// Why a parameterization cannot be lowered to a molecular-mechanics system;
/// [`ParameterizedTopology::to_mm_system`] reports it as an [`OpenffError`]
/// of kind [`OpenffErrorKind::Conversion`].
#[derive(Debug)]
enum ConversionFault {
    /// The nonperiodic vdW method has no molecular-mechanics form; only
    /// [`VdwMethod::NoCutoff`] is lowered.
    UnsupportedVdwMethod(VdwMethod),
    /// The nonperiodic electrostatics method has no molecular-mechanics
    /// form; only [`ElectrostaticsMethod::Coulomb`] is lowered.
    UnsupportedElectrostaticsMethod(ElectrostaticsMethod),
    /// A torsion term's `idivf` divisor is zero.
    ZeroTorsionDivisor,
    /// A term refers to an atom outside the parameterized topology.
    InvalidAtom(InstanceAtomId),
    /// The lowered terms do not form a valid system.
    System(MmSystemError),
}

impl fmt::Display for ConversionFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedVdwMethod(method) => write!(
                f,
                "The potential does not support the nonperiodic vdW method {:?}. It supports only {:?}.",
                method.smirnoff_name(),
                VdwMethod::NoCutoff.smirnoff_name()
            ),
            Self::UnsupportedElectrostaticsMethod(method) => write!(
                f,
                "The potential does not support the nonperiodic electrostatics method {:?}. It supports only {:?}.",
                method.smirnoff_name(),
                ElectrostaticsMethod::Coulomb.smirnoff_name()
            ),
            Self::ZeroTorsionDivisor => f.write_str("A torsion's idivf divisor is zero."),
            Self::InvalidAtom(atom) => write!(
                f,
                "A force-field term names {atom}. The topology has no such atom."
            ),
            Self::System(_) => f.write_str("Cannot build the molecular-mechanics system."),
        }
    }
}

impl From<ConversionFault> for OpenffError {
    fn from(fault: ConversionFault) -> Self {
        let detail = fault.to_string();
        match fault {
            ConversionFault::System(error) => {
                Self::caused(OpenffErrorKind::Conversion, detail, error)
            }
            _ => Self::new(OpenffErrorKind::Conversion, detail),
        }
    }
}

impl From<MmSystemError> for ConversionFault {
    fn from(error: MmSystemError) -> Self {
        Self::System(error)
    }
}
