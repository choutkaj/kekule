//! SMIRNOFF parameter assignment for Kekule.
//!
//! [`ForceField::rosemary`] compiles the bundled Rosemary force field. Its
//! partial charges come from LibraryCharges and from any
//! [`ChargeModel`](kekule_chem::charges::ChargeModel): Rosemary declares the Ash
//! NAGL model, which `kekule_nagl::NaglModel::ash` loads, so a complete
//! OpenFF parameterization needs no external files.
//!
//! ```
//! use kekule::smiles;
//! use kekule_nagl::NaglModel;
//! use kekule_mm::openff::ForceField;
//!
//! let mut topology = smiles::read("CCO", &Default::default())?.topology;
//! let perception = kekule::perception::Perception::of(&topology)?;
//! kekule::hydrogens::add_hydrogens(&mut topology, &perception, Default::default())?;
//! let atoms = topology.atom_count();
//! let model = NaglModel::ash()?;
//! let parameters = ForceField::rosemary()?.parameterize(topology, &model)?;
//! assert_eq!(parameters.charges().len(), atoms);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`ForceField::parameterize`] takes a shared topology and parameterizes
//! each unique molecule once. Charges come from complete
//! LibraryCharges, then the [`ChargeMethod`]: a charge model, charges the
//! caller supplies, or none, for library-charged systems. There is no
//! molecule size limit: work grows linearly with the molecule, and bounded
//! searches only stop pathological patterns.
//!
//! Parameterization consumes explicit-hydrogen molecules. It prepares private
//! copies with [`kekule::perception::prepare`](kekule_chem::perception::prepare) as OpenFF NAGL reads a
//! molecule that RDKit sanitized, perceives them with MDL aromaticity, and
//! never changes the input topology. Results retain the exact topology
//! snapshot and use Kekule's fixed units: nm, kJ/mol, radians, and
//! elementary charges, as typed scalars or documented raw values. [`ParameterizedTopology::to_mm_system`] lowers a
//! result to an [`MmSystem`](crate::MmSystem), whose
//! [`MmPotential`](crate::MmPotential) evaluates energies and gradients for
//! minimization with `kekule-potentials`.
//!
//! [`ForceField::from_file`] and [`ForceField::from_offxml`] compile custom
//! rules within the supported SMIRNOFF subset, and [`ForceField::append`]
//! composes compatible rule sets. [`ParameterizedTopology::to_partial_charges`]
//! checks the assigned charges against Kekule's charge contract. Every
//! failure is a [`ForceFieldError`](crate::ForceFieldError) with a stable
//! [`ForceFieldErrorKind`](crate::ForceFieldErrorKind). See the
//! crate's `OPENFF.md` for the supported subset, assignment semantics, and
//! validation record.

mod assignment;
mod charges;
mod mm;
mod offxml;
mod parameters;

pub use assignment::ChargeMethod;
pub use charges::{DeclaredChargeModel, LibraryCharges};
pub use offxml::ForceField;
pub use parameters::{
    AngleParameter, BondParameter, ConstraintParameter, ElectrostaticsMethod, MoleculeLabels,
    NonbondedSettings, PairException, ParameterAssignment, ParameterIdentity,
    ParameterizedTopology, TorsionParameter, TorsionTerm, UnassignedInteractions, VdwMethod,
    VdwParameter,
};

pub(crate) use charges::{ChargeAssignment, NAGL};
/// The result of an OpenFF operation.
pub(crate) type Result<T> = std::result::Result<T, crate::ForceFieldError>;

// Compile and run the contract's examples so they cannot drift from the API.
#[cfg(doctest)]
#[doc = include_str!("../OPENFF.md")]
struct ContractExamples;
