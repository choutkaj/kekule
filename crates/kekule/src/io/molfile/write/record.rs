//! Molfile record preparation: atom order, emitted coordinates, and stereo
//! projected against them.
use std::collections::BTreeMap;

use super::stereo::project_molfile_stereo_bond_marks;
use crate::algorithms::{is_metal, onium_hydrogens, AtomPositionSource};
use crate::io::SourceStereoBondMarkKind;
use crate::math::Point3;
use crate::molecule::valence_model::{
    explicit_valence, rdkit_inferred_hydrogen_count, rdkit_reader_hydrogens,
};
use crate::molecule::{
    Atom, AtomRadical, BondOrder, ImplicitHydrogens, StereoElementKind, StereoGroupKind,
};
use crate::structure::StructureView;
use crate::topology::{AtomIndex, BondIndex, Topology};
use crate::units::ANGSTROM_PER_NM;

use crate::diagnostics::{Capitalized, FormatError};
use crate::io::molfile::document::{MolfileBondStereo, MolfileStereoGroupKind};
use crate::io::molfile::interpret::{
    materialize_molfile_stereo_hydrogens, molfile_coordinate_double_bonds,
    molfile_coordinate_stereo, molfile_coordinates_are_flat, molfile_stereo_group_members_at_atom,
};
use crate::io::write_policy::MOLFILE_WRITE;
use crate::io::MolfileVersion;

const PROGRAM: &str = "kekule";

#[derive(Debug, Clone, Copy)]
pub(super) struct MolfileAtom<'a> {
    pub(super) topology: &'a Topology,
    pub(super) id: AtomIndex,
    pub(super) atom: &'a Atom,
    pub(super) position: Point3,
}

impl MolfileAtom<'_> {
    /// The total valence the writer states, bonds and hydrogens, for an atom
    /// whose hydrogens are fixed or that a reader would otherwise read with
    /// other hydrogens: an onium centre, which this crate's reader charges
    /// instead, or a count that differs from RDKit's rule, which Molfile
    /// readers share, as the none of a metal atom.
    pub(super) fn stated_valence(&self) -> Option<usize> {
        let graph = self.topology.graph();
        let hydrogens = match self.atom.hydrogens {
            ImplicitHydrogens::Fixed(count) => count,
            ImplicitHydrogens::Inferred => {
                onium_hydrogens(graph, self.id, self.atom).or_else(|| {
                    let hydrogens = rdkit_inferred_hydrogen_count(graph, self.id, self.atom);
                    (hydrogens != rdkit_reader_hydrogens(graph, self.id, self.atom))
                        .then_some(hydrogens)
                })?
            }
        };
        Some(explicit_valence(graph, self.id) + usize::from(hydrogens))
    }
}

/// The CTfile bond type of `order`, the same in both versions.
pub(super) fn bond_code(order: BondOrder, version: MolfileVersion) -> Result<u8, FormatError> {
    match order {
        BondOrder::Zero => Ok(0),
        BondOrder::Single => Ok(1),
        BondOrder::Double => Ok(2),
        BondOrder::Triple => Ok(3),
        BondOrder::Dative => Ok(9),
        BondOrder::Quadruple => {
            Err(MOLFILE_WRITE
                .unsupported(format!("{} cannot state quadruple bonds.", version.name())))
        }
    }
}

/// The V2000 stereo code or V3000 `CFG` value of a bond's mark; `None` for
/// no mark and for the double-bond geometry that coordinates carry.
pub(super) fn bond_stereo_code(
    bond: &MolfileBond,
    version: MolfileVersion,
) -> Result<Option<u8>, FormatError> {
    let mark = match (bond.order, bond.stereo) {
        (_, None)
        | (BondOrder::Double, Some(SourceStereoBondMarkKind::MolfileDoubleBondGeometry)) => {
            return Ok(None)
        }
        (BondOrder::Single, Some(SourceStereoBondMarkKind::WedgeUp)) => MolfileBondStereo::Up,
        (BondOrder::Single, Some(SourceStereoBondMarkKind::WedgeDown)) => MolfileBondStereo::Down,
        (BondOrder::Single, Some(SourceStereoBondMarkKind::WedgeEither))
        | (BondOrder::Double, Some(SourceStereoBondMarkKind::DoubleBondEither)) => {
            MolfileBondStereo::Either
        }
        _ => {
            return Err(
                MOLFILE_WRITE.unsupported("A bond stereo mark does not apply to its bond order.")
            )
        }
    };
    Ok(Some(mark.code(version, bond.order == BondOrder::Double)))
}

/// The CTfile radical code of a singlet (1), doublet (2), or triplet (3).
pub(super) fn radical_code(
    radical: AtomRadical,
    version: MolfileVersion,
) -> Result<u8, FormatError> {
    match (radical.electron_count(), radical.spin_multiplicity()) {
        (2, Some(1)) => Ok(1),
        (1, Some(2)) => Ok(2),
        (2, Some(3)) => Ok(3),
        _ => Err(MOLFILE_WRITE.unsupported(format!(
            "{} cannot state a radical other than a singlet, doublet or triplet.",
            version.name()
        ))),
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct MolfileBond {
    pub(super) order: BondOrder,
    pub(super) from: u64,
    pub(super) to: u64,
    pub(super) stereo: Option<SourceStereoBondMarkKind>,
}

#[derive(Debug)]
pub(super) struct MolfileRecord<'a> {
    pub(super) atoms: Vec<MolfileAtom<'a>>,
    pub(super) bonds: Vec<MolfileBond>,
    pub(super) stereo_groups: Vec<MolfileStereoGroup>,
    /// The CTfile chiral flag. Readers following the BIOVIA convention, and
    /// RDKit's `TranslateChiralFlagToStereoGroups`, read an unset flag as
    /// putting every ungrouped center in one racemic AND group, so the flag
    /// is set whenever the source asserts an absolute configuration.
    pub(super) chiral: bool,
}

#[derive(Debug)]
pub(super) struct MolfileStereoGroup {
    pub(super) kind: MolfileStereoGroupKind,
    pub(super) atoms: Vec<u64>,
}

impl<'a> MolfileRecord<'a> {
    /// Writes the three header lines. The program line follows the CTfile
    /// `IIPPPPPPPPMMDDYYHHmmdd` layout with blank initials and timestamp, so
    /// output stays deterministic and the dimensional code lands in columns
    /// 21-22. Readers such as RDKit take any nonzero z as 3D whatever this
    /// code says, so it is `2D` exactly when every emitted z is zero and `3D`
    /// otherwise.
    pub(super) fn push_header(&self, out: &mut String, title: &str) {
        let dimension = if self.atoms.iter().all(|atom| atom.position.z == 0.0) {
            "2D"
        } else {
            "3D"
        };
        out.push_str(&format!("{title}\n  {PROGRAM:<8}{:10}{dimension}\n\n", ""));
    }

    /// A coordinate-free topology, written at the origin.
    pub(super) fn topology(topology: &'a Topology) -> Result<Self, FormatError> {
        let atoms = topology
            .atoms()
            .map(|(id, atom)| MolfileAtom {
                topology,
                id,
                atom,
                position: Point3::default(),
            })
            .collect();
        Self::new(topology, atoms, false)
    }

    /// A structure, at the coordinates `version` emits.
    pub(super) fn structure(
        structure: StructureView<'a>,
        version: MolfileVersion,
    ) -> Result<Self, FormatError> {
        let topology = structure.topology();
        let mut atoms = Vec::with_capacity(topology.atom_count());
        for (id, atom) in topology.atoms() {
            let position = structure
                .position(id)
                .ok_or_else(|| {
                    MOLFILE_WRITE.invalid_structure(format!("{} has no position.", Capitalized(id)))
                })?
                .scaled(ANGSTROM_PER_NM);
            // V2000 has four-place fixed-width fields. V3000 emits round-trip
            // decimal values. Stereo projection must use each format's actual
            // emitted coordinates, including V2000 tie rounding.
            let position = match version {
                MolfileVersion::V2000 => {
                    let [x, y, z] =
                        [position.x, position.y, position.z].map(super::v2000::emitted_coordinate);
                    Point3::new(x, y, z)
                }
                MolfileVersion::V3000 => position,
            };
            atoms.push(MolfileAtom {
                topology,
                id,
                atom,
                position,
            });
        }
        Self::new(topology, atoms, true)
    }

    /// Projects stereo against the positions of `atoms`, which are
    /// coordinates when `has_coordinates`.
    fn new(
        topology: &'a Topology,
        mut atoms: Vec<MolfileAtom<'a>>,
        has_coordinates: bool,
    ) -> Result<Self, FormatError> {
        let geometry = EmittedPositions(&atoms);
        let projected = stereo_projections(
            topology,
            has_coordinates.then_some(&geometry as &dyn AtomPositionSource),
        )?;
        let bonds = prepare_bonds(topology, &projected);
        check_dative_acceptors(&atoms, &bonds)?;
        // Readers such as RDKit take any nonzero z as 3D, then derive stereo
        // from coordinates and ignore bond marks. A flat drawing whose marks
        // carry stereo is emitted on z = 0, which moves no mark because XY is
        // unchanged. Every other record keeps its coordinates.
        let points = atoms.iter().map(|atom| atom.position).collect::<Vec<_>>();
        if molfile_coordinates_are_flat(&points)
            && bonds.iter().any(|bond| {
                bond.stereo
                    .is_some_and(|kind| kind != SourceStereoBondMarkKind::MolfileDoubleBondGeometry)
            })
        {
            for atom in &mut atoms {
                atom.position.z = 0.0;
            }
        }
        let stereo_groups = project_stereo_groups(topology)?;
        Ok(Self {
            atoms,
            bonds,
            stereo_groups,
            chiral: asserts_absolute_stereo(topology),
        })
    }
}

/// The CTAB serial of an atom: its position in topology order, from 1.
fn serial(atom: AtomIndex) -> u64 {
    atom.index() as u64 + 1
}

/// The bonds in topology order, each drawn from its projected mark's atom.
fn prepare_bonds(
    topology: &Topology,
    projected: &BTreeMap<BondIndex, (AtomIndex, SourceStereoBondMarkKind)>,
) -> Vec<MolfileBond> {
    let is_metal_atom = |atom| {
        topology
            .atom(atom)
            .is_some_and(|atom| is_metal(atom.element))
    };
    topology
        .bonds()
        .map(|(id, bond)| {
            let order = bond.order;
            let (a, b) = bond.endpoints();
            // A dative bond is written toward its metal end, which readers
            // take as the acceptor.
            let (a, b) = if order == BondOrder::Dative && is_metal_atom(a) && !is_metal_atom(b) {
                (b, a)
            } else {
                (a, b)
            };
            let projection = projected.get(&id).copied();
            let (from, to) = match projection {
                Some((from, _)) if from != a => (from, a),
                _ => (a, b),
            };
            MolfileBond {
                order,
                from: serial(from),
                to: serial(to),
                stereo: projection.map(|(_, kind)| kind),
            }
        })
        .collect()
}

/// Whether a specified tetrahedral or axis configuration is absolute: either
/// ungrouped, which Kekule reads as absolute, or in an ABS group.
fn asserts_absolute_stereo(molecule: &Topology) -> bool {
    molecule.stereo_elements().any(|(_, element)| {
        element.is_specified()
            && !matches!(element.kind, StereoElementKind::DoubleBond(_))
            && element.group.is_none_or(|group| {
                molecule
                    .stereo_group(group)
                    .expect("a grouped stereo element names a live group")
                    .kind
                    == StereoGroupKind::Absolute
            })
    })
}

/// Readers such as RDKit count a dative bond toward the valence of its
/// second atom, the acceptor, and none of them gives that atom back the
/// hydrogens this crate's model infers with the bond not counted. A metal
/// takes no hydrogens, so a metal acceptor reads back unchanged.
fn check_dative_acceptors(
    atoms: &[MolfileAtom<'_>],
    bonds: &[MolfileBond],
) -> Result<(), FormatError> {
    for bond in bonds.iter().filter(|bond| bond.order == BondOrder::Dative) {
        let acceptor = &atoms[usize::try_from(bond.to - 1).expect("serials index atoms")];
        if is_metal(acceptor.atom.element) {
            continue;
        }
        let hydrogens = match acceptor.atom.hydrogens {
            ImplicitHydrogens::Fixed(count) => count,
            ImplicitHydrogens::Inferred => {
                rdkit_inferred_hydrogen_count(acceptor.topology.graph(), acceptor.id, acceptor.atom)
            }
        };
        if hydrogens > 0 {
            return Err(MOLFILE_WRITE.unsupported(format!(
                "Molfile readers count a dative bond toward its acceptor, {}, so they would read \
                 fewer hydrogens on it. Add its hydrogens as atoms, or bond it another way.",
                acceptor.id
            )));
        }
    }
    Ok(())
}

fn stereo_projections(
    molecule: &Topology,
    geometry: Option<&dyn AtomPositionSource>,
) -> Result<BTreeMap<BondIndex, (AtomIndex, SourceStereoBondMarkKind)>, FormatError> {
    // A 3D Molfile implicitly asserts configurations even without wedges.
    // Add unknown annotations in detached writer state where the source graph
    // makes no assertion, so writing a conformation cannot invent chemistry.
    let staged;
    let molecule = if let Some(geometry) = geometry {
        let inferred = molfile_coordinate_stereo(molecule, geometry)
            .map_err(|error| {
                MOLFILE_WRITE
                    .invalid_structure("Cannot perceive stereo from the 3D coordinates.")
                    .with_source(error)
            })?
            .map_err(|valence| {
                MOLFILE_WRITE
                    .unsupported(
                        "Cannot check that the 3D coordinates keep the stereo of the molecule.",
                    )
                    .with_source(valence)
            })?;
        if inferred.is_empty() {
            molecule
        } else {
            let mut editor = molecule.edit();
            for mut element in inferred {
                match &mut element.kind {
                    StereoElementKind::Tetrahedral(stereo) => {
                        materialize_molfile_stereo_hydrogens(&mut editor, [stereo.center]);
                        stereo.orientation = None;
                    }
                    StereoElementKind::Allene(stereo) => stereo.orientation = None,
                    _ => {}
                }
                editor.add_stereo_element(element).map_err(|error| {
                    MOLFILE_WRITE
                        .invalid_structure("Cannot add the stereo of the 3D coordinates.")
                        .with_source(error)
                })?;
            }
            staged = editor.snapshot_keeping_ids();
            &staged
        }
    } else {
        molecule
    };
    // The reader keeps only the double-bond configurations the coordinates,
    // flat or not, specify, so planning verifies against the same set.
    let coordinate_double_bonds = geometry
        .map(|geometry| molfile_coordinate_double_bonds(molecule, geometry))
        .transpose()
        .map_err(|error| {
            MOLFILE_WRITE
                .invalid_structure("Cannot perceive double-bond stereo from the 3D coordinates.")
                .with_source(error)
        })?
        .flatten();
    Ok(
        project_molfile_stereo_bond_marks(molecule, geometry, coordinate_double_bonds.as_ref())?
            .into_iter()
            .map(|(bond, projection)| (bond, (projection.from, projection.kind)))
            .collect(),
    )
}

/// The stereo groups as V3000 collections, numbered by their position among
/// the topology's groups. Every absolute group joins the first, since V3000
/// has one `STEABS` collection.
fn project_stereo_groups(molecule: &Topology) -> Result<Vec<MolfileStereoGroup>, FormatError> {
    let mut projected = Vec::<MolfileStereoGroup>::new();
    for (number, (_, group)) in (1..).zip(molecule.stereo_groups()) {
        let kind = match group.kind {
            StereoGroupKind::Absolute => MolfileStereoGroupKind::Absolute,
            StereoGroupKind::Or => MolfileStereoGroupKind::Or(number),
            StereoGroupKind::And => MolfileStereoGroupKind::And(number),
            _ => {
                return Err(MOLFILE_WRITE
                    .unsupported("A Molfile cannot state racemic or relative stereo groups."))
            }
        };
        let mut atoms = Vec::with_capacity(group.members.len());
        for member in &group.members {
            let element = molecule
                .stereo_element(*member)
                .expect("a stereo group member is a live stereo element");
            let candidates = match &element.kind {
                StereoElementKind::Tetrahedral(stereo) => vec![stereo.center],
                StereoElementKind::Allene(stereo) => vec![stereo.center],
                StereoElementKind::Axis(stereo) => {
                    let bond = molecule
                        .bond(stereo.axis)
                        .expect("an axis stereo element names a live bond");
                    vec![bond.a(), bond.b()]
                }
                StereoElementKind::DoubleBond(_) => {
                    return Err(MOLFILE_WRITE
                        .unsupported("A Molfile stereo group cannot hold double-bond stereo."))
                }
            };
            let atom = candidates
                .into_iter()
                .find(|atom| {
                    molfile_stereo_group_members_at_atom(molecule.graph(), *atom) == [*member]
                })
                .ok_or_else(|| {
                    MOLFILE_WRITE
                        .unsupported("A stereo group member has no atom of its own to list.")
                })?;
            atoms.push(serial(atom));
        }
        atoms.sort_unstable();
        match projected
            .iter_mut()
            .find(|group| kind == MolfileStereoGroupKind::Absolute && group.kind == kind)
        {
            Some(absolute) => absolute.atoms.extend(atoms),
            None => projected.push(MolfileStereoGroup { kind, atoms }),
        }
    }
    Ok(projected)
}

/// The positions a record emits, as stereo projection reads them.
struct EmittedPositions<'a, 'b>(&'b [MolfileAtom<'a>]);

impl AtomPositionSource for EmittedPositions<'_, '_> {
    fn position_value(&self, atom: AtomIndex) -> Option<Point3> {
        self.0.get(atom.index()).map(|atom| atom.position)
    }
}
