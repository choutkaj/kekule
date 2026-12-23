//! The bundled library of named fragments.
use std::collections::BTreeSet;
use std::sync::OnceLock;

use crate::fixed_u32_id::FixedId;
use crate::math::Point3;
use crate::structure::placement::{default_fusion_bond, Fragment, FragmentKind, PlacementError};
use crate::topology::TopologyAtomIndex;

/// The library: PubChem 3D conformers of the fragments' capped parent
/// compounds, written by `tools/fragments/build_fragments.py`; each record
/// names its fragment and gives its kind, attachment, and leaving atom.
const LIBRARY: &str = include_str!("fragments/fragments.sdf");

/// The fragment library, rings first and then groups:
///
/// - rings: benzene, pyridine (attached at C4), pyrimidine (C2), pyrazine,
///   pyrrole (N1), furan (C2), thiophene (C2), imidazole (N1), pyrazole
///   (N1), oxazole (C2), thiazole (C2), cyclopropane, cyclobutane,
///   cyclopentane, cyclohexane (chair), cyclopentadiene (C5), piperidine
///   (N1), piperazine (N1), morpholine (N4), tetrahydrofuran (C2),
///   naphthalene (C2), indole (C3), quinoline (C4), benzimidazole (C2);
/// - groups: methyl, ethyl, isopropyl, tert-butyl, vinyl, ethynyl, phenyl,
///   benzyl, hydroxyl, methoxy, amino, methylamino, dimethylamino, formyl,
///   acetyl, carboxyl, methoxycarbonyl, carbamoyl, acetamido (through N),
///   nitro, cyano, trifluoromethyl, methylsulfonyl, sulfonamide
///   (`-SO2NH2`), thiol.
///
/// Coordinates are PubChem's computed 3D conformers of the capped parent
/// compounds (MMFF94s-optimized, from OpenEye OMEGA).
pub fn fragments() -> &'static [Fragment] {
    static LIBRARY_FRAGMENTS: OnceLock<Vec<Fragment>> = OnceLock::new();
    LIBRARY_FRAGMENTS.get_or_init(load)
}

/// The library fragment named `name`, compared without ASCII case.
///
/// # Errors
///
/// [`PlacementError::UnknownFragment`] when no fragment has that name.
pub fn fragment(name: &str) -> Result<&'static Fragment, PlacementError> {
    fragments()
        .iter()
        .find(|fragment| fragment.name.eq_ignore_ascii_case(name))
        .ok_or_else(|| PlacementError::UnknownFragment {
            name: name.to_owned(),
        })
}

fn load() -> Vec<Fragment> {
    let document = crate::io::parse_sdf_document(LIBRARY, Default::default())
        .expect("the bundled fragment library parses");
    document
        .records()
        .iter()
        .map(|record| {
            let field = |name: &str| {
                record
                    .data_fields()
                    .iter()
                    .find(|field| field.name() == name)
                    .map(|field| field.value().trim().to_owned())
                    .expect("bundled fragments carry their fields")
            };
            let structure = record
                .interpret(Default::default())
                .expect("bundled fragments interpret")
                .into_structure();
            let topology = structure.topology();
            let atom_at = |field_value: String| {
                let index: usize = field_value.parse().expect("an atom number");
                topology
                    .atom_at(TopologyAtomIndex::from_index(index - 1))
                    .expect("a bundled atom")
                    .id()
                    .atom()
            };
            let attachment = atom_at(field("attachment"));
            let leaving = atom_at(field("leaving"));
            let molecule = topology
                .definitions()
                .next()
                .expect("one molecule")
                .molecule()
                .clone();
            // Stored positions are in the canonical length unit.
            let points = structure.positions().values().value().to_vec();
            let mut positions = vec![Point3::origin(); points.len()];
            for view in topology.atoms() {
                let order = molecule
                    .atom_ids()
                    .position(|id| id == view.id().atom())
                    .expect("one molecule");
                positions[order] = points[view.index().index()];
            }
            // Ring records list the locant of each ring atom, which come first.
            let mut locants = vec![None; positions.len()];
            let listed = record
                .data_fields()
                .iter()
                .find(|field| field.name() == "locants")
                .map(|field| {
                    field
                        .value()
                        .split_whitespace()
                        .map(Box::from)
                        .collect::<Vec<_>>()
                })
                .unwrap_or_default();
            for (index, locant) in listed.into_iter().enumerate() {
                let order = molecule
                    .atom_ids()
                    .position(|id| id == atom_at((index + 1).to_string()))
                    .expect("ring atoms are atoms");
                locants[order] = Some(locant);
            }
            let kind = match field("kind").as_str() {
                "ring" => FragmentKind::Ring,
                _ => FragmentKind::Group,
            };
            let ring = molecule
                .atom_ids()
                .zip(&locants)
                .filter(|(_, locant)| locant.is_some())
                .map(|(atom, _)| atom)
                .collect::<BTreeSet<_>>();
            let fusion = (kind == FragmentKind::Ring).then(|| {
                default_fusion_bond(&molecule, &ring).expect("every bundled ring has a fusion bond")
            });
            Fragment {
                name: name_of(record.title()),
                kind,
                pubchem_cid: field("PUBCHEM_COMPOUND_CID").parse().expect("a CID"),
                molecule,
                positions,
                attachment,
                leaving,
                locants,
                fusion,
            }
        })
        .collect()
}

/// The library's static name for a record title.
fn name_of(title: &str) -> &'static str {
    const NAMES: [&str; 49] = [
        "benzene",
        "pyridine",
        "pyrimidine",
        "pyrazine",
        "pyrrole",
        "furan",
        "thiophene",
        "imidazole",
        "pyrazole",
        "oxazole",
        "thiazole",
        "cyclopropane",
        "cyclobutane",
        "cyclopentane",
        "cyclohexane",
        "cyclopentadiene",
        "piperidine",
        "piperazine",
        "morpholine",
        "tetrahydrofuran",
        "naphthalene",
        "indole",
        "quinoline",
        "benzimidazole",
        "methyl",
        "ethyl",
        "isopropyl",
        "tert-butyl",
        "vinyl",
        "ethynyl",
        "phenyl",
        "benzyl",
        "hydroxyl",
        "methoxy",
        "amino",
        "methylamino",
        "dimethylamino",
        "formyl",
        "acetyl",
        "carboxyl",
        "methoxycarbonyl",
        "carbamoyl",
        "acetamido",
        "nitro",
        "cyano",
        "trifluoromethyl",
        "methylsulfonyl",
        "sulfonamide",
        "thiol",
    ];
    NAMES
        .iter()
        .find(|name| **name == title.trim())
        .expect("bundled fragment names are listed")
}
