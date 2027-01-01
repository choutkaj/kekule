//! The bundled library of named fragments.
use std::collections::BTreeSet;
use std::sync::OnceLock;

use crate::build::placement::{default_fusion_bond, unknown_fragment, Fragment, FragmentKind};
use crate::diagnostics::AnalysisError;
use kekule_core::molecule::{Atom, BondOrder, Element};
use kekule_core::structure::Positions;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::TopologyEditor;

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

mod library;

/// One fragment of the library: PubChem's 3D conformer of its capped parent
/// compound, as `tools/fragments/build_fragments.py` writes it, with the
/// fragment's kind, attachment and leaving atom.
struct Record {
    name: &'static str,
    kind: FragmentKind,
    pubchem_cid: u64,
    /// The atom that bonds when the fragment is attached.
    attachment: u32,
    /// The atom that attaching removes with its branch.
    leaving: u32,
    /// The IUPAC locant of each ring atom of a ring, which come first.
    locants: &'static [&'static str],
    /// Element symbol, formal charge and position in angstroms.
    atoms: &'static [(&'static str, i8, [f64; 3])],
    /// The atoms of each bond and its order.
    bonds: &'static [(u32, u32, u8)],
}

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
/// [`AnalysisErrorKind::UnknownFragment`] when no fragment has that name.
pub fn fragment(name: &str) -> Result<&'static Fragment, AnalysisError> {
    fragments()
        .iter()
        .find(|fragment| fragment.name.eq_ignore_ascii_case(name))
        .ok_or_else(|| unknown_fragment(name))
}

fn load() -> Vec<Fragment> {
    library::LIBRARY.iter().map(fragment_of).collect()
}

fn fragment_of(record: &Record) -> Fragment {
    let mut editor = TopologyEditor::new();
    for &(symbol, charge, _) in record.atoms {
        let element = Element::from_symbol(symbol).expect("bundled elements are known");
        editor
            .add_atom(Atom::new(element).with_formal_charge(charge))
            .expect("bundled fragments are small");
    }
    for &(a, b, order) in record.bonds {
        let order = match order {
            1 => BondOrder::Single,
            2 => BondOrder::Double,
            3 => BondOrder::Triple,
            _ => unreachable!("bundled bonds are single, double or triple"),
        };
        editor
            .add_bond(AtomIndex::new(a), AtomIndex::new(b), order)
            .expect("bundled bonds join two atoms once");
    }
    let (topology, _) = editor.finish().expect("bundled fragments publish");
    let points = record
        .atoms
        .iter()
        .map(|&(_, _, [x, y, z])| kekule_core::math::Point3::new(x, y, z));
    // Stored positions are in nm.
    let positions = Positions::from_angstrom(points.collect::<Vec<_>>())
        .expect("bundled positions are finite")
        .values()
        .to_vec();
    let mut locants = vec![None; record.atoms.len()];
    for (slot, locant) in locants.iter_mut().zip(record.locants) {
        *slot = Some(Box::from(*locant));
    }
    let ring = (topology.atom_indices())
        .take(record.locants.len())
        .collect::<BTreeSet<_>>();
    let fusion = (record.kind == FragmentKind::Ring).then(|| {
        default_fusion_bond(&topology, &ring).expect("every bundled ring has a fusion bond")
    });
    Fragment {
        name: record.name,
        kind: record.kind,
        pubchem_cid: record.pubchem_cid,
        topology,
        positions,
        attachment: AtomIndex::new(record.attachment),
        leaving: AtomIndex::new(record.leaving),
        locants,
        fusion,
    }
}
