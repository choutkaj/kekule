//! Templates bundled with Kekule. Their provenance, selection, and checksums
//! are recorded in `tools/components`.

use super::{Component, ComponentBondOrder, ComponentLibrary};
use crate::mmcif::cif::{parse_mmcif_str, MmcifParseOptions};

macro_rules! bundled_components {
    [$($id:literal),* $(,)?] => {
        &[$(($id, include_str!(concat!("../../data/components/", $id, ".cif")))),*]
    };
}

/// Unmodified Chemical Component Dictionary entries, grouped as in
/// `tools/components/fetch.py`.
#[rustfmt::skip]
const ENTRIES: &[(&str, &str)] = bundled_components![
    // Amino acids.
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "SEC", "PYL", "MSE",
    // Chain caps.
    "ACE", "NME",
    // Nucleotides.
    "A", "C", "G", "U", "DA", "DC", "DG", "DT",
    // Water.
    "HOH", "DOD",
    // Ions.
    "ZN", "MG", "CA", "NA", "K", "CL", "MN", "FE", "FE2", "CU", "CU1",
    "NI", "CO", "CD", "HG", "IOD", "BR", "LI", "RB", "CS", "SR", "BA",
    "AL", "F",
    // Cofactors.
    "HEM", "HEC", "FAD", "FMN", "NAD", "NAI", "NAP", "NDP", "ATP", "ADP",
    "AMP", "GTP", "GDP", "SAM", "SAH", "COA", "ACO", "PLP", "TPP", "BTN",
    "SF4", "FES", "F3S", "CLA",
    // Crystallization additives.
    "SO4", "PO4", "GOL", "EDO", "ACT", "PEG", "DMS", "MPD",
];

pub(super) fn library() -> ComponentLibrary {
    let mut library = ComponentLibrary::new();
    for (id, text) in ENTRIES {
        let document = parse_mmcif_str(text, MmcifParseOptions::default())
            .unwrap_or_else(|error| panic!("bundled component {id} parses: {error}"));
        let component = Component::from_mmcif_block(&document.blocks()[0])
            .unwrap_or_else(|error| panic!("bundled component {id} is valid: {error}"));
        library.insert(component);
    }
    for id in ["HIS", "ASP", "GLU"] {
        let component = library.get(id).expect("amino acids are bundled").clone();
        let variants = derived_variants(&component);
        assert!(!variants.is_empty(), "{id} has protonation variants");
        for variant in variants {
            library
                .insert_variant(variant)
                .expect("variants name their component");
        }
    }
    library
}

/// The protonation variants Kekule derives from the dictionary template of
/// `HIS`, `ASP`, or `GLU`; none for another component, or for a template of
/// that name without the atoms and bonds the dictionary gives it.
pub(super) fn derived_variants(component: &Component) -> Vec<Component> {
    let bonded = |pairs: &[(&str, &str)]| {
        component.force_field().is_none()
            && component.variant().is_none()
            && pairs.iter().all(|&(a, b)| component.bonds_named(a, b))
    };
    match component.id() {
        "HIS"
            if bonded(&[
                ("ND1", "HD1"),
                ("NE2", "HE2"),
                ("ND1", "CE1"),
                ("CE1", "NE2"),
            ]) =>
        {
            histidine_tautomers(component).into()
        }
        "ASP" if bonded(&[("CG", "OD1"), ("CG", "OD2"), ("OD2", "HD2")]) => {
            vec![acid_on_other_oxygen(
                component,
                "CG",
                ["OD1", "OD2"],
                ["HD2", "HD1"],
            )]
        }
        "GLU" if bonded(&[("CD", "OE1"), ("CD", "OE2"), ("OE2", "HE2")]) => {
            vec![acid_on_other_oxygen(
                component,
                "CD",
                ["OE1", "OE2"],
                ["HE2", "HE1"],
            )]
        }
        _ => Vec::new(),
    }
}

/// The carboxylic acid protonated on its other oxygen: aspartic acid on
/// `OD1`, with the hydrogen named `HD1`, and glutamic acid on `OE1` with
/// `HE1`. The dictionary protonates `OD2` and `OE2`. The moved hydrogen has
/// no coordinates: the dictionary's place it on the other oxygen.
fn acid_on_other_oxygen(
    acid: &Component,
    carbon: &str,
    [carbonyl, hydroxyl]: [&str; 2],
    [hydrogen, renamed]: [&str; 2],
) -> Component {
    let mut variant = acid.clone();
    variant.rename_atoms(&[(hydrogen, renamed)]);
    let (moved, _) = variant.atom(renamed).expect("template atom exists");
    let (from, _) = variant.atom(hydroxyl).expect("template atom exists");
    let (to, _) = variant.atom(carbonyl).expect("template atom exists");
    let bond = variant
        .bonds
        .iter_mut()
        .find(|bond| bond.atoms == [from, moved] || bond.atoms == [moved, from])
        .expect("template bond exists");
    bond.atoms = [to, moved];
    variant.atoms[moved].positions = [None; 2];
    variant.set_bond_order(carbon, carbonyl, ComponentBondOrder::Single);
    variant.set_bond_order(carbon, hydroxyl, ComponentBondOrder::Double);
    variant.variant = Some(format!("{carbonyl}-protonated"));
    variant
}

/// The neutral histidine tautomers. The dictionary defines only the
/// imidazolium form, with both ring hydrogens and ND1 charged.
fn histidine_tautomers(histidine: &Component) -> [Component; 2] {
    // NE2 carries the ring hydrogen: drop HD1; the ND1=CE1 bond stays double.
    let mut ne2 = histidine.without_atom("HD1");
    ne2.set_formal_charge("ND1", 0);
    ne2.variant = Some("NE2-protonated".to_owned());
    // ND1 carries the ring hydrogen: drop HE2 and move the double bond to CE1=NE2.
    let mut nd1 = histidine.without_atom("HE2");
    nd1.set_formal_charge("ND1", 0);
    nd1.set_bond_order("ND1", "CE1", ComponentBondOrder::Single);
    nd1.set_bond_order("CE1", "NE2", ComponentBondOrder::Double);
    nd1.variant = Some("ND1-protonated".to_owned());
    [ne2, nd1]
}

impl Component {
    pub(super) fn without_atom(&self, name: &str) -> Self {
        let (removed, _) = self.atom(name).expect("template atom exists");
        let mut component = self.clone();
        component.atoms.remove(removed);
        component
            .bonds
            .retain(|bond| !bond.atoms.contains(&removed));
        for bond in &mut component.bonds {
            for atom in &mut bond.atoms {
                if *atom > removed {
                    *atom -= 1;
                }
            }
        }
        component
    }

    pub(super) fn set_formal_charge(&mut self, name: &str, charge: i8) {
        let (index, _) = self.atom(name).expect("template atom exists");
        self.atoms[index].formal_charge = Some(charge);
    }

    /// Renames atoms all at once, so that `[("HB2", "HB1"), ("HB3", "HB2")]`
    /// shifts names rather than chaining them. Alternate names are cleared.
    pub(super) fn rename_atoms(&mut self, renamed: &[(&str, &str)]) {
        let indices = renamed
            .iter()
            .map(|&(name, _)| self.atom(name).expect("template atom exists").0)
            .collect::<Vec<_>>();
        for (index, &(_, name)) in indices.into_iter().zip(renamed) {
            self.atoms[index].name = name.to_owned();
            self.atoms[index].alternate_name = None;
        }
    }

    fn set_bond_order(&mut self, a: &str, b: &str, order: ComponentBondOrder) {
        let (a, _) = self.atom(a).expect("template atom exists");
        let (b, _) = self.atom(b).expect("template atom exists");
        let bond = self
            .bonds
            .iter_mut()
            .find(|bond| bond.atoms == [a, b] || bond.atoms == [b, a])
            .expect("template bond exists");
        bond.order = order;
    }
}
