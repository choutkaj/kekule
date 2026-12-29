//! The derived classes of molecules and residues.
use std::collections::{BTreeMap, BTreeSet, VecDeque};

use crate::molecule::{Atom, BondOrder};

use super::polymer::{self, BackboneRole, PolymerKind};
use super::{AtomIndex, Molecule, MoleculeClass, ResidueClass, ResidueIndex, ResidueView};

/// The class of a residue from its component identifier, else from its atoms.
pub(super) fn residue_class(residue: ResidueView<'_>) -> ResidueClass {
    let component = residue.labels().component().trim().to_ascii_uppercase();
    if AMINO_ACIDS.contains(&component.as_str()) {
        return ResidueClass::AminoAcid;
    }
    if DNA_NUCLEOTIDES.contains(&component.as_str()) {
        return ResidueClass::DnaNucleotide;
    }
    if RNA_NUCLEOTIDES.contains(&component.as_str()) {
        return ResidueClass::RnaNucleotide;
    }
    if CARBOHYDRATES.contains(&component.as_str()) {
        return ResidueClass::Carbohydrate;
    }
    if is_water(&component) {
        return ResidueClass::Water;
    }
    let topology = residue.topology();
    let atoms = residue
        .atoms()
        .iter()
        .filter_map(|&atom| topology.atom(atom))
        .collect::<Vec<_>>();
    if atoms.len() == 1 && (atoms[0].formal_charge != 0 || is_ion(&component)) {
        return ResidueClass::Ion;
    }
    if is_explicit_water_atoms(&atoms) {
        return ResidueClass::Water;
    }
    ResidueClass::Other
}

/// The class of a molecule from its residues and polymer links, else from its
/// atoms; a molecule without evidence is a small molecule.
pub(super) fn molecule_class(molecule: Molecule<'_>) -> MoleculeClass {
    infer_molecule_class(molecule).unwrap_or(MoleculeClass::SmallMolecule)
}

fn infer_molecule_class(molecule: Molecule<'_>) -> Option<MoleculeClass> {
    let topology = molecule.topology();
    let residue_of = |atom: AtomIndex| topology.hierarchy.atom_residue(atom);
    let role_of = |atom: AtomIndex, kind: PolymerKind| {
        polymer::backbone_role(kind, polymer::atom_name(topology, atom)?)
    };
    let mut classes = BTreeMap::new();
    let mut class_of = |residue: ResidueIndex| {
        *classes.entry(residue).or_insert_with(|| {
            residue_class(topology.residue(residue).expect("atoms name live residues"))
        })
    };
    let atoms = molecule.atoms();
    let touched_residues = atoms
        .iter()
        .filter_map(|&atom| residue_of(atom))
        .collect::<BTreeSet<_>>();
    let all_in = |class: ResidueClass, class_of: &mut dyn FnMut(ResidueIndex) -> ResidueClass| {
        !touched_residues.is_empty()
            && atoms
                .iter()
                .all(|&atom| residue_of(atom).is_some_and(|residue| class_of(residue) == class))
    };

    if all_in(ResidueClass::Water, &mut class_of) {
        return Some(MoleculeClass::Water);
    }
    let payloads = atoms
        .iter()
        .map(|&atom| topology.atom(atom).expect("molecule atoms are live"))
        .collect::<Vec<_>>();
    if is_explicit_water_atoms(&payloads) {
        return Some(MoleculeClass::Water);
    }
    if payloads.len() == 1 && payloads[0].formal_charge != 0 {
        return Some(MoleculeClass::Ion);
    }
    // A metal ion with the waters it coordinates, as in hexaaquamagnesium,
    // is still an ion.
    if !touched_residues.is_empty()
        && touched_residues
            .iter()
            .any(|&residue| class_of(residue) == ResidueClass::Ion)
        && atoms.iter().all(|&atom| {
            residue_of(atom).is_some_and(|residue| {
                matches!(class_of(residue), ResidueClass::Ion | ResidueClass::Water)
            })
        })
    {
        return Some(MoleculeClass::Ion);
    }

    let mut peptide_edges = Vec::new();
    let mut nucleotide_edges = Vec::new();
    for &bond in molecule.bonds() {
        let bond = topology.bond(bond).expect("molecule bonds are live");
        if bond.order != BondOrder::Single {
            continue;
        }
        let (left, right) = (bond.a(), bond.b());
        let (Some(left_residue), Some(right_residue)) = (residue_of(left), residue_of(right))
        else {
            continue;
        };
        if left_residue == right_residue {
            continue;
        }
        let peptide = (
            role_of(left, PolymerKind::Peptide),
            role_of(right, PolymerKind::Peptide),
        );
        if matches!(
            peptide,
            (Some(BackboneRole::C), Some(BackboneRole::N))
                | (Some(BackboneRole::N), Some(BackboneRole::C))
        ) {
            peptide_edges.push((left_residue, right_residue));
        }
        let nucleic = (
            role_of(left, PolymerKind::NucleicAcid),
            role_of(right, PolymerKind::NucleicAcid),
        );
        if matches!(
            nucleic,
            (Some(BackboneRole::O3Prime), Some(BackboneRole::P))
                | (Some(BackboneRole::P), Some(BackboneRole::O3Prime))
        ) {
            nucleotide_edges.push((left_residue, right_residue));
        }
    }

    let protein = component_has_at_least(&peptide_edges, &mut class_of, ResidueClass::AminoAcid, 2);
    let (dna, rna, nucleic_conflict) = nucleic_evidence(&nucleotide_edges, &mut class_of);
    if nucleic_conflict || (protein && (dna || rna)) {
        return Some(MoleculeClass::Other);
    }
    if protein {
        return Some(MoleculeClass::Protein);
    }
    if dna && rna {
        return Some(MoleculeClass::Other);
    }
    if dna {
        return Some(MoleculeClass::Dna);
    }
    if rna {
        return Some(MoleculeClass::Rna);
    }
    if touched_residues
        .iter()
        .any(|&residue| class_of(residue) == ResidueClass::Carbohydrate)
    {
        return Some(MoleculeClass::Carbohydrate);
    }
    None
}

fn is_explicit_water_atoms(atoms: &[&Atom]) -> bool {
    let oxygen_count = atoms
        .iter()
        .filter(|atom| atom.element.atomic_number() == 8)
        .count();
    let graph_hydrogens = atoms
        .iter()
        .filter(|atom| atom.element.atomic_number() == 1)
        .count();
    let declared_hydrogens = atoms
        .iter()
        .filter(|atom| atom.element.atomic_number() == 8)
        .map(|atom| usize::from(atom.hydrogens.represented_count()))
        .sum::<usize>();
    oxygen_count == 1
        && atoms
            .iter()
            .all(|atom| matches!(atom.element.atomic_number(), 1 | 8))
        && graph_hydrogens + declared_hydrogens == 2
}

fn component_has_at_least(
    edges: &[(ResidueIndex, ResidueIndex)],
    class_of: &mut dyn FnMut(ResidueIndex) -> ResidueClass,
    class: ResidueClass,
    minimum: usize,
) -> bool {
    residue_components(edges).into_iter().any(|component| {
        component
            .iter()
            .filter(|&&residue| class_of(residue) == class)
            .count()
            >= minimum
    })
}

fn nucleic_evidence(
    edges: &[(ResidueIndex, ResidueIndex)],
    class_of: &mut dyn FnMut(ResidueIndex) -> ResidueClass,
) -> (bool, bool, bool) {
    let mut dna = false;
    let mut rna = false;
    let mut conflict = false;
    for component in residue_components(edges) {
        let dna_count = component
            .iter()
            .filter(|&&residue| class_of(residue) == ResidueClass::DnaNucleotide)
            .count();
        let rna_count = component
            .iter()
            .filter(|&&residue| class_of(residue) == ResidueClass::RnaNucleotide)
            .count();
        if dna_count > 0 && rna_count > 0 && dna_count + rna_count >= 2 {
            conflict = true;
        }
        dna |= dna_count >= 2;
        rna |= rna_count >= 2;
    }
    (dna, rna, conflict)
}

fn residue_components(edges: &[(ResidueIndex, ResidueIndex)]) -> Vec<BTreeSet<ResidueIndex>> {
    let mut adjacency = BTreeMap::<ResidueIndex, BTreeSet<ResidueIndex>>::new();
    for &(left, right) in edges {
        adjacency.entry(left).or_default().insert(right);
        adjacency.entry(right).or_default().insert(left);
    }
    let mut visited = BTreeSet::new();
    let mut components = Vec::new();
    for &seed in adjacency.keys() {
        if !visited.insert(seed) {
            continue;
        }
        let mut component = BTreeSet::new();
        let mut queue = VecDeque::from([seed]);
        while let Some(residue) = queue.pop_front() {
            component.insert(residue);
            for &neighbor in &adjacency[&residue] {
                if visited.insert(neighbor) {
                    queue.push_back(neighbor);
                }
            }
        }
        components.push(component);
    }
    components
}

const AMINO_ACIDS: &[&str] = &[
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
    "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
];
const DNA_NUCLEOTIDES: &[&str] = &["DA", "DC", "DG", "DT"];
const RNA_NUCLEOTIDES: &[&str] = &["A", "C", "G", "U"];
/// Water residue names of the PDB and of molecular dynamics force fields and
/// programs.
pub(crate) fn is_water(comp_id: &str) -> bool {
    [
        "HOH", "WAT", "DOD", "SOL", "TIP", "TIP3", "TIP4", "TIP5", "T3P", "T4P", "T5P", "SPC",
        "H2O", "HHO", "OHH",
    ]
    .iter()
    .any(|water| comp_id.eq_ignore_ascii_case(water))
}

/// Monatomic ion residue names of the PDB and of molecular dynamics force
/// fields, which `ATOM` records may carry but which are never polymer.
pub(crate) fn is_ion(comp_id: &str) -> bool {
    [
        "LI", "NA", "K", "RB", "CS", "MG", "CA", "SR", "BA", "MN", "FE", "FE2", "CO", "NI", "CU",
        "CU1", "ZN", "CD", "HG", "F", "CL", "BR", "IOD", "Li+", "Na+", "K+", "Rb+", "Cs+", "F-",
        "Cl-", "Br-", "I-", "MG2", "CA2", "ZN2", "LIT", "SOD", "POT", "RUB", "CES", "CAL", "CLA",
        "BAR", "CAD",
    ]
    .iter()
    .any(|ion| comp_id.eq_ignore_ascii_case(ion))
}

const CARBOHYDRATES: &[&str] = &[
    "GLC", "BGC", "GAL", "GLA", "MAN", "BMA", "FUC", "NAG", "NDG", "SIA",
];
