use std::collections::{BTreeMap, BTreeSet, VecDeque};

use crate::molecule::{BondOrder, Molecule};

use super::polymer::{self, BackboneRole, PolymerKind};

use super::{
    AtomSiteId, Hierarchy, AtomIndex, MoleculeClass, MoleculeDefinition, MoleculeDefinitionId,
    MoleculeInstance, ResidueClass, ResidueIndex,
};

/// Which residues publication classifies.
pub(super) enum ResiduePlan<'a> {
    /// Every residue: the listed classes are kept, the rest inferred.
    All(&'a BTreeMap<ResidueIndex, ResidueClass>),
    /// Only the listed residues are inferred; the rest keep their classes.
    Only(&'a [ResidueIndex]),
}

/// The classification inputs of one publication besides its definitions.
pub(super) struct Classification<'a> {
    pub(super) instances: &'a [MoleculeInstance],
    /// The site placing an atom, if any.
    pub(super) site_of: &'a dyn Fn(AtomIndex) -> Option<AtomSiteId>,
    pub(super) molecule_overrides: &'a BTreeMap<MoleculeDefinitionId, MoleculeClass>,
    /// The class each definition keeps unless new evidence arrives, by ID.
    pub(super) preserved_molecule_classes: &'a [Option<MoleculeClass>],
    pub(super) appended_instances_start: Option<usize>,
    pub(super) residues: ResiduePlan<'a>,
}

pub(super) fn finalize(
    definitions: &mut [MoleculeDefinition],
    hierarchy: &mut Hierarchy,
    inputs: Classification<'_>,
) {
    let Classification {
        instances,
        site_of,
        molecule_overrides,
        preserved_molecule_classes,
        appended_instances_start,
        residues,
    } = inputs;
    let infer = |residue: ResidueIndex, hierarchy: &Hierarchy| {
        infer_residue_class(residue, hierarchy, definitions, instances)
    };
    match residues {
        ResiduePlan::All(overrides) => {
            for residue in hierarchy.residue_ids() {
                let class = overrides
                    .get(&residue)
                    .copied()
                    .unwrap_or_else(|| infer(residue, hierarchy));
                hierarchy.set_residue_class(residue, class);
            }
        }
        ResiduePlan::Only(residues) => {
            for &residue in residues {
                let class = infer(residue, hierarchy);
                hierarchy.set_residue_class(residue, class);
            }
        }
    }

    // Only definitions that may be inferred need evidence: explicit classes
    // win, and a preserved class is reconsidered only when an appended
    // instance brings evidence. Unchanged definitions of a large system
    // cost nothing.
    let inferable =
        |definition: MoleculeDefinitionId| !molecule_overrides.contains_key(&definition);
    let preserved = |definition: MoleculeDefinitionId| {
        preserved_molecule_classes
            .get(definition.index())
            .copied()
            .flatten()
    };
    let mut has_new_evidence = vec![false; definitions.len()];
    if let Some(start) = appended_instances_start {
        for instance in instances.iter().skip(start) {
            let definition = instance.definition();
            if inferable(definition)
                && preserved(definition).is_some()
                && !has_new_evidence[definition.index()]
            {
                let molecule = definitions[definition.index()].molecule();
                has_new_evidence[definition.index()] =
                    infer_instance_class(instance, molecule, hierarchy, site_of).is_some();
            }
        }
    }
    let mut evidence = vec![BTreeSet::new(); definitions.len()];
    for instance in instances {
        let definition = instance.definition();
        if !inferable(definition)
            || (preserved(definition).is_some() && !has_new_evidence[definition.index()])
        {
            continue;
        }
        let molecule = definitions[definition.index()].molecule();
        if let Some(class) = infer_instance_class(instance, molecule, hierarchy, site_of) {
            evidence[definition.index()].insert(class);
        }
    }

    for definition in definitions {
        let id = definition.id();
        definition.class = molecule_overrides
            .get(&id)
            .copied()
            .or_else(|| {
                // A resumed builder's new informative instance can change or
                // conflict with the evidence for a reused definition. Explicit
                // assignments still win; ordinary appends preserve cached classes.
                preserved(id).filter(|_| !has_new_evidence[id.index()])
            })
            .unwrap_or_else(|| {
                let classes = &evidence[id.index()];
                match classes.len() {
                    0 => MoleculeClass::SmallMolecule,
                    1 => *classes.iter().next().expect("one class is present"),
                    _ => MoleculeClass::Other,
                }
            });
    }
}

fn infer_residue_class(
    residue: ResidueIndex,
    hierarchy: &Hierarchy,
    definitions: &[MoleculeDefinition],
    instances: &[MoleculeInstance],
) -> ResidueClass {
    let labels = hierarchy.residue_labels(residue);
    let component = labels
        .label_comp_id()
        .or(labels.author_comp_id())
        .unwrap_or_else(|| labels.name())
        .trim()
        .to_ascii_uppercase();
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

    let atoms = hierarchy
        .residue_sites(residue)
        .iter()
        .filter_map(|&site| topology_atom(hierarchy.site_atom(site), definitions, instances))
        .collect::<Vec<_>>();
    if atoms.len() == 1 && (atoms[0].formal_charge != 0 || is_ion(&component)) {
        return ResidueClass::Ion;
    }
    if is_explicit_water_atoms(&atoms) {
        return ResidueClass::Water;
    }
    ResidueClass::Other
}

fn topology_atom<'a>(
    atom: AtomIndex,
    definitions: &'a [MoleculeDefinition],
    instances: &[MoleculeInstance],
) -> Option<&'a crate::molecule::Atom> {
    let instance = instances.get(atom.instance().index())?;
    definitions
        .get(instance.definition().index())?
        .molecule()
        .atom(atom.atom())
}

fn infer_instance_class(
    instance: &MoleculeInstance,
    molecule: &Molecule,
    hierarchy: &Hierarchy,
    site_of: &dyn Fn(AtomIndex) -> Option<AtomSiteId>,
) -> Option<MoleculeClass> {
    let residue_of = |atom: AtomIndex| site_of(atom).map(|site| hierarchy.site_residue(site));
    let role_of = |atom: AtomIndex, kind: PolymerKind| {
        let metadata = hierarchy.site_metadata(site_of(atom)?);
        polymer::backbone_role(kind, polymer::atom_name(metadata)?)
    };
    let class_of = |residue: ResidueIndex| hierarchy.residue_class(residue);
    let qualified_atoms = molecule
        .atom_ids()
        .map(|atom| AtomIndex::new(instance.id(), atom))
        .collect::<Vec<_>>();
    let touched_residues = qualified_atoms
        .iter()
        .filter_map(|&atom| residue_of(atom))
        .collect::<BTreeSet<_>>();

    if !touched_residues.is_empty()
        && qualified_atoms.iter().all(|&atom| {
            residue_of(atom).is_some_and(|residue| class_of(residue) == ResidueClass::Water)
        })
    {
        return Some(MoleculeClass::Water);
    }
    if is_explicit_water(molecule) {
        return Some(MoleculeClass::Water);
    }
    if molecule.atom_count() == 1
        && molecule
            .atoms()
            .next()
            .is_some_and(|(_, atom)| atom.formal_charge != 0)
    {
        return Some(MoleculeClass::Ion);
    }
    if !touched_residues.is_empty()
        && qualified_atoms.iter().all(|&atom| {
            residue_of(atom).is_some_and(|residue| class_of(residue) == ResidueClass::Ion)
        })
    {
        return Some(MoleculeClass::Ion);
    }

    let mut peptide_edges = Vec::new();
    let mut nucleotide_edges = Vec::new();
    for (_, bond) in molecule.bonds() {
        if bond.order != BondOrder::Single {
            continue;
        }
        let left = AtomIndex::new(instance.id(), bond.a());
        let right = AtomIndex::new(instance.id(), bond.b());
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

    let protein = component_has_at_least(&peptide_edges, &class_of, ResidueClass::AminoAcid, 2);
    let (dna, rna, nucleic_conflict) = nucleic_evidence(&nucleotide_edges, &class_of);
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

fn is_explicit_water(molecule: &Molecule) -> bool {
    let atoms = molecule.atoms().map(|(_, atom)| atom).collect::<Vec<_>>();
    is_explicit_water_atoms(&atoms)
}

fn is_explicit_water_atoms(atoms: &[&crate::molecule::Atom]) -> bool {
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
    class_of: &impl Fn(ResidueIndex) -> ResidueClass,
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
    class_of: &impl Fn(ResidueIndex) -> ResidueClass,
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
