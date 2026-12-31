//! What a source states beyond the structure it was read into.
use std::collections::{HashMap, HashSet};

use crate::assembly::Assembly;
use kekule_core::crystal::Crystal;
use kekule_core::fixed_u32_id::FixedId;
use kekule_core::topology::{AtomIndex, Molecule, ResidueIndex, Topology};

use super::{AtomProvenance, EntityKind, PolymerEntity, SymmetryLink};

/// What the source of one structure states beyond the structure itself: the
/// block and coordinate model it was read from, each atom's source identity,
/// metal coordination, the crystal and links to its symmetry mates, polymer
/// entities, and biological assemblies.
///
/// It holds facts of the source, not how well reading went; the
/// [`StructureInterpretationReport`](crate::formats::StructureInterpretationReport)
/// holds that. Writers state it again, the
/// [native format](kekule_native::native) stores it, and [`Self::follow_edit`] keeps
/// it for an edited structure.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StructureProvenance {
    #[doc(hidden)]
    pub block_name: String,
    #[doc(hidden)]
    pub entity_definitions: usize,
    #[doc(hidden)]
    pub coordinate_models: usize,
    #[doc(hidden)]
    pub selected_model: Option<String>,
    #[doc(hidden)]
    pub ignored_coordinate_models: Vec<String>,
    #[doc(hidden)]
    pub space_group: Option<String>,
    #[doc(hidden)]
    pub crystal: Option<Crystal>,
    #[doc(hidden)]
    pub atoms: Vec<Option<AtomProvenance>>,
    #[doc(hidden)]
    pub coordination: Vec<[AtomIndex; 2]>,
    #[doc(hidden)]
    pub symmetry_links: Vec<SymmetryLink>,
    #[doc(hidden)]
    pub polymer_entities: Vec<PolymerEntity>,
    #[doc(hidden)]
    pub assemblies: Vec<Assembly>,
}

impl StructureProvenance {
    /// The interpreted mmCIF data block's name, or the PDB entry's ID code
    /// from its `HEADER` record (empty without one).
    pub fn block_name(&self) -> &str {
        &self.block_name
    }

    /// The number of `_entity` definitions in the block; `0` for PDB entries.
    pub const fn entity_definitions(&self) -> usize {
        self.entity_definitions
    }

    /// The number of coordinate models in the source.
    pub const fn coordinate_models(&self) -> usize {
        self.coordinate_models
    }

    /// The ID of the interpreted coordinate model.
    pub fn selected_model(&self) -> Option<&str> {
        self.selected_model.as_deref()
    }

    /// The IDs of the source's other coordinate models, in source order.
    pub fn ignored_coordinate_models(&self) -> &[String] {
        &self.ignored_coordinate_models
    }

    /// The space group, other than P 1, that the source states with its unit
    /// cell. The coordinates are then the crystal's asymmetric unit, so the
    /// structure has no periodic cell. `None` for any other source.
    pub fn space_group(&self) -> Option<&str> {
        self.space_group.as_deref()
    }

    /// The crystal the source states: its unit cell, placed as the source
    /// fractionalizes its coordinates, and its space group, P 1 included.
    /// [`symmetry_mates`](kekule_core::crystal::symmetry_mates) finds the
    /// structure's neighbours in it. `None` when the source states no cell
    /// or space group, or states ones that cannot be read; the report's
    /// issues say which.
    ///
    /// The space group's operations are those the source lists, in its
    /// order, when it lists them (`_space_group_symop.operation_xyz`,
    /// `_symmetry_equiv.pos_as_xyz`, PDB `REMARK 290`), and else those of
    /// the setting it names.
    ///
    /// The crystal is in the coordinate frame of the source. An edit of the
    /// structure keeps it, also one that moves the atoms: after a rigid
    /// motion of the whole structure the crystal no longer fits the
    /// coordinates.
    pub fn crystal(&self) -> Option<&Crystal> {
        self.crystal.as_ref()
    }

    /// The connection records between atoms of two symmetry copies, in
    /// record order; see [`SymmetryLink`].
    pub fn symmetry_links(&self) -> &[SymmetryLink] {
        &self.symmetry_links
    }

    /// The number of molecules of `topology` with a polymer or branched
    /// entity.
    pub fn macromolecules(&self, topology: &Topology) -> usize {
        self.count_molecules(topology, EntityKind::is_macro)
    }

    /// The number of molecules of `topology` that are not macromolecules,
    /// water included.
    pub fn small_molecules(&self, topology: &Topology) -> usize {
        topology.molecule_count() - self.macromolecules(topology)
    }

    /// The number of molecules of `topology` with a water entity.
    pub fn solvent_molecules(&self, topology: &Topology) -> usize {
        self.count_molecules(topology, |kind| *kind == EntityKind::Water)
    }

    fn count_molecules(&self, topology: &Topology, holds: impl Fn(&EntityKind) -> bool) -> usize {
        topology
            .molecules()
            .filter(|&molecule| self.entity_kinds(molecule).iter().any(&holds))
            .count()
    }

    /// The source identity of `atom`, or `None` when the source has no atom
    /// there, such as for an atom an edit added.
    pub fn atom(&self, atom: AtomIndex) -> Option<&AtomProvenance> {
        self.atoms.get(atom.index())?.as_ref()
    }

    /// The source identity of every atom, in atom order; `None` for atoms
    /// the source has not, such as those an edit added.
    pub fn atoms(&self) -> &[Option<AtomProvenance>] {
        &self.atoms
    }

    /// The entity kinds of `molecule`'s atoms, sorted and distinct.
    pub fn entity_kinds(&self, molecule: Molecule<'_>) -> Vec<EntityKind> {
        let mut kinds = molecule
            .atoms()
            .iter()
            .filter_map(|&atom| Some(self.atom(atom)?.entity_kind.clone()))
            .collect::<Vec<_>>();
        kinds.sort_unstable();
        kinds.dedup();
        kinds
    }

    /// The source entity IDs of `molecule`'s atoms, sorted and distinct;
    /// empty for PDB entries.
    pub fn entity_ids(&self, molecule: Molecule<'_>) -> Vec<&str> {
        let mut ids = molecule
            .atoms()
            .iter()
            .filter_map(|&atom| self.atom(atom)?.entity_id.as_deref())
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        ids
    }

    /// The partners of each metal coordination record the source states
    /// between residues, such as an mmCIF `metalc` row or a PDB `LINK` from a
    /// metal to a non-metal, in record order and each pair as its record
    /// names it.
    ///
    /// By default readers keep these records here rather than as bonds, so a
    /// metal ion, its ligands, and the protein that coordinates it stay
    /// separate molecules, and the mmCIF and PDB writers state them again.
    /// [`CoordinationReading::DativeBonds`](crate::formats::CoordinationReading::DativeBonds)
    /// reads them as dative bonds instead, which leaves none here.
    /// Coordination within one residue, such as heme's Fe-N bonds, is always a
    /// dative bond.
    pub fn coordination(&self) -> &[[AtomIndex; 2]] {
        &self.coordination
    }

    /// The coordination records that still match `topology`, bound to its
    /// atoms, as writers state them again. Each partner is found by the
    /// identity recorded for it: chain, residue numbers, insertion
    /// code, component, and occurrence among the chain's residues with those
    /// identifiers, then the atom name. The atom with the
    /// recorded index is the partner while it carries that identity;
    /// otherwise the one atom that carries it is. A structure edited
    /// since it was read numbers its atoms anew, so provenance should follow
    /// the edit first; see [`Self::follow_edit`]. A record whose partner no
    /// atom carries, or several without the recorded index, does not
    /// match.
    pub(crate) fn coordination_in(&self, topology: &Topology) -> CoordinationMatch {
        let partners = self
            .coordination
            .iter()
            .flatten()
            .copied()
            .collect::<HashSet<_>>();
        let source_atoms = || {
            self.atoms
                .iter()
                .enumerate()
                .filter_map(|(index, atom)| Some((AtomIndex::from_index(index), atom.as_ref()?)))
        };
        let occurrences = source_occurrences(source_atoms().map(|(_, atom)| atom));
        // The atoms carrying each partner's identity.
        let mut found = HashMap::<SiteIdentity<'_>, Vec<AtomIndex>>::new();
        let identities = source_atoms()
            .filter(|(index, _)| partners.contains(index))
            .map(|(index, atom)| {
                let identity = SiteIdentity::of_source(atom, occurrences[&source_residue(atom)]);
                found.insert(identity, Vec::new());
                (index, identity)
            })
            .collect::<HashMap<_, _>>();
        let residues = residue_occurrences(topology);
        for residue in topology.residues() {
            for &atom in residue.atoms() {
                let identity =
                    SiteIdentity::of_atom(topology, atom, residue, residues[&residue.index()]);
                if let Some(atoms) = found.get_mut(&identity) {
                    atoms.push(atom);
                }
            }
        }
        let bound = |atom: AtomIndex| match found[identities.get(&atom)?].as_slice() {
            carriers if carriers.contains(&atom) => Some(atom),
            [only] => Some(*only),
            _ => None,
        };
        let mut records = Vec::new();
        let mut unmatched = 0;
        for record in &self.coordination {
            match record.map(bound) {
                [Some(a), Some(b)] => records.push([a, b]),
                _ => unmatched += 1,
            }
        }
        CoordinationMatch { records, unmatched }
    }

    /// The polymer entities the block states, in the block's order, with
    /// their canonical sequences and the structure's residues at each position.
    /// A PDB entry has one for each chain whose `SEQRES` sequence places its
    /// residues. Entities whose
    /// monomers neither `_entity_poly_seq` nor the atom sites give are left
    /// out. [`crate::sequence`] gives the sequences of the chains of any
    /// topology.
    pub fn polymer_entities(&self) -> &[PolymerEntity] {
        &self.polymer_entities
    }

    /// The biological assemblies the source states, in source order: mmCIF
    /// `_pdbx_struct_assembly`, PDB `REMARK 350` biomolecules. Assemblies
    /// that cannot be read are left out, with an issue each.
    /// [`assembly::assemble`](kekule_analysis::assembly::assemble) builds one.
    pub fn assemblies(&self) -> &[Assembly] {
        &self.assemblies
    }
}

/// The identifiers of one residue, which several residues of a chain may
/// share.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct ResidueIdentity<'a> {
    chain: &'a str,
    label_seq_id: Option<i32>,
    author_seq_id: Option<&'a str>,
    insertion_code: Option<&'a str>,
    component: &'a str,
}

impl<'a> ResidueIdentity<'a> {
    fn of_source(atom: &'a AtomProvenance) -> Self {
        Self {
            chain: &atom.asym_id,
            label_seq_id: atom.label_sequence_id,
            author_seq_id: atom.author_sequence_id.as_deref(),
            insertion_code: atom.insertion_code.as_deref(),
            component: &atom.component_id,
        }
    }

    fn of_residue(residue: kekule_core::topology::ResidueView<'a>) -> Self {
        Self {
            chain: residue.chain().label_id(),
            label_seq_id: residue.label_seq_id(),
            author_seq_id: residue.author_seq_id(),
            insertion_code: residue.insertion_code(),
            component: residue.name(),
        }
    }
}

/// The identity of one atom, by which coordination records find their atoms
/// in a structure: its residue's identifiers and occurrence among the
/// residues that share them, and its name.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct SiteIdentity<'a> {
    residue: ResidueIdentity<'a>,
    occurrence: usize,
    atom_name: Option<&'a str>,
}

impl<'a> SiteIdentity<'a> {
    fn of_source(atom: &'a AtomProvenance, occurrence: usize) -> Self {
        Self {
            residue: ResidueIdentity::of_source(atom),
            occurrence,
            atom_name: Some(&atom.atom_name),
        }
    }

    fn of_atom(
        topology: &'a Topology,
        atom: AtomIndex,
        residue: kekule_core::topology::ResidueView<'a>,
        occurrence: usize,
    ) -> Self {
        Self {
            residue: ResidueIdentity::of_residue(residue),
            occurrence,
            atom_name: kekule_core::topology::polymer::atom_name(topology, atom),
        }
    }
}

/// A source residue: its identifiers, residue key, and source occurrence.
type SourceResidue<'a> = (ResidueIdentity<'a>, &'a str, Option<usize>);

fn source_residue(atom: &AtomProvenance) -> SourceResidue<'_> {
    (
        ResidueIdentity::of_source(atom),
        &atom.residue_key,
        atom.occurrence,
    )
}

/// The occurrence of each source residue among the residues with its
/// identifiers, by source order.
fn source_occurrences<'a>(
    atoms: impl Iterator<Item = &'a AtomProvenance>,
) -> HashMap<SourceResidue<'a>, usize> {
    let mut first = HashMap::<SourceResidue<'_>, usize>::new();
    for atom in atoms {
        let order = first
            .entry(source_residue(atom))
            .or_insert(atom.source_order);
        *order = (*order).min(atom.source_order);
    }
    let mut shared = HashMap::<ResidueIdentity<'_>, Vec<(usize, SourceResidue<'_>)>>::new();
    for (&residue, &order) in &first {
        shared.entry(residue.0).or_default().push((order, residue));
    }
    shared
        .into_values()
        .flat_map(|mut residues| {
            residues.sort_unstable_by_key(|&(order, _)| order);
            residues
                .into_iter()
                .enumerate()
                .map(|(occurrence, (_, residue))| (residue, occurrence))
        })
        .collect()
}

/// The occurrence of each residue of `topology` among the residues of its
/// chain with its identifiers, in chain order.
fn residue_occurrences(topology: &Topology) -> HashMap<ResidueIndex, usize> {
    let mut seen = HashMap::<ResidueIdentity<'_>, usize>::new();
    let mut occurrences = HashMap::new();
    for chain in topology.chains() {
        for residue in chain.residues() {
            let count = seen
                .entry(ResidueIdentity::of_residue(residue))
                .or_default();
            occurrences.insert(residue.index(), *count);
            *count += 1;
        }
    }
    occurrences
}

/// The coordination records that match a topology; see
/// [`StructureProvenance::coordination_in`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct CoordinationMatch {
    /// The partners of each matching record, in record order.
    #[doc(hidden)]
    pub records: Vec<[AtomIndex; 2]>,
    /// The records that do not match.
    #[doc(hidden)]
    pub unmatched: usize,
}
