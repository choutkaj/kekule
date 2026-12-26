//! Provenance re-keyed to structures edited from their source.
use std::collections::BTreeMap;

use super::crystal::SymmetryLink;
use super::sequences::follow_polymer_entities;
use super::types::{
    AtomProvenance, CoordinationProvenance, InstanceProvenance, StructureProvenance,
};
use crate::structure::StructureAppend;
use crate::topology::edit::EditCorrespondence;
use crate::topology::{ChainId, InstanceAtomId, MoleculeInstanceId, Topology};

impl StructureProvenance {
    /// This provenance re-keyed to `edited`, which an editor published from
    /// `source` with `correspondence`, as
    /// [`StructureEditor::finish_with_correspondence`](crate::structure::StructureEditor::finish_with_correspondence)
    /// returns them. Writers given the result state the source's coordination
    /// and entities for the edited structure.
    ///
    /// Each surviving atom's provenance moves to its published atom and
    /// instance and takes the chain, residue, and atom identifiers of its
    /// edited atom site. Its source line and order, atom-site ID, residue key,
    /// occurrence, entity, and alternate location stay source facts. Deleted
    /// atoms lose their provenance, and added atoms have none. A coordination
    /// record or a link to a symmetry mate stays while both partners survive,
    /// and the crystal stays. The chains and residues of
    /// each polymer entity's instances are the published ones, and a residue
    /// the edit [renamed](crate::topology::edit::TopologyEditor::set_residue_name)
    /// renames its monomer in the sequence. Where the instances of an entity
    /// then differ, the monomer is the first instance's and the others are its
    /// [alternatives](super::EntityMonomer::alternatives). The rest describes
    /// the source and stays as it is.
    ///
    /// A residue the edit adds takes its place in the sequence. A
    /// [position](super::PolymerEntityInstance::positions) that no source
    /// residue fills takes the residue of its instance's chain that has the
    /// label sequence number of the position's monomer, no insertion code or
    /// the position's, and the name of that monomer or of one of its
    /// alternatives, as the source or the edit names them. Of several such
    /// residues it takes the first in chain order, and no residue fills two
    /// positions. A residue of another name at that number fills none, and
    /// neither does a residue without a label sequence number. So a
    /// position is unobserved while the source observes no residue there and
    /// the edit adds none, and after an edit that deletes its residue and
    /// adds no other. The chain of an instance stays its chain while the
    /// edit keeps it, also when none of its source atoms survive, as when
    /// the edit builds its residues anew. An instance whose chain the edit
    /// removed has no chain and no observed position.
    #[must_use]
    pub fn follow_edit(
        &self,
        source: &Topology,
        edited: &Topology,
        correspondence: &EditCorrespondence,
    ) -> Self {
        self.follow(
            source,
            edited,
            |atom| {
                let index = correspondence.atoms().published(source.atom_index(atom)?)?;
                Some(edited.atom_at(index)?.id())
            },
            |chain| correspondence.chains().published(chain),
        )
    }

    /// This provenance re-keyed to `edited`, which an editor published with
    /// `correspondence` after appending the structure it describes
    /// with `append`. Only the appended atoms have provenance, and the
    /// writers state their coordination; the mmCIF writer writes the other
    /// atoms as it does without provenance. Otherwise as [`Self::follow_edit`]:
    /// appended chains stay chains of their own, so a position of the
    /// appended structure's sequence takes only a residue that the edit added
    /// to its instance's appended chain, and an instance none of whose
    /// appended atoms survive has no chain.
    #[must_use]
    pub fn follow_append(
        &self,
        append: &StructureAppend,
        edited: &Topology,
        correspondence: &EditCorrespondence,
    ) -> Self {
        self.follow(
            append.source_topology(),
            edited,
            |atom| Some(correspondence.atom(append.atom(atom)?)?.0),
            |_| None,
        )
    }

    /// This provenance of `source` re-keyed to `edited`, with `published`
    /// naming each source atom's published atom, and `published_chain` the
    /// published chain of a source chain when the edit states one.
    fn follow(
        &self,
        source: &Topology,
        edited: &Topology,
        published: impl Fn(InstanceAtomId) -> Option<InstanceAtomId>,
        published_chain: impl Fn(ChainId) -> Option<ChainId>,
    ) -> Self {
        let mut instances = BTreeMap::<MoleculeInstanceId, InstanceProvenance>::new();
        for instance in &self.instances {
            for atom in &instance.atoms {
                let Some(id) = published(atom.atom) else {
                    continue;
                };
                let target = instances
                    .entry(id.instance())
                    .or_insert_with(|| InstanceProvenance {
                        molecule: id.instance(),
                        coordinate_model_id: instance.coordinate_model_id.clone(),
                        asym_ids: Vec::new(),
                        entity_ids: Vec::new(),
                        entity_kinds: Vec::new(),
                        atoms: Vec::new(),
                    });
                for kind in &instance.entity_kinds {
                    if !target.entity_kinds.contains(kind) {
                        target.entity_kinds.push(kind.clone());
                    }
                }
                target.atoms.push(followed_atom(atom, id, edited));
            }
        }
        let instances = instances
            .into_values()
            .map(|mut instance| {
                instance
                    .atoms
                    .sort_by_key(|atom| edited.atom_index(atom.atom));
                instance.asym_ids = distinct(instance.atoms.iter().map(|atom| &atom.asym_id));
                instance.entity_ids = distinct(
                    instance
                        .atoms
                        .iter()
                        .filter_map(|atom| atom.entity_id.as_ref()),
                );
                instance
            })
            .collect();
        let coordination = self
            .coordination
            .iter()
            .filter_map(|record| {
                let [a, b] = record.atoms;
                Some(CoordinationProvenance {
                    atoms: [published(a)?, published(b)?],
                    connection_id: record.connection_id.clone(),
                    connection_type: record.connection_type.clone(),
                    source_line: record.source_line,
                })
            })
            .collect();
        let symmetry_links = self
            .symmetry_links
            .iter()
            .filter_map(|link| {
                let [a, b] = link.atoms;
                Some(SymmetryLink {
                    atoms: [published(a)?, published(b)?],
                    ..link.clone()
                })
            })
            .collect();
        Self {
            instances,
            coordination,
            symmetry_links,
            crystal: self.crystal.clone(),
            block_name: self.block_name.clone(),
            entity_definitions: self.entity_definitions,
            coordinate_models: self.coordinate_models,
            selected_model: self.selected_model.clone(),
            ignored_coordinate_models: self.ignored_coordinate_models.clone(),
            space_group: self.space_group.clone(),
            polymer_entities: follow_polymer_entities(
                &self.polymer_entities,
                source,
                edited,
                &published,
                published_chain,
            ),
            assemblies: self.assemblies.clone(),
        }
    }
}

/// `atom`'s provenance for published atom `id`, with the identifiers of its
/// edited atom site.
fn followed_atom(atom: &AtomProvenance, id: InstanceAtomId, edited: &Topology) -> AtomProvenance {
    let mut followed = atom.clone();
    followed.atom = id;
    let Some(site) = edited.atom(id).and_then(|atom| atom.atom_site()) else {
        return followed;
    };
    let owned = |value: Option<&str>| value.map(str::to_owned);
    let metadata = site.metadata();
    let residue = site.residue();
    followed.asym_id = residue.chain().label_id().to_owned();
    followed.label_asym_id = owned(metadata.label_asym_id());
    followed.auth_asym_id = owned(metadata.auth_asym_id());
    followed.label_sequence_id = residue.label_seq_id();
    followed.author_sequence_id = owned(residue.author_seq_id());
    followed.insertion_code = owned(residue.insertion_code());
    followed.component_id = residue.name().to_owned();
    followed.label_component_id = owned(residue.label_comp_id());
    followed.auth_component_id = owned(residue.author_comp_id());
    followed.label_atom_name = owned(metadata.label_atom_id());
    followed.auth_atom_name = owned(metadata.auth_atom_id());
    if let Some(name) = metadata.label_atom_id().or(metadata.auth_atom_id()) {
        followed.atom_name = name.to_owned();
    }
    if let Some(symbol) = metadata.type_symbol() {
        followed.type_symbol = symbol.to_owned();
    }
    followed
}

/// The distinct values in first-seen order.
fn distinct<'a>(values: impl Iterator<Item = &'a String>) -> Vec<String> {
    let mut seen = Vec::<String>::new();
    for value in values {
        if !seen.contains(value) {
            seen.push(value.clone());
        }
    }
    seen
}
