//! Provenance re-keyed to structures edited from their source.
use super::entities::follow_polymer_entities;
use super::{AtomProvenance, CoordinationProvenance, StructureProvenance, SymmetryLink};
use crate::fixed_u32_id::FixedId;
use crate::topology::{AtomIndex, ChainIndex, EditMap, Topology};

impl StructureProvenance {
    /// This provenance re-keyed to `edited`, which an edit of `source`
    /// published with `map`, as
    /// [`TopologyEditor::finish`](crate::topology::TopologyEditor::finish)
    /// returns them. Writers given the result state the source's coordination
    /// and entities for the edited structure.
    ///
    /// Each surviving atom's provenance moves to its published atom and
    /// takes the residue and atom name of its edited atom. Its source line and
    /// order, atom-site ID, label and author chain IDs, type symbol, residue
    /// key, occurrence, entity, and alternate location stay source facts.
    /// Deleted atoms lose their provenance, and added atoms have none. A
    /// coordination record or a link to a symmetry mate stays while both
    /// partners survive, and the crystal stays. The chains and residues of
    /// each polymer entity's instances are the published ones, and a residue
    /// the edit [renamed](crate::topology::TopologyEditor::set_residue_name)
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
    pub fn follow_edit(&self, source: &Topology, edited: &Topology, map: &EditMap) -> Self {
        self.follow(
            source,
            edited,
            |atom| map.atom(atom),
            |chain| map.chain(chain),
        )
    }

    /// This provenance of `source` re-keyed to `edited`, which an editor
    /// published with `published` after appending `source` with `appended`
    /// ([`TopologyEditor::append`](crate::topology::TopologyEditor::append)).
    /// Only the appended atoms have provenance, and the writers state their
    /// coordination; the mmCIF writer writes the other atoms as it does
    /// without provenance. Otherwise as [`Self::follow_edit`]: appended
    /// chains stay chains of their own, so a position of the appended
    /// structure's sequence takes only a residue that the edit added to its
    /// instance's appended chain, and an instance none of whose appended
    /// atoms survive has no chain.
    #[must_use]
    pub fn follow_append(
        &self,
        source: &Topology,
        edited: &Topology,
        appended: &EditMap,
        published: &EditMap,
    ) -> Self {
        self.follow(
            source,
            edited,
            |atom| published.atom(appended.atom(atom)?),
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
        published: impl Fn(AtomIndex) -> Option<AtomIndex>,
        published_chain: impl Fn(ChainIndex) -> Option<ChainIndex>,
    ) -> Self {
        let mut atoms = vec![None; edited.atom_count()];
        for (old, atom) in self.atoms.iter().enumerate() {
            let Some(atom) = atom else {
                continue;
            };
            let Some(new) = published(AtomIndex::from_index(old)) else {
                continue;
            };
            if let Some(slot) = atoms.get_mut(new.index()) {
                *slot = Some(followed_atom(atom, new, edited));
            }
        }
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
            atoms,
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

/// `atom`'s provenance for published atom `id`, with the residue and atom
/// name of the edited atom.
fn followed_atom(atom: &AtomProvenance, id: AtomIndex, edited: &Topology) -> AtomProvenance {
    let mut followed = atom.clone();
    let owned = |value: Option<&str>| value.map(str::to_owned);
    if let Some(residue) = edited.residue_of(id) {
        followed.asym_id = residue.chain().label_id().to_owned();
        followed.label_sequence_id = residue.label_seq_id();
        followed.author_sequence_id = owned(residue.author_seq_id());
        followed.insertion_code = owned(residue.insertion_code());
        followed.component_id = residue.name().to_owned();
        followed.label_component_id = owned(residue.label_comp_id());
        followed.auth_component_id = owned(residue.author_comp_id());
    }
    if let Some(name) = crate::topology::polymer::atom_name(edited, id) {
        followed.atom_name = name.to_owned();
    }
    followed
}
