//! Assembly of a topology restored from stored parts.
//!
//! The native restore path (`io::native::restore`) checks the parts; this
//! assembly checks nothing and keeps stored classes instead of inferring
//! them again, so inference rules can change without changing a stored
//! topology.

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::fixed_u32_id::FixedId;
use crate::molecule::Molecule;
use crate::properties::TopologyProperties;

use super::dense_order::DenseOrder;
use super::hierarchy_index::HierarchyIndex;
use super::{
    HierarchyBuilder, InstanceAtomId, InstanceBondId, LayoutId, MoleculeClass, MoleculeDefinition,
    MoleculeDefinitionId, MoleculeInstance, MoleculeInstanceId, Topology,
};

impl Topology {
    /// Assembles a topology from parts the restore path checked: each
    /// definition with its class and whether the class is explicit, the
    /// definition of each instance, the dense atom order if stored, the
    /// hierarchy, and the properties, sized to the published entities.
    pub(crate) fn restored(
        definitions: Vec<(Arc<Molecule>, MoleculeClass, bool)>,
        instances: Vec<MoleculeDefinitionId>,
        atom_order: Option<Vec<InstanceAtomId>>,
        hierarchy: HierarchyBuilder,
        properties: TopologyProperties,
    ) -> Self {
        let mut overrides = BTreeMap::new();
        let definitions = definitions
            .into_iter()
            .enumerate()
            .map(|(index, (molecule, class, explicit))| {
                let id = MoleculeDefinitionId::from_index(index);
                if explicit {
                    overrides.insert(id, class);
                }
                MoleculeDefinition {
                    id,
                    molecule,
                    class,
                    default_perception: false,
                }
            })
            .collect::<Vec<_>>();
        let instances = instances
            .into_iter()
            .enumerate()
            .map(|(index, definition)| MoleculeInstance {
                id: MoleculeInstanceId::from_index(index),
                definition,
            })
            .collect::<Vec<_>>();
        let (mut atoms, mut bonds) = (DenseOrder::default(), DenseOrder::default());
        for instance in &instances {
            let molecule = definitions[instance.definition.index()].molecule();
            assert!(
                atoms.can_extend(molecule.atom_count()) && bonds.can_extend(molecule.bond_count()),
                "the decoder bounds a topology's atoms and bonds by its capacity"
            );
            atoms.push_instance(
                molecule.graph().atom_slot_count(),
                molecule
                    .atom_ids()
                    .map(|atom| InstanceAtomId::new(instance.id, atom)),
            );
            bonds.push_instance(
                molecule.graph().bond_slot_count(),
                molecule
                    .bond_ids()
                    .map(|bond| InstanceBondId::new(instance.id, bond)),
            );
        }
        if let Some(order) = atom_order {
            atoms
                .reorder(order)
                .expect("the restore path checked the atom order");
        }
        let hierarchy = hierarchy.into_parts().0;
        let mut properties = properties;
        let dimensions = [
            instances.len(),
            atoms.len(),
            bonds.len(),
            hierarchy.chain_count(),
            hierarchy.residue_count(),
            hierarchy.atom_site_count(),
        ];
        properties.resize_domains(dimensions);
        debug_assert!(properties.validate_dimensions(dimensions).is_ok());
        let hierarchy_index = HierarchyIndex::new(&hierarchy, &atoms, instances.len());
        Topology {
            definitions,
            instances,
            atom_order: Arc::new(atoms),
            bond_order: Arc::new(bonds),
            hierarchy: Arc::new(hierarchy),
            hierarchy_index: Arc::new(hierarchy_index),
            molecule_class_overrides: overrides,
            properties: Arc::new(properties),
            layout: LayoutId::mint(),
        }
    }
}
