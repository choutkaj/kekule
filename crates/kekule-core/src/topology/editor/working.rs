//! The editor's graph, kept inside a topology so the editor can lend its
//! working chemistry to anything that reads a [`Topology`].
use std::ops::{Deref, DerefMut};
use std::sync::OnceLock;

use crate::topology::graph::{Graph, Removals};
use crate::topology::hierarchy::Hierarchy;
use crate::topology::{LayoutId, Topology, TopologyProperties};

/// The editor's graph. It reads and writes as a [`Graph`]; [`Self::lend`]
/// shows it as a topology with an empty hierarchy and no property values.
pub(crate) struct Working {
    topology: Topology,
    /// The copy [`Self::lend`] gives while stereo rows are removed.
    without_removed_stereo: Option<Box<Topology>>,
}

/// A topology of `graph` alone, of a layout no perception fits yet, with
/// an empty hierarchy and no properties.
fn bare(graph: Graph) -> Topology {
    let (atoms, bonds) = (graph.atom_count(), graph.bond_count());
    Topology {
        graph: std::sync::Arc::new(graph),
        hierarchy: std::sync::Arc::new(Hierarchy::empty(atoms)),
        properties: std::sync::Arc::new(TopologyProperties::with_rows(atoms, bonds, 0, 0)),
        layout: LayoutId::mint(),
        components: std::sync::Arc::new(OnceLock::new()),
    }
}

impl Working {
    /// The hierarchy and properties are sized on the first loan.
    pub(super) fn new(graph: Graph) -> Self {
        Self {
            topology: Topology {
                graph: std::sync::Arc::new(graph),
                hierarchy: std::sync::Arc::new(Hierarchy::empty(0)),
                properties: std::sync::Arc::new(TopologyProperties::default()),
                layout: LayoutId::mint(),
                components: std::sync::Arc::new(OnceLock::new()),
            },
            without_removed_stereo: None,
        }
    }

    /// The graph, as the editor holds it.
    pub(super) fn into_graph(self) -> Graph {
        std::sync::Arc::unwrap_or_clone(self.topology.graph)
    }

    /// The graph as a topology of a new layout, so no perception computed
    /// before the last edit fits it, with an empty hierarchy and empty
    /// property tables of its atoms and bonds; `None` while atoms or bonds
    /// are `removed`. Removed stereo rows are left out of a copy, whose
    /// stereo IDs are dense as at publication.
    pub(super) fn lend(&mut self, removed: &Removals) -> Option<&Topology> {
        if !(removed.atoms.is_empty() && removed.bonds.is_empty()) {
            return None;
        }
        if removed.stereo_elements.is_empty() && removed.stereo_groups.is_empty() {
            let topology = &mut self.topology;
            let (atoms, bonds) = (topology.graph.atom_count(), topology.graph.bond_count());
            if topology.hierarchy.atom_count() != atoms {
                topology.hierarchy = std::sync::Arc::new(Hierarchy::empty(atoms));
            }
            let properties = &topology.properties;
            if properties.atoms().len() != atoms || properties.bonds().len() != bonds {
                topology.properties =
                    std::sync::Arc::new(TopologyProperties::with_rows(atoms, bonds, 0, 0));
            }
            topology.layout = LayoutId::mint();
            topology.components = std::sync::Arc::new(OnceLock::new());
            return Some(topology);
        }
        let (graph, _) = Graph::clone(&self.topology.graph).compact(removed);
        Some(self.without_removed_stereo.insert(Box::new(bare(graph))))
    }
}

/// A copy has a layout of its own.
impl Clone for Working {
    fn clone(&self) -> Self {
        Self {
            topology: Topology {
                graph: self.topology.graph.clone(),
                hierarchy: self.topology.hierarchy.clone(),
                properties: self.topology.properties.clone(),
                layout: LayoutId::mint(),
                components: std::sync::Arc::new(OnceLock::new()),
            },
            without_removed_stereo: None,
        }
    }
}

impl Default for Working {
    fn default() -> Self {
        Self::new(Graph::default())
    }
}

impl Deref for Working {
    type Target = Graph;

    fn deref(&self) -> &Graph {
        &self.topology.graph
    }
}

impl DerefMut for Working {
    fn deref_mut(&mut self) -> &mut Graph {
        std::sync::Arc::make_mut(&mut self.topology.graph)
    }
}

/// Only the graph is the editor's state; the rest is rebuilt on loan.
impl PartialEq for Working {
    fn eq(&self, other: &Self) -> bool {
        self.topology.graph == other.topology.graph
    }
}

impl std::fmt::Debug for Working {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.topology.graph.fmt(formatter)
    }
}
