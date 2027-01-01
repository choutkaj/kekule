//! Geometries of the same atoms under several topologies.

use std::sync::Arc;

use crate::diagnostics::{Countable, EditError, IndexOutOfRange, LengthMismatch};
use crate::properties::{OwnerProperties, PropertyColumn};
use crate::structure::{Geometry, GeometryMut, StructureView};
use crate::topology::Topology;

use super::StructureSet;

/// Geometries of the same atoms in a stable order, whose bonds may differ: the
/// path of a reaction, or a trajectory of a potential that breaks and forms
/// bonds.
///
/// A set is its topologies, its geometries, the index of the topology each
/// geometry belongs to, and set properties. Every topology has the same
/// elements in the same order, so an
/// [`AtomIndex`](crate::topology::AtomIndex) names one atom across the set;
/// bonds, charges, radicals, stereo, and hierarchy may differ. Structures of
/// different atoms are a `Vec` of [`Structure`](crate::structure::Structure)s.
///
/// The caller provides the topologies and assigns the geometries; the set
/// never detects bonds. It keeps topologies no geometry belongs to, and does
/// not merge equal ones, so topology indices held elsewhere stay valid and
/// values such as perceptions can sit beside [`Self::topologies`].
///
/// Operations on many geometries take a [`StructureSet`], which has one
/// topology. [`Self::unify_topology`] makes one of every geometry, for what
/// reads atoms alone, such as an RMSD; [`Self::filter_topology`] makes one of
/// the geometries of one topology, for what reads bonds. Both share the
/// coordinates with this set.
///
/// ```
/// use kekule::molecule::ImplicitHydrogens;
/// use kekule::structure::{Geometry, MultiTopologySet, Positions};
///
/// let ethane = kekule::smiles::read("CC")?;
///
/// // Deleting a bond gives its atoms hydrogens in its place. Radicals have
/// // none, so state the hydrogens that are left.
/// let mut editor = ethane.edit();
/// let bond = ethane.bond_indices().next().unwrap();
/// editor.remove_bond(bond)?;
/// for carbon in ethane.atom_indices() {
///     let mut carbon = editor.atom_mut(carbon).unwrap();
///     carbon.set_hydrogens(ImplicitHydrogens::Fixed(3));
/// }
/// let (radicals, _) = editor.finish()?;
///
/// let frames = [0.15, 0.25, 0.4].map(|distance| {
///     let mut points = vec![kekule::math::Point3::origin(); 2];
///     points[1].x = distance;
///     Positions::from_nm(points).map(Geometry::new)
/// });
/// let frames = frames.into_iter().collect::<Result<Vec<_>, _>>()?;
/// let set = MultiTopologySet::from_parts([ethane, radicals], frames, [0, 0, 1])?;
///
/// assert_eq!(set.get(0).unwrap().topology().bond_count(), 1);
/// assert_eq!(set.get(2).unwrap().topology().bond_count(), 0);
/// assert_eq!(set.filter_topology(0)?.len(), 2);
/// assert_eq!(set.unify_topology(0)?.len(), 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct MultiTopologySet {
    /// Never empty; each with the elements of the first, in order.
    topologies: Vec<Arc<Topology>>,
    /// Every geometry, and the set properties, on the first topology. All
    /// topologies have its atoms, so its checks hold for each of them.
    geometries: StructureSet,
    /// The topology of each geometry, as an index into `topologies`.
    topology_indices: Vec<usize>,
}

impl MultiTopologySet {
    /// A set of one topology, with index 0, and no geometries.
    pub fn new(topology: impl Into<Arc<Topology>>) -> Self {
        StructureSet::new(topology).into()
    }

    /// Validates and collects the topologies, the geometries, and the index
    /// of the topology each geometry belongs to.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::EmptySource`](crate::diagnostics::EditErrorKind::EmptySource)
    /// without topologies,
    /// [`EditErrorKind::LengthMismatch`](crate::diagnostics::EditErrorKind::LengthMismatch)
    /// unless there is one index per geometry, and the errors of
    /// [`Self::push_topology`] and [`Self::push`].
    pub fn from_parts<T: Into<Arc<Topology>>>(
        topologies: impl IntoIterator<Item = T>,
        geometries: impl IntoIterator<Item = Geometry>,
        topology_indices: impl IntoIterator<Item = usize>,
    ) -> Result<Self, EditError> {
        let mut topologies = topologies.into_iter();
        let mut set = Self::new(topologies.next().ok_or_else(EditError::no_topologies)?);
        for topology in topologies {
            set.push_topology(topology)?;
        }
        let geometries = geometries.into_iter().collect::<Vec<_>>();
        let topology_indices = topology_indices.into_iter().collect::<Vec<_>>();
        if topology_indices.len() != geometries.len() {
            return Err(EditError::length_mismatch(LengthMismatch::new(
                Countable::TopologyIndex,
                geometries.len(),
                topology_indices.len(),
            )));
        }
        for (geometry, topology_index) in geometries.into_iter().zip(topology_indices) {
            set.push(geometry, topology_index)?;
        }
        Ok(set)
    }

    /// Validates and appends one topology and returns its index. Failure
    /// changes nothing.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::AtomMismatch`](crate::diagnostics::EditErrorKind::AtomMismatch)
    /// unless the topology has the elements of the others, in the same order.
    pub fn push_topology(
        &mut self,
        topology: impl Into<Arc<Topology>>,
    ) -> Result<usize, EditError> {
        let topology = topology.into();
        let index = self.topologies.len();
        let first = &self.topologies[0];
        if topology.atom_count() != first.atom_count() {
            return Err(EditError::atom_mismatch(index, None));
        }
        let differing = first
            .atoms()
            .zip(topology.atoms())
            .find(|((_, expected), (_, actual))| expected.element != actual.element);
        if let Some(((atom, _), _)) = differing {
            return Err(EditError::atom_mismatch(index, Some(atom)));
        }
        self.topologies.push(topology);
        Ok(index)
    }

    /// Validates and appends one geometry of the topology with
    /// `topology_index` and returns the geometry's index. Failure changes
    /// nothing.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// for a topology the set does not have, and the errors of
    /// [`StructureSet::push`].
    pub fn push(&mut self, geometry: Geometry, topology_index: usize) -> Result<usize, EditError> {
        self.check_topology_index(topology_index)?;
        let index = self.geometries.push(geometry)?;
        self.topology_indices.push(topology_index);
        Ok(index)
    }

    /// Makes one geometry a geometry of the topology with `topology_index`,
    /// for example after finding its bonds. Returns the index of the topology
    /// it belonged to.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// for a geometry or topology the set does not have.
    pub fn assign_topology(
        &mut self,
        index: usize,
        topology_index: usize,
    ) -> Result<usize, EditError> {
        self.geometries.check_index(index)?;
        self.check_topology_index(topology_index)?;
        Ok(std::mem::replace(
            &mut self.topology_indices[index],
            topology_index,
        ))
    }

    /// The topologies, by topology index. There is always at least one.
    pub fn topologies(&self) -> &[Arc<Topology>] {
        &self.topologies
    }

    /// The index of the topology one geometry belongs to, or `None` past the
    /// last geometry.
    pub fn topology_index(&self, index: usize) -> Option<usize> {
        self.topology_indices.get(index).copied()
    }

    /// The index of the topology each geometry belongs to, in set order.
    pub fn topology_indices(&self) -> &[usize] {
        &self.topology_indices
    }

    /// Set-level annotations.
    pub fn properties(&self) -> &OwnerProperties {
        self.geometries.properties()
    }

    /// Mutable set-level annotations. Geometry properties are edited through
    /// [`Self::get_mut`].
    pub fn properties_mut(&mut self) -> &mut OwnerProperties {
        self.geometries.properties_mut()
    }

    /// Number of geometries.
    pub fn len(&self) -> usize {
        self.geometries.len()
    }

    /// Whether the set has no geometries.
    pub fn is_empty(&self) -> bool {
        self.geometries.is_empty()
    }

    /// The geometries in set order.
    pub fn geometries(&self) -> &[Geometry] {
        self.geometries.geometries()
    }

    /// One geometry by stable index, viewed with the topology it belongs to,
    /// or `None` past the last.
    pub fn get(&self, index: usize) -> Option<StructureView<'_>> {
        let topology = &self.topologies[self.topology_index(index)?];
        let geometry = &self.geometries()[index];
        Some(StructureView::from_matching(topology, geometry))
    }

    /// A dimension-preserving editor for one geometry, or `None` past the
    /// last; see [`StructureSet::get_mut`].
    pub fn get_mut(&mut self, index: usize) -> Option<GeometryMut<'_>> {
        self.geometries.get_mut(index)
    }

    /// The geometries in set order, each viewed with the topology it belongs
    /// to.
    pub fn iter(&self) -> MultiTopologyIter<'_> {
        MultiTopologyIter {
            topologies: &self.topologies,
            members: self.geometries().iter().zip(&self.topology_indices),
        }
    }

    /// The own property under `key` of every geometry, as one column with a
    /// cell per geometry; see [`StructureSet::column`].
    pub fn column(&self, key: &str) -> Option<PropertyColumn> {
        self.geometries.column(key)
    }

    /// Validates and replaces one geometry, returning the previous one. The
    /// new one belongs to the same topology. Failure changes nothing.
    ///
    /// # Errors
    ///
    /// As [`StructureSet::replace`].
    pub fn replace(&mut self, index: usize, geometry: Geometry) -> Result<Geometry, EditError> {
        self.geometries.replace(index, geometry)
    }

    /// Removes and returns one geometry, shifting later geometries down. The
    /// topologies are kept.
    ///
    /// # Errors
    ///
    /// As [`StructureSet::remove`].
    pub fn remove(&mut self, index: usize) -> Result<Geometry, EditError> {
        let removed = self.geometries.remove(index)?;
        self.topology_indices.remove(index);
        Ok(removed)
    }

    /// Copies geometries in the requested order, sharing each geometry's
    /// state; see [`StructureSet::select`]. Every topology is kept, so
    /// topology indices do not change.
    ///
    /// # Errors
    ///
    /// As [`StructureSet::select`].
    pub fn select(&self, indices: impl IntoIterator<Item = usize>) -> Result<Self, EditError> {
        let indices = indices.into_iter().collect::<Vec<_>>();
        let geometries = self.geometries.select(indices.iter().copied())?;
        Ok(Self {
            topologies: self.topologies.clone(),
            geometries,
            topology_indices: indices
                .into_iter()
                .map(|index| self.topology_indices[index])
                .collect(),
        })
    }

    /// The geometries that belong to the topology with `topology_index`, in
    /// set order, as a set of that topology. It has no geometries when none
    /// belongs to it. Coordinates are shared and set properties kept.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// for a topology the set does not have.
    pub fn filter_topology(&self, topology_index: usize) -> Result<StructureSet, EditError> {
        self.check_topology_index(topology_index)?;
        let members =
            (0..self.len()).filter(|&index| self.topology_indices[index] == topology_index);
        let mut set = self.geometries.select(members)?;
        set.topology = Arc::clone(&self.topologies[topology_index]);
        Ok(set)
    }

    /// Every geometry, in set order, as a set of the topology with
    /// `topology_index`, whichever topology it belongs to. Coordinates are
    /// shared and set properties kept.
    ///
    /// The result states the bonds of that topology for every geometry. Use
    /// it for what reads atoms alone, such as an RMSD.
    ///
    /// # Errors
    ///
    /// [`EditErrorKind::IndexOutOfRange`](crate::diagnostics::EditErrorKind::IndexOutOfRange)
    /// for a topology the set does not have.
    pub fn unify_topology(&self, topology_index: usize) -> Result<StructureSet, EditError> {
        self.check_topology_index(topology_index)?;
        let mut set = self.geometries.clone();
        set.topology = Arc::clone(&self.topologies[topology_index]);
        Ok(set)
    }

    fn check_topology_index(&self, topology_index: usize) -> Result<(), EditError> {
        if topology_index >= self.topologies.len() {
            return Err(EditError::index_out_of_range(IndexOutOfRange::new(
                Countable::Topology,
                topology_index,
                self.topologies.len(),
            )));
        }
        Ok(())
    }
}

/// The set's topology gets index 0, and every geometry belongs to it.
impl From<StructureSet> for MultiTopologySet {
    fn from(set: StructureSet) -> Self {
        Self {
            topologies: vec![set.shared_topology()],
            topology_indices: vec![0; set.len()],
            geometries: set,
        }
    }
}

/// Iterator over the geometries of a [`MultiTopologySet`], in set order, each
/// viewed with the topology it belongs to.
#[derive(Debug, Clone)]
pub struct MultiTopologyIter<'a> {
    topologies: &'a [Arc<Topology>],
    members: std::iter::Zip<std::slice::Iter<'a, Geometry>, std::slice::Iter<'a, usize>>,
}

impl<'a> Iterator for MultiTopologyIter<'a> {
    type Item = StructureView<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        let topologies = self.topologies;
        self.members.next().map(|(geometry, &topology_index)| {
            StructureView::from_matching(&topologies[topology_index], geometry)
        })
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.members.size_hint()
    }
}

impl ExactSizeIterator for MultiTopologyIter<'_> {}

impl<'a> IntoIterator for &'a MultiTopologySet {
    type Item = StructureView<'a>;
    type IntoIter = MultiTopologyIter<'a>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
