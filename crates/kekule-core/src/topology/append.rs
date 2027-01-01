//! [`Topology::appended`]: a topology with copies of others added.

use std::sync::Arc;

use crate::diagnostics::EditError;

use super::{EditMap, Topology};

/// One topology to append: `&topology` or `&Arc<Topology>`.
pub trait TopologyPart<'a>: part_sealed::Sealed<'a> {}

impl<'a> TopologyPart<'a> for &'a Topology {}
impl<'a> TopologyPart<'a> for &'a Arc<Topology> {}
impl<'a, 'b: 'a> TopologyPart<'a> for &'a &'b Topology {}

mod part_sealed {
    use super::{Arc, Topology};

    pub trait Sealed<'a> {
        fn topology(self) -> &'a Topology;
    }

    impl<'a> Sealed<'a> for &'a Topology {
        fn topology(self) -> &'a Topology {
            self
        }
    }

    impl<'a> Sealed<'a> for &'a Arc<Topology> {
        fn topology(self) -> &'a Topology {
            self
        }
    }

    impl<'a, 'b: 'a> Sealed<'a> for &'a &'b Topology {
        fn topology(self) -> &'a Topology {
            self
        }
    }
}

/// What [`Topology::appended`] appends: one topology (`&topology`), or a
/// list of them, such as `[&ligand, &water]` or `&topologies`.
pub trait TopologySources<'a>: sources_sealed::Sealed<'a> {}

impl<'a> TopologySources<'a> for &'a Topology {}
impl<'a, I> TopologySources<'a> for I
where
    I: IntoIterator,
    I::Item: TopologyPart<'a>,
{
}

mod sources_sealed {
    use super::{part_sealed, Topology, TopologyPart};

    pub trait Sealed<'a> {
        fn topologies(self) -> Vec<&'a Topology>;
    }

    impl<'a> Sealed<'a> for &'a Topology {
        fn topologies(self) -> Vec<&'a Topology> {
            vec![self]
        }
    }

    impl<'a, I> Sealed<'a> for I
    where
        I: IntoIterator,
        I::Item: TopologyPart<'a>,
    {
        fn topologies(self) -> Vec<&'a Topology> {
            self.into_iter()
                .map(part_sealed::Sealed::topology)
                .collect()
        }
    }
}

impl Topology {
    /// This topology with a copy of each of `sources` appended in order,
    /// and the map from each source's indices to the result's, one map per
    /// source.
    ///
    /// `sources` is one topology (`&ligand`) or a list (`[&ligand, &water]`).
    /// This topology's atoms, bonds, residues, and chains keep their
    /// indices, and each source's follow in its own order, as
    /// [`TopologyEditor::append`](super::TopologyEditor::append) appends
    /// them. The result keeps this topology's owner properties; the
    /// sources' owner properties and every perception are not copied.
    ///
    /// ```
    /// use kekule::topology::AtomIndex;
    ///
    /// let ligand = kekule::smiles::read("CCO")?;
    /// let water = kekule::smiles::read("O")?;
    /// let (complex, maps) = ligand.appended(&water)?;
    /// assert_eq!(complex.atom_count(), 4);
    /// assert_eq!(complex.molecules().count(), 2);
    /// assert_eq!(maps[0].atom(AtomIndex::new(0)), Some(AtomIndex::new(3)));
    ///
    /// let (solvated, maps) = ligand.appended([&water, &water])?;
    /// assert_eq!((solvated.atom_count(), maps.len()), (5, 2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of [`TopologyEditor::append`](super::TopologyEditor::append):
    /// [`EditErrorKind::Capacity`](crate::diagnostics::EditErrorKind::Capacity)
    /// when the result cannot hold the copies, and
    /// [`EditErrorKind::AppendProperty`](crate::diagnostics::EditErrorKind::AppendProperty)
    /// when two parts hold a property column of the same key with different
    /// types.
    pub fn appended<'a>(
        &self,
        sources: impl TopologySources<'a>,
    ) -> Result<(Topology, Vec<EditMap>), EditError> {
        self.appended_all(&sources_sealed::Sealed::topologies(sources))
    }

    /// [`Self::appended`] for a resolved list of sources.
    pub(crate) fn appended_all(
        &self,
        sources: &[&Topology],
    ) -> Result<(Topology, Vec<EditMap>), EditError> {
        let mut editor = self.edit();
        let mut maps = Vec::with_capacity(sources.len());
        for source in sources {
            maps.push(editor.append(source)?);
        }
        let (topology, published) = editor.publish()?;
        // A fresh draft deletes nothing, so publication keeps every draft
        // index.
        debug_assert!(published
            .atoms()
            .iter()
            .enumerate()
            .all(|(slot, atom)| atom.map(|atom| atom.index()) == Some(slot)));
        let maps = maps.iter().map(|map| map.then(&published)).collect();
        Ok((topology, maps))
    }
}
