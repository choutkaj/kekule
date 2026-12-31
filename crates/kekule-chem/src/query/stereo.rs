use super::graph::QueryStereoViolation;
use kekule_core::stereo::{DoubleBondOrientation, TetrahedralOrientation};

use super::graph::{invalid_query_stereo, missing_query_atom, missing_query_bond};
use super::{QueryAtomId, QueryBond, QueryBondId};
use crate::diagnostics::ChemistryError;

/// A correlated configuration predicate over tetrahedral query centers.
/// Members refer to checked local stereo constraints or Boolean carrier frames.
/// Distinct groups are independent; group order has no matching significance.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryStereoGroup {
    /// How the members' configurations are related.
    pub kind: kekule_core::stereo::StereoGroupKind,
    /// The tetrahedral query centers in the group.
    pub members: Vec<QueryAtomId>,
}

/// A stereochemical predicate evaluated under a complete query-to-target mapping.
///
/// These constraints describe local configuration, not CIP labels or enhanced
/// stereo groups. They require a specified target assertion. Target coordinates
/// are not interpreted and stereo is not perceived during matching.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum QueryStereoConstraint {
    /// Ordered explicit query neighbors, followed by any omitted target carriers.
    /// With fewer than three neighbors, either handedness can complete the query;
    /// the constraint still requires specified tetrahedral stereo on the target.
    /// A query atom's hydrogen predicate is independent of these carrier references.
    Tetrahedral {
        /// The query stereocenter.
        center: QueryAtomId,
        /// Every query neighbor of `center`, each once, in the order
        /// `orientation` refers to; at most four.
        carriers: Vec<QueryAtomId>,
        /// The required handedness of `carriers` followed by omitted target
        /// carriers.
        orientation: TetrahedralOrientation,
    },
    /// Configuration of the selected carriers at `bond.a()` and `bond.b()`.
    /// The query must contain the two carrier-to-endpoint edges.
    DoubleBond {
        /// The query double bond.
        bond: QueryBondId,
        /// A query neighbor of `bond.a()` other than `bond.b()`.
        left_carrier: QueryAtomId,
        /// A query neighbor of `bond.b()` other than `bond.a()`.
        right_carrier: QueryAtomId,
        /// The required relation between the two carriers.
        orientation: DoubleBondOrientation,
    },
}

impl QueryStereoConstraint {
    pub(super) fn focus(&self) -> (u8, u32) {
        match self {
            Self::Tetrahedral { center, .. } => (0, center.raw()),
            Self::DoubleBond { bond, .. } => (1, bond.raw()),
        }
    }

    pub(super) fn validate(
        &self,
        atoms: usize,
        bonds: &[QueryBond],
        adjacency: &[Vec<QueryBondId>],
    ) -> Result<(), ChemistryError> {
        let atom = |id: QueryAtomId| {
            if id.index() < atoms {
                Ok(())
            } else {
                Err(missing_query_atom(id))
            }
        };
        let adjacent = |a: QueryAtomId, b: QueryAtomId| {
            adjacency[a.index()]
                .iter()
                .any(|id| bonds[id.index()].other_atom(a) == b)
        };
        match self {
            Self::Tetrahedral {
                center, carriers, ..
            } => {
                atom(*center)?;
                if carriers.len() > 4 || carriers.len() != adjacency[center.index()].len() {
                    return Err(invalid_query_stereo(
                        QueryStereoViolation::IncompleteTetrahedralCarriers,
                    ));
                }
                for (index, carrier) in carriers.iter().enumerate() {
                    atom(*carrier)?;
                    if !adjacent(*center, *carrier) || carriers[..index].contains(carrier) {
                        return Err(invalid_query_stereo(
                            QueryStereoViolation::DuplicateTetrahedralCarrier,
                        ));
                    }
                }
            }
            Self::DoubleBond {
                bond,
                left_carrier,
                right_carrier,
                ..
            } => {
                let bond = bonds
                    .get(bond.index())
                    .ok_or_else(|| missing_query_bond(*bond))?;
                atom(*left_carrier)?;
                atom(*right_carrier)?;
                if [bond.a(), bond.b()].contains(left_carrier)
                    || [bond.a(), bond.b()].contains(right_carrier)
                    || left_carrier == right_carrier
                    || !adjacent(bond.a(), *left_carrier)
                    || !adjacent(bond.b(), *right_carrier)
                {
                    return Err(invalid_query_stereo(
                        QueryStereoViolation::InvalidDoubleBondCarriers,
                    ));
                }
            }
        }
        Ok(())
    }

    pub(super) fn canonicalize(&mut self) {
        if let Self::Tetrahedral {
            carriers,
            orientation,
            ..
        } = self
        {
            let odd = carriers
                .iter()
                .enumerate()
                .map(|(i, atom)| {
                    carriers[i + 1..]
                        .iter()
                        .filter(|other| *other < atom)
                        .count()
                })
                .sum::<usize>()
                % 2
                != 0;
            carriers.sort_unstable();
            if odd {
                *orientation = orientation.inverted();
            }
        }
    }
}
