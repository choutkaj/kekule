//! A grouping of a structure set's geometries into clusters: [`Clustering`].

use crate::diagnostics::{Countable, IndexOutOfRange};
use crate::structure::observation::{check_log_weights, log_sum_exp};

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};

/// An optional cluster per geometry of a structure set, and one
/// representative geometry per cluster.
///
/// It lives beside its set, indexed by geometry. Clusters are numbered from
/// zero, and each contains its representative, so none is empty. The
/// clustering methods of a structure set return one
/// ([`StructureSet::cluster_by_radius`](crate::structure::StructureSet::cluster_by_radius));
/// [`Self::new`] builds one from parts. Clusterings are not persisted.
///
/// A cluster's population, given per-geometry log weights, is the exact sum
/// of its geometries' weights, normalized among the clusters
/// ([`Self::log_populations`]).
///
/// ```
/// use kekule::clustering::Clustering;
///
/// // Geometries 0 and 2 in cluster 0, represented by 2; geometry 1 in none;
/// // geometry 3 alone in cluster 1.
/// let clustering = Clustering::new(vec![Some(0), None, Some(0), Some(1)], vec![2, 3])?;
/// assert_eq!(clustering.members(0).collect::<Vec<_>>(), [0, 2]);
/// assert_eq!(clustering.sizes(), [2, 1]);
///
/// let populations = clustering.log_populations(&[Some(0.0); 4])?;
/// assert!((populations[0].unwrap().exp() - 2.0 / 3.0).abs() < 1e-15);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Clustering {
    cluster_of: Vec<Option<usize>>,
    representatives: Vec<usize>,
}

impl Clustering {
    /// Validates a clustering built elsewhere: `cluster_of[g]` is the
    /// cluster of geometry `g`, if any, and `representatives[c]` is a
    /// geometry of cluster `c`.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::ClusterOutOfRange`] for a geometry in a cluster
    /// without a representative, [`AnalysisErrorKind::IndexOutOfRange`] for a
    /// representative outside the geometries, and
    /// [`AnalysisErrorKind::RepresentativeNotMember`] for a representative of
    /// another cluster or of none.
    pub fn new(
        cluster_of: Vec<Option<usize>>,
        representatives: Vec<usize>,
    ) -> Result<Self, AnalysisError> {
        let clusters = representatives.len();
        for (geometry, cluster) in cluster_of.iter().enumerate() {
            if let Some(cluster) = *cluster {
                if cluster >= clusters {
                    return Err(AnalysisError::new(
                        AnalysisErrorKind::ClusterOutOfRange {
                            geometry,
                            cluster,
                            clusters,
                        },
                        format!(
                            "Geometry {geometry} is in cluster {cluster}, which has no representative."
                        ),
                    ));
                }
            }
        }
        for (cluster, &geometry) in representatives.iter().enumerate() {
            match cluster_of.get(geometry) {
                None => {
                    return Err(AnalysisError::index_out_of_range(IndexOutOfRange::new(
                        Countable::Geometry,
                        geometry,
                        cluster_of.len(),
                    )))
                }
                Some(assigned) if *assigned != Some(cluster) => {
                    return Err(AnalysisError::new(
                        AnalysisErrorKind::RepresentativeNotMember { cluster, geometry },
                        format!(
                            "Geometry {geometry} represents cluster {cluster} but is not in it."
                        ),
                    ))
                }
                Some(_) => {}
            }
        }
        Ok(Self {
            cluster_of,
            representatives,
        })
    }

    /// A clustering whose invariants the caller has established.
    pub(crate) fn from_parts_unchecked(
        cluster_of: Vec<Option<usize>>,
        representatives: Vec<usize>,
    ) -> Self {
        debug_assert!(Self::new(cluster_of.clone(), representatives.clone()).is_ok());
        Self {
            cluster_of,
            representatives,
        }
    }

    /// Number of geometries the clustering covers.
    pub fn len(&self) -> usize {
        self.cluster_of.len()
    }

    /// Whether the clustering covers no geometry.
    pub fn is_empty(&self) -> bool {
        self.cluster_of.is_empty()
    }

    /// Number of clusters.
    pub fn cluster_count(&self) -> usize {
        self.representatives.len()
    }

    /// The cluster of geometry `geometry`, or `None` when it is in none or
    /// lies outside the clustering.
    pub fn cluster_of(&self, geometry: usize) -> Option<usize> {
        self.cluster_of.get(geometry).copied().flatten()
    }

    /// The geometries of cluster `cluster`, by increasing index; none for a
    /// cluster that does not exist.
    pub fn members(&self, cluster: usize) -> impl Iterator<Item = usize> + '_ {
        self.cluster_of
            .iter()
            .enumerate()
            .filter(move |(_, assigned)| **assigned == Some(cluster))
            .map(|(geometry, _)| geometry)
    }

    /// The representative geometry of cluster `cluster`, or `None` when it
    /// does not exist.
    pub fn representative(&self, cluster: usize) -> Option<usize> {
        self.representatives.get(cluster).copied()
    }

    /// The representative geometry of every cluster, in cluster order.
    pub fn representatives(&self) -> &[usize] {
        &self.representatives
    }

    /// Number of geometries of every cluster, in cluster order.
    pub fn sizes(&self) -> Vec<usize> {
        let mut sizes = vec![0; self.cluster_count()];
        for cluster in self.cluster_of.iter().flatten() {
            sizes[*cluster] += 1;
        }
        sizes
    }

    /// The natural logarithm of each cluster's probability among the
    /// clusters, in cluster order, from `log_weights`, one optional
    /// natural-log weight per geometry: the log-sum-exp of its geometries'
    /// log weights, normalized so that the clusters' probabilities sum to
    /// one. Geometries without a log weight, and those in no cluster, are
    /// left out. `None` for a cluster without a weighted geometry.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::Geometry`] when `log_weights` do not fit the
    /// clustering's geometries.
    pub fn log_populations(
        &self,
        log_weights: &[Option<f64>],
    ) -> Result<Vec<Option<f64>>, AnalysisError> {
        check_log_weights(self.len(), log_weights).map_err(AnalysisError::geometry)?;
        let clustered = || {
            self.cluster_of
                .iter()
                .zip(log_weights)
                .filter_map(|(cluster, log_weight)| cluster.zip(*log_weight))
        };
        // Shifting by the largest clustered log weight keeps digits under a
        // large common offset; unclustered geometries do not set the shift.
        let shift = clustered()
            .map(|(_, log_weight)| log_weight)
            .reduce(f64::max)
            .unwrap_or(0.0);
        let mut values = vec![Vec::new(); self.cluster_count()];
        for (cluster, log_weight) in clustered() {
            values[cluster].push(log_weight - shift);
        }
        let sums = values
            .into_iter()
            .map(|values| (!values.is_empty()).then(|| log_sum_exp(values.into_iter())))
            .collect::<Vec<_>>();
        let total = log_sum_exp(sums.iter().flatten().copied());
        Ok(sums
            .into_iter()
            .map(|sum| sum.map(|sum| sum - total))
            .collect())
    }

    /// The geometries of `clusters`, in that order, each cluster's by
    /// increasing index. A cluster listed twice is listed twice.
    ///
    /// # Errors
    ///
    /// [`AnalysisErrorKind::IndexOutOfRange`] for the first cluster that does
    /// not exist.
    pub fn geometries_of(&self, clusters: &[usize]) -> Result<Vec<usize>, AnalysisError> {
        let mut geometries = Vec::new();
        for &cluster in clusters {
            if cluster >= self.cluster_count() {
                return Err(AnalysisError::index_out_of_range(IndexOutOfRange::new(
                    Countable::Cluster,
                    cluster,
                    self.cluster_count(),
                )));
            }
            geometries.extend(self.members(cluster));
        }
        Ok(geometries)
    }
}
