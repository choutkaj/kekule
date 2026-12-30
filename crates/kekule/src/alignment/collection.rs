//! Superposition of the geometries of a [`StructureSet`], and RMSD over
//! listed geometries of a set through one loop.

use crate::diagnostics::{
    AnalysisError, AnalysisErrorKind, Cancellation, Countable, IndexOutOfRange, TopologyMismatch,
};
use crate::math::RigidTransform;
use crate::parallel::{Progress, Run};
use crate::structure::{AsStructureView, Structure, StructureSet, StructureView};
use crate::topology::{AtomSelection, Topology};

use super::scope::sealed::{self, Token};
use super::scope::Superpose;
use super::{
    alignment_cancelled, best_kabsch, best_measure, check_fit_count, check_measurement_count,
    AlignmentOptions, Coordinates, FitAtoms, NormalizedWeights, Pairs, PeriodicPolicy,
    RigidAlignment, Weighting,
};

/// The reference of a collection-wide fit or RMSD.
///
/// Converts from a `usize` index into the collection, or from any borrowed
/// structure view for an independent reference, whose atoms an
/// [`super::AtomCorrespondence`] pairs when its topology differs.
#[derive(Debug, Clone, Copy)]
pub enum AlignmentReference<'a> {
    /// An item of the collection being measured.
    Index(usize),
    /// An external view.
    View(StructureView<'a>),
}

impl From<usize> for AlignmentReference<'_> {
    fn from(index: usize) -> Self {
        Self::Index(index)
    }
}

impl<'a, T: AsStructureView + ?Sized> From<&'a T> for AlignmentReference<'a> {
    fn from(view: &'a T) -> Self {
        Self::View(view.as_structure_view())
    }
}

/// Options for fitting on one set of pairs and measuring another.
#[derive(Debug, Clone, Copy, Default)]
pub struct AlignedRmsdOptions<'a> {
    /// Fit weighting and the periodic policy applied to both steps.
    pub fit: AlignmentOptions<'a>,
    /// Weights of the measured pairs, in pair order.
    pub measurement_weighting: Weighting<'a>,
}

/// The alignments a collection superposition applied.
#[derive(Debug, Clone, PartialEq)]
pub struct SuperpositionReport {
    /// The collection index of the reference, or `None` for an external one.
    pub reference_index: Option<usize>,
    /// One applied alignment per item, in collection order.
    pub alignments: Vec<RigidAlignment>,
}

impl SuperpositionReport {
    /// The alignment applied to item `index`, or `None` when `index` is out of
    /// range.
    pub fn alignment(&self, index: usize) -> Option<&RigidAlignment> {
        self.alignments.get(index)
    }

    /// Number of aligned items.
    pub fn len(&self) -> usize {
        self.alignments.len()
    }

    /// Whether the collection had no items.
    pub fn is_empty(&self) -> bool {
        self.alignments.is_empty()
    }
}

/// Fits every item onto the reference without changing anything.
///
/// `items` are the borrowed views of one collection over `topology`, in
/// collection order. The caller applies the returned alignments.
fn fit_items<'a>(
    topology: &Topology,
    items: &[StructureView<'a>],
    reference: AlignmentReference<'a>,
    atoms: FitAtoms<'a>,
    options: AlignmentOptions<'_>,
) -> Result<SuperpositionReport, AnalysisError> {
    let reference_index = match reference {
        AlignmentReference::Index(index) => Some(index),
        AlignmentReference::View(_) => None,
    };
    let reference = reference_view(items, reference)?;
    let sets = item_pair_sets(topology, items.first().copied(), reference, atoms)?;
    check_fit_count(atoms.pair_count())?;
    let weights = NormalizedWeights::new(options.weighting, atoms.pair_count())?;
    let alignments = items
        .iter()
        .enumerate()
        .map(|(index, item)| {
            best_kabsch(*item, reference, &sets, weights, options.periodic_policy)
                .map_err(|source| item_error(index, source))
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(SuperpositionReport {
        reference_index,
        alignments,
    })
}

/// What an RMSD measures: direct RMSD over one pairing, the post-fit RMSD
/// of a fit over one pairing, or RMSD over one pairing after a fit over
/// another.
#[derive(Clone, Copy)]
pub(crate) enum Measured<'a, 'w> {
    Direct(FitAtoms<'a>, AlignmentOptions<'w>),
    Fitted(FitAtoms<'a>, AlignmentOptions<'w>),
    Aligned(FitAtoms<'a>, FitAtoms<'a>, AlignedRmsdOptions<'w>),
}

impl<'a, 'w> Measured<'a, 'w> {
    /// The pairings [`Self::kernel`] takes pair sets for, in order: the one
    /// pairing, or the fit's and then the measurement's.
    pub(crate) fn pairings(self) -> Vec<FitAtoms<'a>> {
        match self {
            Self::Direct(atoms, _) | Self::Fitted(atoms, _) => vec![atoms],
            Self::Aligned(fit, measurement, _) => vec![fit, measurement],
        }
    }

    /// Checks the pair counts and weights and takes `sets`, one per pairing
    /// of [`Self::pairings`] in its order.
    pub(crate) fn kernel<S>(
        self,
        sets: impl IntoIterator<Item = S>,
    ) -> Result<Kernel<'w, S>, AnalysisError> {
        let mut sets = sets.into_iter();
        let mut next = || sets.next().expect("a set of pairs per pairing");
        Ok(match self {
            Self::Direct(atoms, options) => {
                let sets = next();
                check_measurement_count(atoms.pair_count())?;
                Kernel {
                    kind: KernelKind::Direct {
                        sets,
                        weights: NormalizedWeights::new(options.weighting, atoms.pair_count())?,
                    },
                    policy: options.periodic_policy,
                }
            }
            Self::Fitted(atoms, options) => {
                let sets = next();
                check_fit_count(atoms.pair_count())?;
                Kernel {
                    kind: KernelKind::Fitted {
                        sets,
                        weights: NormalizedWeights::new(options.weighting, atoms.pair_count())?,
                    },
                    policy: options.periodic_policy,
                }
            }
            Self::Aligned(fit, measurement, options) => {
                let (fit_sets, measurement_sets) = (next(), next());
                check_fit_count(fit.pair_count())?;
                check_measurement_count(measurement.pair_count())?;
                Kernel {
                    kind: KernelKind::Aligned {
                        fit_sets,
                        fit_weights: NormalizedWeights::new(
                            options.fit.weighting,
                            fit.pair_count(),
                        )?,
                        measurement_sets,
                        measurement_weights: NormalizedWeights::new(
                            options.measurement_weighting,
                            measurement.pair_count(),
                        )?,
                    },
                    policy: options.fit.periodic_policy,
                }
            }
        })
    }
}

/// A [`Measured`] RMSD with its pair sets and weights checked, measured for
/// many pairs of coordinates.
pub(crate) struct Kernel<'w, S> {
    kind: KernelKind<'w, S>,
    policy: PeriodicPolicy,
}

enum KernelKind<'w, S> {
    Direct {
        sets: S,
        weights: NormalizedWeights<'w>,
    },
    Fitted {
        sets: S,
        weights: NormalizedWeights<'w>,
    },
    Aligned {
        fit_sets: S,
        fit_weights: NormalizedWeights<'w>,
        measurement_sets: S,
        measurement_weights: NormalizedWeights<'w>,
    },
}

impl<S: AsRef<[Pairs]>> Kernel<'_, S> {
    /// The RMSD of `moving` to `reference`.
    pub(crate) fn measure<'m, 'r>(
        &self,
        moving: impl Into<Coordinates<'m>>,
        reference: impl Into<Coordinates<'r>>,
    ) -> Result<f64, AnalysisError> {
        let (moving, reference) = (moving.into(), reference.into());
        match &self.kind {
            KernelKind::Direct { sets, weights } => best_measure(
                moving,
                reference,
                sets.as_ref(),
                *weights,
                self.policy,
                None,
            ),
            KernelKind::Fitted { sets, weights } => {
                Ok(
                    best_kabsch(moving, reference, sets.as_ref(), *weights, self.policy)?
                        .rmsd
                        .as_nm(),
                )
            }
            // The best fit fixes the transform; the measurement then takes
            // its own best permutation under that transform.
            KernelKind::Aligned {
                fit_sets,
                fit_weights,
                measurement_sets,
                measurement_weights,
            } => {
                let fit = best_kabsch(
                    moving,
                    reference,
                    fit_sets.as_ref(),
                    *fit_weights,
                    self.policy,
                )?;
                best_measure(
                    moving,
                    reference,
                    measurement_sets.as_ref(),
                    *measurement_weights,
                    self.policy,
                    Some(fit.transform),
                )
            }
        }
    }
}

/// An RMSD to one reference, validated once and measured for many items.
struct Measurement<'r, 'w> {
    reference: StructureView<'r>,
    kernel: Kernel<'w, Vec<Pairs>>,
}

impl<'r, 'w> Measurement<'r, 'w> {
    /// Validates the pairing against the first item, or the collection's
    /// topology without items, and the weights.
    fn new(
        topology: &Topology,
        first: Option<StructureView<'_>>,
        reference: StructureView<'r>,
        measured: Measured<'_, 'w>,
    ) -> Result<Self, AnalysisError> {
        let sets = measured
            .pairings()
            .into_iter()
            .map(|atoms| item_pair_sets(topology, first, reference, atoms))
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            reference,
            kernel: measured.kernel(sets)?,
        })
    }

    /// The RMSD of `moving` to the reference.
    fn measure(&self, moving: StructureView<'_>) -> Result<f64, AnalysisError> {
        self.kernel.measure(moving, self.reference)
    }
}

/// The RMSD of each of `geometries` of `set` to the reference, polling
/// `run`'s cancellation before starting, while listing the geometries, and
/// before each, and reporting the geometries measured.
pub(super) fn geometry_values(
    set: &StructureSet,
    geometries: impl IntoIterator<Item = usize>,
    reference: AlignmentReference<'_>,
    measured: Measured<'_, '_>,
    run: Run<'_>,
) -> Result<Vec<f64>, AnalysisError> {
    run.check().map_err(alignment_cancelled)?;
    let out_of_range = |index| IndexOutOfRange::new(Countable::Structure, index, set.len());
    let reference = match reference {
        AlignmentReference::View(view) => view,
        AlignmentReference::Index(index) => set
            .get(index)
            .ok_or_else(|| AnalysisError::index_out_of_range(out_of_range(index)))?,
    };
    let topology = set.topology();
    // Collected to count progress; polling lets an endless list be cancelled.
    let cancellation = run.cancellation();
    let geometries = geometries
        .into_iter()
        .enumerate()
        .map(|(step, index)| Cancellation::poll_every(cancellation, step).map(|()| index))
        .collect::<Result<Vec<_>, _>>()
        .map_err(alignment_cancelled)?;
    if geometries.is_empty() {
        Measurement::new(topology, None, reference, measured)?;
        run.report(Progress::of(0, 0));
        return Ok(Vec::new());
    }
    let mut measurement = None;
    let mut values = Vec::with_capacity(geometries.len());
    for (done, &index) in geometries.iter().enumerate() {
        run.report(Progress::of(done, geometries.len()));
        run.check().map_err(alignment_cancelled)?;
        let moving = set
            .get(index)
            .ok_or_else(|| AnalysisError::index_out_of_range(out_of_range(index)))?;
        let measurement = match &measurement {
            Some(measurement) => measurement,
            None => measurement.insert(Measurement::new(
                topology,
                Some(moving),
                reference,
                measured,
            )?),
        };
        let value = measurement
            .measure(moving)
            .map_err(|source| item_error(index, source))?;
        values.push(value);
    }
    run.report(Progress::of(values.len(), values.len()));
    Ok(values)
}

fn reference_view<'a>(
    items: &[StructureView<'a>],
    reference: AlignmentReference<'a>,
) -> Result<StructureView<'a>, AnalysisError> {
    match reference {
        AlignmentReference::Index(index) => items.get(index).copied().ok_or_else(|| {
            AnalysisError::index_out_of_range(IndexOutOfRange::new(
                Countable::Structure,
                index,
                items.len(),
            ))
        }),
        AlignmentReference::View(view) => Ok(view),
    }
}

/// Validates the pairing once against the first item, or without items
/// against the collection topology.
fn item_pair_sets(
    topology: &Topology,
    first: Option<StructureView<'_>>,
    reference: StructureView<'_>,
    atoms: FitAtoms<'_>,
) -> Result<Vec<Pairs>, AnalysisError> {
    match first {
        Some(item) => atoms.pair_sets(item, reference),
        None => match atoms {
            FitAtoms::Selection(selection) => {
                check_empty_selection(topology, selection, reference)?;
                Ok(vec![selection
                    .indices()
                    .iter()
                    .map(|index| (*index, *index))
                    .collect()])
            }
            FitAtoms::Correspondence(correspondence) => {
                correspondence.ensure_compatible(topology, reference.topology())?;
                Ok(vec![correspondence.index_pairs().to_vec()])
            }
            FitAtoms::Symmetric(symmetric) => {
                check_empty_selection(topology, symmetric.selection(), reference)?;
                Ok(symmetric.pair_sets())
            }
        },
    }
}

fn check_empty_selection(
    topology: &Topology,
    selection: &AtomSelection,
    reference: StructureView<'_>,
) -> Result<(), AnalysisError> {
    if !topology.shares_layout(reference.topology()) {
        return Err(AnalysisError::topology_mismatch(
            TopologyMismatch::Reference,
        ));
    }
    if !selection.topology().shares_layout(topology) {
        return Err(AnalysisError::topology_mismatch(
            TopologyMismatch::Selection,
        ));
    }
    Ok(())
}

fn transforms(report: &SuperpositionReport) -> Vec<RigidTransform> {
    report
        .alignments
        .iter()
        .map(|alignment| alignment.transform)
        .collect()
}

/// The error of collection item `index`, which failed with `source`.
pub(crate) fn item_error(index: usize, source: AnalysisError) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::Item { index },
        format!("Cannot align structure {index}."),
    )
    .with_source(source)
}

/// The error of a fitted transform that cannot be applied.
fn transform_error(source: impl std::error::Error + Send + Sync + 'static) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::Transform,
        "Cannot apply the fitted transform.",
    )
    .with_source(source)
}

impl sealed::Sealed for StructureSet {}

impl<'a> Superpose<'a> for StructureSet {
    type Reference = AlignmentReference<'a>;
    type Report = SuperpositionReport;

    fn superpose(
        &mut self,
        reference: AlignmentReference<'a>,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        _: Token,
    ) -> Result<SuperpositionReport, AnalysisError> {
        let report = {
            let items = self.iter().collect::<Vec<_>>();
            fit_items(self.topology(), &items, reference, atoms, options)?
        };
        self.transform_geometries(&transforms(&report))
            .map_err(transform_error)?;
        Ok(report)
    }
}

impl sealed::Sealed for Structure {}

/// A structure moves onto a borrowed view: its positions, cell, velocities
/// and forces transform together, and it changes only when the whole
/// transformed geometry is valid.
impl<'a> Superpose<'a> for Structure {
    type Reference = StructureView<'a>;
    type Report = RigidAlignment;

    fn superpose(
        &mut self,
        reference: StructureView<'a>,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        _: Token,
    ) -> Result<RigidAlignment, AnalysisError> {
        let alignment = super::fit(self.as_structure_view(), reference, atoms, options)?;
        self.geometry_mut()
            .apply_rigid_transform(&alignment.transform)
            .map_err(transform_error)?;
        Ok(alignment)
    }
}
