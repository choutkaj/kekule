//! Superposition of the geometries of a [`StructureSet`] in memory, and RMSD
//! over listed geometries of any [`StructureSetRead`] through one loop.

use crate::diagnostics::{Cancellation, Countable, IndexOutOfRange, TopologyMismatch};
use crate::math::RigidTransform;
use crate::parallel::{Progress, Run};
use crate::structure::{
    visit_geometry, AsStructureView, Geometry, GeometryView, SetRequirement, StructureSet,
    StructureSetRead, StructureView,
};
use crate::topology::{AtomSelection, Topology};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::scope::sealed::{self, Token};
use super::scope::Superpose;
use super::{
    best_kabsch, best_measure, check_fit_count, check_measurement_count, AlignmentError,
    AlignmentOptions, FitAtoms, NormalizedWeights, Pairs, PeriodicPolicy, RigidAlignment,
    Weighting,
};

/// The reference of a collection-wide fit or RMSD.
///
/// Convert from a `usize` item index of the collection itself, or from any
/// borrowed structure view (`&structure`, `&frame_view`, ...) for an independent
/// reference. Pair atoms of an independent topology with an
/// [`super::AtomCorrespondence`].
#[derive(Debug, Clone, Copy)]
#[non_exhaustive]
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
    fit: AlignmentOptions<'a>,
    measurement_weighting: Weighting<'a>,
}

impl<'a> AlignedRmsdOptions<'a> {
    /// Fit weighting and the periodic policy applied to both steps.
    pub const fn fit(&self) -> AlignmentOptions<'a> {
        self.fit
    }

    /// Sets [`Self::fit`].
    #[must_use]
    pub const fn with_fit(mut self, fit: AlignmentOptions<'a>) -> Self {
        self.fit = fit;
        self
    }

    /// Weights of the measured pairs, in pair order.
    pub const fn measurement_weighting(&self) -> Weighting<'a> {
        self.measurement_weighting
    }

    /// Sets [`Self::measurement_weighting`].
    #[must_use]
    pub const fn with_measurement_weighting(
        mut self,
        measurement_weighting: Weighting<'a>,
    ) -> Self {
        self.measurement_weighting = measurement_weighting;
        self
    }
}

/// Complete record of one successful collection superposition.
#[derive(Debug, Clone, PartialEq)]
pub struct SuperpositionReport {
    reference: Option<usize>,
    alignments: Vec<RigidAlignment>,
}

impl SuperpositionReport {
    /// The collection index of the reference, or `None` for an external one.
    pub const fn reference_index(&self) -> Option<usize> {
        self.reference
    }

    /// One applied alignment per item, in collection order.
    pub fn alignments(&self) -> &[RigidAlignment] {
        &self.alignments
    }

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
) -> Result<SuperpositionReport, AlignmentError> {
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
        reference: reference_index,
        alignments,
    })
}

/// What an RMSD measures: direct RMSD over one pairing, the post-fit RMSD
/// of a fit over one pairing, or RMSD over one pairing after a fit over
/// another.
#[derive(Clone, Copy)]
pub(super) enum Measured<'a, 'w> {
    Direct(FitAtoms<'a>, AlignmentOptions<'w>),
    Fitted(FitAtoms<'a>, AlignmentOptions<'w>),
    Aligned(FitAtoms<'a>, FitAtoms<'a>, AlignedRmsdOptions<'w>),
}

/// An RMSD to one reference, validated once and measured for many items.
enum Measurement<'r, 'w> {
    Direct {
        reference: StructureView<'r>,
        sets: Vec<Pairs>,
        weights: NormalizedWeights<'w>,
        policy: PeriodicPolicy,
    },
    Fitted {
        reference: StructureView<'r>,
        sets: Vec<Pairs>,
        weights: NormalizedWeights<'w>,
        policy: PeriodicPolicy,
    },
    Aligned {
        reference: StructureView<'r>,
        fit_sets: Vec<Pairs>,
        fit_weights: NormalizedWeights<'w>,
        measurement_sets: Vec<Pairs>,
        measurement_weights: NormalizedWeights<'w>,
        policy: PeriodicPolicy,
    },
}

impl<'r, 'w> Measurement<'r, 'w> {
    /// Validates the pairing against the first item, or the collection's
    /// topology without items, and the weights.
    fn new(
        topology: &Topology,
        first: Option<StructureView<'_>>,
        reference: StructureView<'r>,
        measured: Measured<'_, 'w>,
    ) -> Result<Self, AlignmentError> {
        match measured {
            Measured::Direct(atoms, options) => {
                let sets = item_pair_sets(topology, first, reference, atoms)?;
                check_measurement_count(atoms.pair_count())?;
                Ok(Self::Direct {
                    reference,
                    sets,
                    weights: NormalizedWeights::new(options.weighting, atoms.pair_count())?,
                    policy: options.periodic_policy,
                })
            }
            Measured::Fitted(atoms, options) => {
                let sets = item_pair_sets(topology, first, reference, atoms)?;
                check_fit_count(atoms.pair_count())?;
                Ok(Self::Fitted {
                    reference,
                    sets,
                    weights: NormalizedWeights::new(options.weighting, atoms.pair_count())?,
                    policy: options.periodic_policy,
                })
            }
            Measured::Aligned(fit, measurement, options) => {
                let fit_sets = item_pair_sets(topology, first, reference, fit)?;
                let measurement_sets = item_pair_sets(topology, first, reference, measurement)?;
                check_fit_count(fit.pair_count())?;
                check_measurement_count(measurement.pair_count())?;
                Ok(Self::Aligned {
                    reference,
                    fit_sets,
                    fit_weights: NormalizedWeights::new(options.fit.weighting, fit.pair_count())?,
                    measurement_sets,
                    measurement_weights: NormalizedWeights::new(
                        options.measurement_weighting,
                        measurement.pair_count(),
                    )?,
                    policy: options.fit.periodic_policy,
                })
            }
        }
    }

    /// The RMSD of `moving` to the reference.
    fn measure(&self, moving: StructureView<'_>) -> Result<f64, AlignmentError> {
        match self {
            Self::Direct {
                reference,
                sets,
                weights,
                policy,
            } => best_measure(moving, *reference, sets, *weights, *policy, None),
            Self::Fitted {
                reference,
                sets,
                weights,
                policy,
            } => Ok(best_kabsch(moving, *reference, sets, *weights, *policy)?
                .rmsd()
                .into_value()),
            // The best fit fixes the transform; the measurement then takes
            // its own best permutation under that transform.
            Self::Aligned {
                reference,
                fit_sets,
                fit_weights,
                measurement_sets,
                measurement_weights,
                policy,
            } => {
                let alignment = best_kabsch(moving, *reference, fit_sets, *fit_weights, *policy)?;
                best_measure(
                    moving,
                    *reference,
                    measurement_sets,
                    *measurement_weights,
                    *policy,
                    Some(alignment.transform()),
                )
            }
        }
    }
}

/// The RMSD of each of `geometries` of `reader` to the reference, each lent
/// or read in turn, polling `run`'s cancellation before starting, while
/// listing the geometries, and before each, and reporting the geometries
/// measured.
pub(super) fn geometry_values(
    reader: &dyn StructureSetRead,
    geometries: impl IntoIterator<Item = usize>,
    reference: AlignmentReference<'_>,
    measured: Measured<'_, '_>,
    run: Run<'_>,
) -> Result<Quantity<Vec<f64>>, AlignmentError> {
    run.check().map_err(AlignmentError::Cancelled)?;
    let read_error = |error| AlignmentError::Read(error);
    let held: Geometry;
    let reference = match reference {
        AlignmentReference::View(view) => view,
        AlignmentReference::Index(index) => {
            let len = reader.len();
            if index >= len {
                return Err(AlignmentError::ReferenceOutOfRange(IndexOutOfRange::new(
                    Countable::Structure,
                    index,
                    len,
                )));
            }
            match reader.peek(index) {
                Some(view) => view.as_structure_view(),
                None => {
                    held = reader.read(index).map_err(read_error)?;
                    GeometryView::new(reader, index, &held)
                        .map_err(read_error)?
                        .as_structure_view()
                }
            }
        }
    };
    let topology = reader.topology();
    // The list is counted for progress; a long or endless one stops when
    // cancelled.
    let cancellation = run.cancellation();
    let geometries = geometries
        .into_iter()
        .enumerate()
        .map(|(step, index)| Cancellation::poll_every(cancellation, step).map(|()| index))
        .collect::<Result<Vec<_>, _>>()
        .map_err(AlignmentError::Cancelled)?;
    if geometries.is_empty() {
        Measurement::new(topology, None, reference, measured)?;
        run.report(Progress::of(0, 0));
        return Ok(Quantity::new(Vec::new(), CANONICAL_LENGTH_UNIT));
    }
    let mut measurement = None;
    let mut values = Vec::with_capacity(geometries.len());
    for (done, &index) in geometries.iter().enumerate() {
        run.report(Progress::of(done, geometries.len()));
        run.check().map_err(AlignmentError::Cancelled)?;
        let value = visit_geometry(reader, index, read_error, |moving| {
            let measurement = match &measurement {
                Some(measurement) => measurement,
                None => measurement.insert(Measurement::new(
                    topology,
                    Some(moving),
                    reference,
                    measured,
                )?),
            };
            measurement
                .measure(moving)
                .map_err(|source| item_error(index, source))
        })?;
        values.push(value);
    }
    run.report(Progress::of(values.len(), values.len()));
    Ok(Quantity::new(values, CANONICAL_LENGTH_UNIT))
}

fn reference_view<'a>(
    items: &[StructureView<'a>],
    reference: AlignmentReference<'a>,
) -> Result<StructureView<'a>, AlignmentError> {
    match reference {
        AlignmentReference::Index(index) => {
            items
                .get(index)
                .copied()
                .ok_or(AlignmentError::ReferenceOutOfRange(IndexOutOfRange::new(
                    Countable::Structure,
                    index,
                    items.len(),
                )))
        }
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
) -> Result<Vec<Pairs>, AlignmentError> {
    match first {
        Some(item) => atoms.pair_sets(item, reference),
        // Without items, validate against the collection topology itself.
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
) -> Result<(), AlignmentError> {
    if !topology.shares_layout(reference.topology()) {
        return Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Reference,
        ));
    }
    if !selection.topology().shares_layout(topology) {
        return Err(AlignmentError::TopologyMismatch(
            TopologyMismatch::Selection,
        ));
    }
    Ok(())
}

fn transforms(report: &SuperpositionReport) -> Vec<RigidTransform> {
    report
        .alignments
        .iter()
        .map(RigidAlignment::transform)
        .collect()
}

fn item_error(index: usize, source: AlignmentError) -> AlignmentError {
    AlignmentError::Item {
        index,
        source: Box::new(source),
    }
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
    ) -> Result<SuperpositionReport, AlignmentError> {
        if !self.is_in_memory() {
            return Err(AlignmentError::Missing(SetRequirement::InMemory));
        }
        let report = {
            let items = self
                .iter()
                .map(|s| s.as_structure_view())
                .collect::<Vec<_>>();
            fit_items(self.topology(), &items, reference, atoms, options)?
        };
        self.transform_geometries(&transforms(&report))
            .map_err(AlignmentError::Transform)?;
        Ok(report)
    }
}
