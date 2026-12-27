//! The one RMSD and superposition family: each function takes the scope it
//! measures, so a pair of views, listed geometries of a set and every pair of
//! a set's geometries share one entry point per measure.

use crate::parallel::{Progress, Run};
use crate::structure::{AsStructureView, StructureSetRead, StructureView};
use crate::units::{Quantity, CANONICAL_LENGTH_UNIT};

use super::collection::{geometry_values, Measured};
use super::{
    best_kabsch, best_measure, check_fit_count, check_measurement_count, AlignedRmsdOptions,
    AlignmentError, AlignmentOptions, AlignmentReference, FitAtoms, NormalizedWeights,
};

/// Keeps the scope and target traits closed to this crate.
pub(crate) mod sealed {
    /// Implemented only by this crate's scopes and superposition targets.
    pub trait Sealed {}

    /// Proof that a scope or target method was called through this crate's
    /// free functions.
    #[derive(Debug, Clone, Copy)]
    pub struct Token(pub(crate) ());
}

use sealed::Token;

/// Where an RMSD is measured, and what it gives there.
///
/// - [`Pair`]: one moving view against one reference, one value.
/// - [`Geometries`]: listed geometries of a set against one reference, one
///   value per geometry in list order.
/// - [`AllPairs`](crate::clustering::AllPairs): every unordered pair of
///   listed geometries, a [`DistanceMatrix`](crate::clustering::DistanceMatrix).
///
/// The trait is sealed; use it through [`rmsd`], [`fitted_rmsd`] and
/// [`aligned_rmsd`].
pub trait RmsdScope<'a>: sealed::Sealed {
    /// The RMSD over this scope.
    type Output;
    /// The failure of an RMSD over this scope.
    type Error;

    #[doc(hidden)]
    fn direct(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        token: Token,
    ) -> Result<Self::Output, Self::Error>;

    #[doc(hidden)]
    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        token: Token,
    ) -> Result<Self::Output, Self::Error>;

    #[doc(hidden)]
    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        run: Run<'_>,
        token: Token,
    ) -> Result<Self::Output, Self::Error>;
}

/// One moving view and one reference view, the scope of a single RMSD.
///
/// ```
/// use kekule::alignment::{rmsd, Pair};
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Structure};
/// use kekule::topology::AtomSelection;
/// use kekule::units::{Quantity, ANGSTROM};
///
/// let topology = kekule::smiles::to_topology("CCO")?;
/// let at = |x: f64| -> Result<Structure, Box<dyn std::error::Error>> {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
///     Ok(Structure::new(topology.clone(), Positions::new(Quantity::new(points, ANGSTROM))?)?)
/// };
/// let (moving, reference) = (at(0.3)?, at(0.0)?);
/// let atoms = AtomSelection::all(topology.clone());
/// let value = rmsd(Pair::new(&moving, &reference), &atoms, Default::default())?;
/// assert!((value.value_in(ANGSTROM)? - 0.03_f64.sqrt()).abs() < 1.0e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct Pair<'v> {
    moving: StructureView<'v>,
    reference: StructureView<'v>,
}

impl<'v> Pair<'v> {
    /// Measures `moving` against `reference`: views of one layout paired by a
    /// selection, or of independent topologies paired by a correspondence.
    pub fn new(
        moving: &'v (impl AsStructureView + ?Sized),
        reference: &'v (impl AsStructureView + ?Sized),
    ) -> Self {
        Self {
            moving: moving.as_structure_view(),
            reference: reference.as_structure_view(),
        }
    }
}

impl sealed::Sealed for Pair<'_> {}

impl<'a> RmsdScope<'a> for Pair<'_> {
    type Output = Quantity<f64>;
    type Error = AlignmentError;

    fn direct(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<f64>, AlignmentError> {
        run.check().map_err(AlignmentError::Cancelled)?;
        let sets = atoms.pair_sets(self.moving, self.reference)?;
        let weights = NormalizedWeights::new(options.weighting, atoms.pair_count())?;
        let value = best_measure(
            self.moving,
            self.reference,
            &sets,
            weights,
            options.periodic_policy,
            None,
        )?;
        run.report(Progress::of(1, 1));
        Ok(Quantity::new(value, CANONICAL_LENGTH_UNIT))
    }

    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<f64>, AlignmentError> {
        run.check().map_err(AlignmentError::Cancelled)?;
        let value = super::fit(self.moving, self.reference, atoms, options)?.rmsd();
        run.report(Progress::of(1, 1));
        Ok(value)
    }

    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<f64>, AlignmentError> {
        run.check().map_err(AlignmentError::Cancelled)?;
        let (moving, reference) = (self.moving, self.reference);
        let fit_sets = fit.pair_sets(moving, reference)?;
        let measurement_sets = measurement.pair_sets(moving, reference)?;
        check_fit_count(fit.pair_count())?;
        check_measurement_count(measurement.pair_count())?;
        let fit_weights = NormalizedWeights::new(options.fit().weighting, fit.pair_count())?;
        let measurement_weights =
            NormalizedWeights::new(options.measurement_weighting(), measurement.pair_count())?;
        let policy = options.fit().periodic_policy;
        let alignment = best_kabsch(moving, reference, &fit_sets, fit_weights, policy)?;
        let value = best_measure(
            moving,
            reference,
            &measurement_sets,
            measurement_weights,
            policy,
            Some(alignment.transform()),
        )?;
        run.report(Progress::of(1, 1));
        Ok(Quantity::new(value, CANONICAL_LENGTH_UNIT))
    }
}

/// Listed geometries of a set, each measured against one reference: one
/// value per geometry, in list order.
///
/// `reader` is a [`StructureSet`](crate::structure::StructureSet) or any
/// other [`StructureSetRead`], such as a set read from a file or a
/// [`Processed`](crate::traj::Processed) reader; `reference` is one of its
/// geometry indices or any borrowed view. Every geometry is measured unless
/// [`Self::indices`] lists some. Each geometry is lent when the reader lends
/// it and read otherwise, one at a time, so memory stays that of one
/// geometry; they are measured on the calling thread. The list is read when
/// the RMSD runs, polling a [`Run`]'s cancellation, so a long or endless list
/// stops when cancelled.
///
/// ```
/// use kekule::alignment::{rmsd, Geometries};
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// use kekule::topology::AtomSelection;
/// use kekule::units::{Quantity, NANOMETER};
///
/// let topology = kekule::smiles::to_topology("CCO")?;
/// let mut set = StructureSet::new(topology.clone());
/// for x in [0.0, 0.1, 0.2, 0.3] {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0), Point3::new(0.0, 0.1, 0.0)];
///     set.push(Geometry::new(Positions::new(Quantity::new(points, NANOMETER))?), None)?;
/// }
/// let atoms = AtomSelection::all(topology);
/// let all = rmsd(Geometries::new(&set, 0), &atoms, Default::default())?;
/// let every_other = Geometries::new(&set, 0).indices((0..set.len()).step_by(2));
/// let every_other = rmsd(every_other, &atoms, Default::default())?;
/// assert_eq!(every_other.value(), &[all.value()[0], all.value()[2]]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Geometries<'a> {
    reader: &'a dyn StructureSetRead,
    indices: Option<Box<dyn Iterator<Item = usize> + 'a>>,
    reference: AlignmentReference<'a>,
}

impl<'a> Geometries<'a> {
    /// Every geometry of `reader`, measured against `reference`.
    pub fn new(
        reader: &'a dyn StructureSetRead,
        reference: impl Into<AlignmentReference<'a>>,
    ) -> Self {
        Self {
            reader,
            indices: None,
            reference: reference.into(),
        }
    }

    /// Measures only the geometries `indices` lists, in that order. Ranges
    /// and strides are written as `(start..end).step_by(stride)`.
    #[must_use]
    pub fn indices(mut self, indices: impl IntoIterator<Item = usize> + 'a) -> Self {
        self.indices = Some(Box::new(indices.into_iter()));
        self
    }

    fn measure(
        self,
        measured: Measured<'_, '_>,
        run: Run<'_>,
    ) -> Result<Quantity<Vec<f64>>, AlignmentError> {
        let indices = self
            .indices
            .unwrap_or_else(|| Box::new(0..self.reader.len()));
        geometry_values(self.reader, indices, self.reference, measured, run)
    }
}

impl std::fmt::Debug for Geometries<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Geometries")
            .field("len", &self.reader.len())
            .field("listed", &self.indices.is_some())
            .field("reference", &self.reference)
            .finish()
    }
}

impl sealed::Sealed for Geometries<'_> {}

impl<'a> RmsdScope<'a> for Geometries<'a> {
    type Output = Quantity<Vec<f64>>;
    type Error = AlignmentError;

    fn direct(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<Vec<f64>>, AlignmentError> {
        self.measure(Measured::Direct(atoms, options), run)
    }

    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<Vec<f64>>, AlignmentError> {
        self.measure(Measured::Fitted(atoms, options), run)
    }

    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        run: Run<'_>,
        _: Token,
    ) -> Result<Quantity<Vec<f64>>, AlignmentError> {
        self.measure(Measured::Aligned(fit, measurement, options), run)
    }
}

/// Direct RMSD over paired atoms in `scope`, measured exactly as stored
/// without fitting.
///
/// `options` selects the weights, which follow pair order, and the periodic
/// policy. Values are in [`CANONICAL_LENGTH_UNIT`].
///
/// # Errors
///
/// - [`AlignmentError::TopologyMismatch`] when a selection's views, the
///   selection itself or a correspondence do not share one topology layout.
/// - [`AlignmentError::WeightCountMismatch`],
///   [`AlignmentError::NonFiniteWeight`], or
///   [`AlignmentError::NonPositiveWeight`] for invalid explicit weights.
/// - [`AlignmentError::PeriodicCoordinates`] when a view has a cell under
///   [`PeriodicPolicy::RejectPeriodic`](super::PeriodicPolicy::RejectPeriodic).
/// - [`AlignmentError::EmptySelection`] when there are no pairs.
/// - [`AlignmentError::NumericalFailure`] when a value is not finite.
/// - Over [`Geometries`]: [`AlignmentError::ReferenceOutOfRange`] for a
///   reference index past the last geometry, [`AlignmentError::Read`] when a
///   geometry cannot be read, and [`AlignmentError::Item`] wrapping the
///   failure of the first failing geometry, named by its index.
/// - Over [`AllPairs`](crate::clustering::AllPairs): the
///   [`ClusteringError`](crate::clustering::ClusteringError) equivalents.
pub fn rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: AlignmentOptions<'_>,
) -> Result<S::Output, S::Error> {
    scope.direct(atoms.into(), options, Run::default(), Token(()))
}

/// [`rmsd`] under a [`Run`]. Progress counts the values measured.
///
/// # Errors
///
/// As [`rmsd`], and a cancellation error once `run`'s cancellation is
/// requested.
pub fn rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: AlignmentOptions<'_>,
    run: Run<'_>,
) -> Result<S::Output, S::Error> {
    scope.direct(atoms.into(), options, run, Token(()))
}

/// RMSD in `scope` after fitting each moving view onto its reference over
/// the same paired atoms: the post-fit RMSD of [`fit`](super::fit).
///
/// `options` selects the fit weights, in pair order, and the periodic policy.
/// Values are in [`CANONICAL_LENGTH_UNIT`].
///
/// # Errors
///
/// As [`rmsd`], with the fit errors of [`fit`](super::fit):
/// [`AlignmentError::InsufficientSelectedAtoms`] for fewer than three pairs,
/// [`AlignmentError::DegenerateGeometry`] when the paired coordinates do not
/// span two dimensions, and [`AlignmentError::InvalidRigidTransform`] when a
/// solution is not finite.
pub fn fitted_rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: AlignmentOptions<'_>,
) -> Result<S::Output, S::Error> {
    scope.fitted(atoms.into(), options, Run::default(), Token(()))
}

/// [`fitted_rmsd`] under a [`Run`]. Progress counts the values measured.
///
/// # Errors
///
/// As [`fitted_rmsd`], and a cancellation error once `run`'s cancellation is
/// requested.
pub fn fitted_rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: AlignmentOptions<'_>,
    run: Run<'_>,
) -> Result<S::Output, S::Error> {
    scope.fitted(atoms.into(), options, run, Token(()))
}

/// RMSD in `scope` over `measurement` pairs after fitting each moving view
/// onto its reference over `fit` pairs, without changing anything.
///
/// For example, fit a protein backbone and measure ligand motion, or fit the
/// atoms a scan holds fixed and measure the ones it moves. The best fit fixes
/// the transform; a symmetric measurement then takes its own best
/// permutation under it. `options` holds the fit options, whose periodic
/// policy applies to both steps, and the measurement weights. Values are in
/// [`CANONICAL_LENGTH_UNIT`].
///
/// # Errors
///
/// As [`fitted_rmsd`] for the fit pairs, and as [`rmsd`] for the measurement
/// pairs.
pub fn aligned_rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    fit: impl Into<FitAtoms<'a>>,
    measurement: impl Into<FitAtoms<'a>>,
    options: AlignedRmsdOptions<'_>,
) -> Result<S::Output, S::Error> {
    scope.aligned(
        fit.into(),
        measurement.into(),
        options,
        Run::default(),
        Token(()),
    )
}

/// [`aligned_rmsd`] under a [`Run`]. Progress counts the values measured.
///
/// # Errors
///
/// As [`aligned_rmsd`], and a cancellation error once `run`'s cancellation
/// is requested.
pub fn aligned_rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    fit: impl Into<FitAtoms<'a>>,
    measurement: impl Into<FitAtoms<'a>>,
    options: AlignedRmsdOptions<'_>,
    run: Run<'_>,
) -> Result<S::Output, S::Error> {
    scope.aligned(fit.into(), measurement.into(), options, run, Token(()))
}

/// What [`superpose`] fits and moves in place.
///
/// - [`StructureSet`](crate::structure::StructureSet): every geometry, against
///   a geometry index of the set or any borrowed view; the report holds one
///   alignment per geometry.
/// - [`FrameBuffer`](crate::traj::FrameBuffer): the buffered frame, against a
///   borrowed view; the report is its alignment.
///
/// The trait is sealed.
pub trait Superpose<'a>: sealed::Sealed {
    /// The reference this target is fitted onto.
    type Reference;
    /// What the superposition reports.
    type Report;

    #[doc(hidden)]
    fn superpose(
        &mut self,
        reference: Self::Reference,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        token: Token,
    ) -> Result<Self::Report, AlignmentError>;
}

/// Fits `target` onto `reference` and applies each transform in place.
///
/// `atoms` is an [`AtomSelection`](crate::topology::AtomSelection) or
/// [`SymmetricSelection`](super::SymmetricSelection) of the target's layout,
/// or an [`AtomCorrespondence`](super::AtomCorrespondence) to an independent
/// reference. Positions and cells move; velocities and forces rotate; all
/// other state is kept. The fit is transactional: on failure nothing
/// changes. Coordinates are fitted as stored; no imaging or unwrapping is
/// performed. `options` selects the fit weights, in pair order, and the
/// periodic policy.
///
/// ```
/// use kekule::alignment::{rmsd, superpose, Geometries};
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// use kekule::topology::AtomSelection;
/// use kekule::units::{Quantity, NANOMETER};
///
/// let topology = kekule::smiles::to_topology("CCO")?;
/// let mut set = StructureSet::new(topology.clone());
/// for x in [0.0, 0.5] {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(x + 0.1, 0.0, 0.0), Point3::new(x, 0.1, 0.0)];
///     set.push(Geometry::new(Positions::new(Quantity::new(points, NANOMETER))?), None)?;
/// }
/// let atoms = AtomSelection::all(topology);
/// let report = superpose(&mut set, 0, &atoms, Default::default())?;
/// assert_eq!(report.len(), 2);
/// let after = rmsd(Geometries::new(&set, 0), &atoms, Default::default())?;
/// assert!(after.value()[1] < 1.0e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`fit`](super::fit) for the pairing and weights, wrapped in
/// [`AlignmentError::Item`] with the geometry index for a set;
/// [`AlignmentError::Transform`] when a fitted transform cannot be applied.
/// For a set, [`AlignmentError::ReferenceOutOfRange`] for a reference index
/// beyond it, and [`AlignmentError::Missing`] for a set whose geometries are
/// not in memory.
pub fn superpose<'a, T: Superpose<'a> + ?Sized>(
    target: &mut T,
    reference: impl Into<T::Reference>,
    atoms: impl Into<FitAtoms<'a>>,
    options: AlignmentOptions<'_>,
) -> Result<T::Report, AlignmentError> {
    target.superpose(reference.into(), atoms.into(), options, Token(()))
}
