//! RMSD and superposition over a scope: a pair of views, listed geometries
//! of a set, or every pair of a set's geometries.

use crate::diagnostics::AnalysisError;
use kekule_core::structure::{Structure, StructureSet, StructureView};
use kekule_core::units::Length;

use super::collection::{geometry_values, Measured};
use super::{
    best_kabsch, best_measure, check_fit_count, check_measurement_count, AlignedRmsdOptions,
    AlignmentOptions, AlignmentReference, FitAtoms, NormalizedWeights,
};

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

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
/// - `(moving, reference)`: a pair of structures or views, one value. They
///   share one layout, or an [`AtomCorrespondence`](super::AtomCorrespondence)
///   pairs their atoms.
/// - [`Geometries`]: listed geometries of a set against one reference, one
///   `Length` per geometry in list order.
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
        token: Token,
    ) -> Result<Self::Output, Self::Error>;

    #[doc(hidden)]
    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        token: Token,
    ) -> Result<Self::Output, Self::Error>;

    #[doc(hidden)]
    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        token: Token,
    ) -> Result<Self::Output, Self::Error>;
}

/// One moving view and one reference view, the scope of a single RMSD.
#[derive(Debug, Clone, Copy)]
struct Pair<'v> {
    moving: StructureView<'v>,
    reference: StructureView<'v>,
}

/// A pair of structures or views, moving first: `(&moving, &reference)`. They
/// share one layout, or an [`AtomCorrespondence`](super::AtomCorrespondence)
/// pairs their atoms.
macro_rules! pair_scope {
    ($($moving:ty, $reference:ty;)*) => {$(
        impl sealed::Sealed for ($moving, $reference) {}

        impl<'a> RmsdScope<'a> for ($moving, $reference) {
            type Output = Length;
            type Error = AnalysisError;

            fn direct(
                self,
                atoms: FitAtoms<'a>,
                options: AlignmentOptions<'_>,
                _: Token,
            ) -> Result<Length, AnalysisError> {
                Pair::new(self.0, self.1).direct(atoms, options)
            }

            fn fitted(
                self,
                atoms: FitAtoms<'a>,
                options: AlignmentOptions<'_>,
                _: Token,
            ) -> Result<Length, AnalysisError> {
                Ok(super::fit_with(self.0, self.1, atoms, &options)?.rmsd)
            }

            fn aligned(
                self,
                fit: FitAtoms<'a>,
                measurement: FitAtoms<'a>,
                options: AlignedRmsdOptions<'_>,
                _: Token,
            ) -> Result<Length, AnalysisError> {
                Pair::new(self.0, self.1).aligned(fit, measurement, options)
            }
        }
    )*};
}

pair_scope! {
    &Structure, &Structure;
    &Structure, StructureView<'_>;
    StructureView<'_>, &Structure;
    StructureView<'_>, StructureView<'_>;
}

impl<'v> Pair<'v> {
    fn new(moving: impl Into<StructureView<'v>>, reference: impl Into<StructureView<'v>>) -> Self {
        Self {
            moving: moving.into(),
            reference: reference.into(),
        }
    }

    fn direct(
        self,
        atoms: FitAtoms<'_>,
        options: AlignmentOptions<'_>,
    ) -> Result<Length, AnalysisError> {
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
        Ok(Length::from_nm(value))
    }

    fn aligned(
        self,
        fit: FitAtoms<'_>,
        measurement: FitAtoms<'_>,
        options: AlignedRmsdOptions<'_>,
    ) -> Result<Length, AnalysisError> {
        let (moving, reference) = (self.moving, self.reference);
        let fit_sets = fit.pair_sets(moving, reference)?;
        let measurement_sets = measurement.pair_sets(moving, reference)?;
        check_fit_count(fit.pair_count())?;
        check_measurement_count(measurement.pair_count())?;
        let fit_weights = NormalizedWeights::new(options.fit.weighting, fit.pair_count())?;
        let measurement_weights =
            NormalizedWeights::new(options.measurement_weighting, measurement.pair_count())?;
        let policy = options.fit.periodic_policy;
        let alignment = best_kabsch(moving, reference, &fit_sets, fit_weights, policy)?;
        let value = best_measure(
            moving,
            reference,
            &measurement_sets,
            measurement_weights,
            policy,
            Some(alignment.transform),
        )?;
        Ok(Length::from_nm(value))
    }
}

/// Listed geometries of a set, each measured against one reference: one
/// value per geometry, in list order.
///
/// `reference` is one of the set's geometry indices or any borrowed view.
/// Every geometry is measured, on the calling thread, unless
/// [`Self::indices`] lists some. For a trajectory too large for memory, load
/// chunks of an indexed trajectory of the `kekule-traj` crate in
/// turn. The list is read lazily.
///
/// ```
/// use kekule::alignment::{rmsd, Geometries};
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// use kekule::topology::AtomSelection;
///
/// let topology = kekule::smiles::read("CCO")?;
/// let mut set = StructureSet::new(topology.clone());
/// for x in [0.0, 0.1, 0.2, 0.3] {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(0.1, 0.0, 0.0), Point3::new(0.0, 0.1, 0.0)];
///     set.push(Geometry::new(Positions::from_nm(points)?))?;
/// }
/// let atoms = AtomSelection::all(topology);
/// let all = rmsd(Geometries::new(&set, 0), &atoms)?;
/// let every_other = Geometries::new(&set, 0).indices((0..set.len()).step_by(2));
/// let every_other = rmsd(every_other, &atoms)?;
/// assert_eq!(every_other, [all[0], all[2]]);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub struct Geometries<'a> {
    set: &'a StructureSet,
    indices: Option<Box<dyn Iterator<Item = usize> + 'a>>,
    reference: AlignmentReference<'a>,
}

impl<'a> Geometries<'a> {
    /// Every geometry of `set`, measured against `reference`.
    pub fn new(set: &'a StructureSet, reference: impl Into<AlignmentReference<'a>>) -> Self {
        Self {
            set,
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

    fn measure(self, measured: Measured<'_, '_>) -> Result<Vec<Length>, AnalysisError> {
        let indices = self.indices.unwrap_or_else(|| Box::new(0..self.set.len()));
        geometry_values(self.set, indices, self.reference, measured)
    }
}

impl std::fmt::Debug for Geometries<'_> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Geometries")
            .field("len", &self.set.len())
            .field("listed", &self.indices.is_some())
            .field("reference", &self.reference)
            .finish()
    }
}

impl sealed::Sealed for Geometries<'_> {}

impl<'a> RmsdScope<'a> for Geometries<'a> {
    type Output = Vec<Length>;
    type Error = AnalysisError;

    fn direct(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        _: Token,
    ) -> Result<Vec<Length>, AnalysisError> {
        self.measure(Measured::Direct(atoms, options))
    }

    fn fitted(
        self,
        atoms: FitAtoms<'a>,
        options: AlignmentOptions<'_>,
        _: Token,
    ) -> Result<Vec<Length>, AnalysisError> {
        self.measure(Measured::Fitted(atoms, options))
    }

    fn aligned(
        self,
        fit: FitAtoms<'a>,
        measurement: FitAtoms<'a>,
        options: AlignedRmsdOptions<'_>,
        _: Token,
    ) -> Result<Vec<Length>, AnalysisError> {
        self.measure(Measured::Aligned(fit, measurement, options))
    }
}

/// RMSD over paired atoms in `scope`, as stored, without fitting.
///
/// Uses the default options; [`rmsd_with()`] takes others.
///
/// The options select the weights, which follow pair order, and the periodic
/// policy.
///
/// ```
/// use kekule::alignment::rmsd;
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Structure};
/// use kekule::topology::AtomSelection;
///
/// let topology = kekule::smiles::read("CCO")?;
/// let at = |x: f64| -> Result<Structure, Box<dyn std::error::Error>> {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)];
///     Ok(Structure::new(topology.clone(), Positions::from_angstrom(points)?)?)
/// };
/// let (moving, reference) = (at(0.3)?, at(0.0)?);
/// let atoms = AtomSelection::all(topology.clone());
/// let value = rmsd((&moving, &reference), &atoms)?;
/// assert!((value.as_angstrom() - 0.03_f64.sqrt()).abs() < 1.0e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// - [`AnalysisErrorKind::TopologyMismatch`] when a selection's views, the
///   selection itself or a correspondence do not share one topology layout.
/// - [`AnalysisErrorKind::LengthMismatch`],
///   [`AnalysisErrorKind::NonFiniteWeight`], or
///   [`AnalysisErrorKind::NonPositiveWeight`] for invalid explicit weights.
/// - [`AnalysisErrorKind::PeriodicCoordinates`] when a view has a cell under
///   [`PeriodicPolicy::RejectPeriodic`](super::PeriodicPolicy::RejectPeriodic).
/// - [`AnalysisErrorKind::EmptySelection`] when there are no pairs.
/// - [`AnalysisErrorKind::NumericalFailure`] when a value is not finite.
/// - Over [`Geometries`]: [`AnalysisErrorKind::IndexOutOfRange`] for a
///   reference index past the last geometry,
///   [`AnalysisErrorKind::IndexOutOfRange`] for a listed geometry past the
///   last, and [`AnalysisErrorKind::Item`] wrapping the failure of the first
///   failing geometry, named by its index.
/// - Over [`AllPairs`](crate::clustering::AllPairs): the
///   [`AnalysisError`] equivalents.
pub fn rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
) -> Result<S::Output, S::Error> {
    rmsd_with(scope, atoms, &Default::default())
}

/// [`rmsd()`] under `options`.
///
/// # Errors
///
/// As [`rmsd()`].
pub fn rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: &AlignmentOptions<'_>,
) -> Result<S::Output, S::Error> {
    let options = *options;
    scope.direct(atoms.into(), options, Token(()))
}

/// RMSD in `scope` after fitting each moving view onto its reference over
/// the same paired atoms: the post-fit RMSD of [`fit`](super::fit).
///
/// Uses the default options; [`fitted_rmsd_with()`] takes others.
///
/// The options select the fit weights, in pair order, and the periodic policy.
///
/// # Errors
///
/// As [`rmsd`], with the fit errors of [`fit`](super::fit):
/// [`AnalysisErrorKind::InsufficientSelectedAtoms`] for fewer than three pairs,
/// [`AnalysisErrorKind::DegenerateGeometry`] when the paired coordinates do not
/// span two dimensions, and [`AnalysisErrorKind::InvalidRigidTransform`] when a
/// solution is not finite.
pub fn fitted_rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
) -> Result<S::Output, S::Error> {
    fitted_rmsd_with(scope, atoms, &Default::default())
}

/// [`fitted_rmsd()`] under `options`.
///
/// # Errors
///
/// As [`fitted_rmsd()`].
pub fn fitted_rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    atoms: impl Into<FitAtoms<'a>>,
    options: &AlignmentOptions<'_>,
) -> Result<S::Output, S::Error> {
    let options = *options;
    scope.fitted(atoms.into(), options, Token(()))
}

/// RMSD in `scope` over `measurement` pairs after fitting each moving view
/// onto its reference over `fit` pairs, without moving anything.
///
/// Uses the default options; [`aligned_rmsd_with()`] takes others.
///
/// For example, fit a protein backbone and measure ligand motion. The best
/// fit fixes the transform; a symmetric measurement then takes its own best
/// permutation under it. The options hold the fit options, whose periodic
/// policy applies to both steps, and the measurement weights.
///
/// # Errors
///
/// As [`fitted_rmsd`] for the fit pairs, and as [`rmsd`] for the measurement
/// pairs.
pub fn aligned_rmsd<'a, S: RmsdScope<'a>>(
    scope: S,
    fit: impl Into<FitAtoms<'a>>,
    measurement: impl Into<FitAtoms<'a>>,
) -> Result<S::Output, S::Error> {
    aligned_rmsd_with(scope, fit, measurement, &Default::default())
}

/// [`aligned_rmsd()`] under `options`.
///
/// # Errors
///
/// As [`aligned_rmsd()`].
pub fn aligned_rmsd_with<'a, S: RmsdScope<'a>>(
    scope: S,
    fit: impl Into<FitAtoms<'a>>,
    measurement: impl Into<FitAtoms<'a>>,
    options: &AlignedRmsdOptions<'_>,
) -> Result<S::Output, S::Error> {
    let options = *options;
    scope.aligned(fit.into(), measurement.into(), options, Token(()))
}

/// What [`superpose`] fits and moves in place.
///
/// - [`StructureSet`](kekule_core::structure::StructureSet): every geometry, against
///   a geometry index of the set or any borrowed view; the report holds one
///   alignment per geometry.
/// - [`Structure`](kekule_core::structure::Structure): the structure, against a
///   borrowed view; the report is its alignment. A streamed frame is fitted
///   with [`fit`](super::fit) and moved with
///   [`Geometry::apply_rigid_transform`](kekule_core::structure::Geometry::apply_rigid_transform).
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
    ) -> Result<Self::Report, AnalysisError>;
}

/// Fits `target` onto `reference` and applies each transform in place.
///
/// Uses the default options; [`superpose_with()`] takes others.
///
/// `atoms` is an [`AtomSelection`](kekule_core::topology::AtomSelection) or
/// [`SymmetricSelection`](super::SymmetricSelection) of the target's layout,
/// or an [`AtomCorrespondence`](super::AtomCorrespondence) to an independent
/// reference. Positions and cells move; velocities and forces rotate; all
/// other state is kept. On failure nothing changes. Coordinates are fitted
/// as stored, without imaging. The options select the fit weights, in pair
/// order, and the periodic policy.
///
/// ```
/// use kekule::alignment::{rmsd, superpose, Geometries};
/// use kekule::math::Point3;
/// use kekule::structure::{Positions, Geometry, StructureSet};
/// use kekule::topology::AtomSelection;
///
/// let topology = kekule::smiles::read("CCO")?;
/// let mut set = StructureSet::new(topology.clone());
/// for x in [0.0, 0.5] {
///     let points = [Point3::new(x, 0.0, 0.0), Point3::new(x + 0.1, 0.0, 0.0), Point3::new(x, 0.1, 0.0)];
///     set.push(Geometry::new(Positions::from_nm(points)?))?;
/// }
/// let atoms = AtomSelection::all(topology);
/// let report = superpose(&mut set, 0, &atoms)?;
/// assert_eq!(report.len(), 2);
/// let after = rmsd(Geometries::new(&set, 0), &atoms)?;
/// assert!(after[1].as_nm() < 1.0e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`fit`](super::fit) for the pairing and weights, wrapped in
/// [`AnalysisErrorKind::Item`] with the geometry index for a set;
/// [`AnalysisErrorKind::Transform`] when a fitted transform cannot be applied.
/// For a set, [`AnalysisErrorKind::IndexOutOfRange`] for a reference index
/// beyond it.
pub fn superpose<'a, T: Superpose<'a> + ?Sized>(
    target: &mut T,
    reference: impl Into<T::Reference>,
    atoms: impl Into<FitAtoms<'a>>,
) -> Result<T::Report, AnalysisError> {
    superpose_with(target, reference, atoms, &Default::default())
}

/// [`superpose()`] under `options`.
///
/// # Errors
///
/// As [`superpose()`].
pub fn superpose_with<'a, T: Superpose<'a> + ?Sized>(
    target: &mut T,
    reference: impl Into<T::Reference>,
    atoms: impl Into<FitAtoms<'a>>,
    options: &AlignmentOptions<'_>,
) -> Result<T::Report, AnalysisError> {
    let options = *options;
    target.superpose(reference.into(), atoms.into(), options, Token(()))
}
