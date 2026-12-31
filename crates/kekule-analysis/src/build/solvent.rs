mod boxes;
mod neighbors;
mod packing;
pub use boxes::{add_periodic_box, BoxShape, BoxSizing};

use crate::diagnostics::{AnalysisError, AnalysisErrorKind};
use kekule_core::diagnostics::{
    CapacityExceeded, Countable, GeometryError, LengthMismatch, LimitExceeded, Resource,
    TopologyMismatch,
};
use kekule_core::structure::Structure;
use kekule_core::{math::Point3, properties::PropertyKey, topology::Topology, units::Length};
use std::sync::Arc;

/// Monovalent cations supported by the solvent builder.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum PositiveIon {
    /// Li⁺.
    Lithium,
    /// Na⁺, the default.
    #[default]
    Sodium,
    /// K⁺.
    Potassium,
    /// Rb⁺.
    Rubidium,
    /// Cs⁺.
    Cesium,
}
impl PositiveIon {
    pub(crate) fn symbol(self) -> &'static str {
        match self {
            Self::Lithium => "Li",
            Self::Sodium => "Na",
            Self::Potassium => "K",
            Self::Rubidium => "Rb",
            Self::Cesium => "Cs",
        }
    }

    /// The ion's Chemical Component Dictionary identifier, which is also
    /// the name of its one atom.
    pub(crate) fn component(self) -> (&'static str, &'static str) {
        match self {
            Self::Lithium => ("LI", "LI"),
            Self::Sodium => ("NA", "NA"),
            Self::Potassium => ("K", "K"),
            Self::Rubidium => ("RB", "RB"),
            Self::Cesium => ("CS", "CS"),
        }
    }
}
/// Monovalent anions supported by the solvent builder.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum NegativeIon {
    /// F⁻.
    Fluoride,
    /// Cl⁻, the default.
    #[default]
    Chloride,
    /// Br⁻.
    Bromide,
    /// I⁻.
    Iodide,
}
impl NegativeIon {
    pub(crate) fn symbol(self) -> &'static str {
        match self {
            Self::Fluoride => "F",
            Self::Chloride => "Cl",
            Self::Bromide => "Br",
            Self::Iodide => "I",
        }
    }

    /// The ion's Chemical Component Dictionary identifier and the name of
    /// its one atom.
    pub(crate) fn component(self) -> (&'static str, &'static str) {
        match self {
            Self::Fluoride => ("F", "F"),
            Self::Chloride => ("CL", "CL"),
            Self::Bromide => ("BR", "BR"),
            Self::Iodide => ("IOD", "I"),
        }
    }
}

/// Solute exclusion radii, one per atom of one topology layout, in its dense
/// atom order. Zero radii are allowed.
#[derive(Debug, Clone)]
pub struct SoluteRadii {
    topology: Arc<Topology>,
    radii: Vec<f64>,
}
impl SoluteRadii {
    /// Binds one radius per atom in nm, in `topology`'s dense atom order.
    ///
    /// # Errors
    ///
    /// Returns [`AnalysisErrorKind::LengthMismatch`] when the count differs from the
    /// atom count, and [`AnalysisErrorKind::InvalidSoluteRadius`] for a negative or
    /// non-finite radius.
    pub fn new(topology: impl Into<Arc<Topology>>, radii: Vec<f64>) -> Result<Self, AnalysisError> {
        let topology = topology.into();
        if radii.len() != topology.atom_count() {
            return Err(AnalysisError::length_mismatch(LengthMismatch::new(
                Countable::SoluteRadius,
                topology.atom_count(),
                radii.len(),
            )));
        }
        if radii.iter().any(|r| !r.is_finite() || *r < 0.0) {
            return Err(AnalysisError::new(
                AnalysisErrorKind::InvalidSoluteRadius,
                "A solute radius is negative or not finite.",
            ));
        }
        Ok(Self { topology, radii })
    }
}

/// Options for [`solvate`].
///
/// Existing waters and ions stay, and salt is added on top of them. Nothing
/// is protonated or completed; supply [`Self::net_charge`] when formal
/// charges are incomplete. Solute radii default to the elements' reference
/// van der Waals radii, not force-field radii.
#[derive(Debug, Clone)]
pub struct SolventOptions {
    /// Whether counterions are added to cancel the solute charge; default `true`.
    pub neutralize: bool,
    /// Additional salt concentration of monovalent ion pairs, in mol/L;
    /// default 0.
    pub ionic_strength: f64,
    /// The cation used for counterions and salt; default [`PositiveIon::Sodium`].
    pub positive_ion: PositiveIon,
    /// The anion used for counterions and salt; default [`NegativeIon::Chloride`].
    pub negative_ion: NegativeIon,
    /// Seed of the ion-site shuffle; the same inputs and seed reproduce the
    /// placement.
    pub seed: u64,
    /// Minimum periodic distance from an added ion to any other monatomic
    /// ion, added or existing.
    pub ion_separation: Length,
    /// Explicit solute exclusion radii, or `None` to use each element's reference
    /// van der Waals radius.
    pub solute_radii: Option<SoluteRadii>,
    /// The solute charge for ion counting, in elementary charges, or `None`
    /// to sum formal charges. Atom charges are not rewritten.
    pub net_charge: Option<i64>,
    /// Bound on tiled candidate waters examined, before cropping and clash removal.
    pub max_candidates: usize,
}

impl SolventOptions {
    /// The [`Default`] bound of [`Self::max_candidates`].
    pub const DEFAULT_MAX_CANDIDATES: usize = 10_000_000;
}

impl Default for SolventOptions {
    fn default() -> Self {
        Self {
            neutralize: true,
            ionic_strength: 0.0,
            positive_ion: PositiveIon::Sodium,
            negative_ion: NegativeIon::Chloride,
            seed: 0,
            ion_separation: Length::from_nm(0.5),
            solute_radii: None,
            net_charge: None,
            max_candidates: Self::DEFAULT_MAX_CANDIDATES,
        }
    }
}

/// Where the solute charge used for ion counting came from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SoluteChargeBasis {
    /// The sum of the topology's represented formal charges.
    FormalCharges,
    /// [`SolventOptions::net_charge`].
    Override,
}
/// What [`solvate`] added and cleared.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SolventReport {
    /// Number of water molecules added, after ion replacement.
    pub waters_added: usize,
    /// Number of cations added, counterions and salt together.
    pub positive_ions_added: usize,
    /// Number of anions added, counterions and salt together.
    pub negative_ions_added: usize,
    /// Charge used for ion counting, in elementary-charge units.
    pub solute_charge: i64,
    /// Whether [`Self::solute_charge`] was summed or supplied.
    pub charge_basis: SoluteChargeBasis,
    /// The ion-placement seed that was used.
    pub seed: u64,
    /// Topology owner property keys that solvation cleared.
    pub cleared_topology_properties: Vec<PropertyKey>,
    /// Geometry owner property keys that solvation cleared.
    pub cleared_geometry_properties: Vec<PropertyKey>,
}

/// The error of a solvated structure that could not be built, with the edit
/// failure as its source.
fn build_failure(source: impl std::error::Error + Send + Sync + 'static) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::SolvatedStructure,
        "Cannot build the solvated structure.",
    )
    .with_source(source)
}

/// The error of more ions or waters than can be held.
fn capacity(item: Countable) -> AnalysisError {
    AnalysisError::capacity(CapacityExceeded::new(item))
}

/// The error of `requested` ions with only `placed` separated water sites.
fn insufficient_ion_sites(requested: usize, placed: usize) -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::InsufficientIonSites { requested, placed },
        format!(
            "Cannot place {requested} ions: only {placed} water sites satisfy the ion separation."
        ),
    )
}

/// Fills the existing cell, where its origin places it, with TIP3P water and
/// optional monovalent ions.
///
/// Existing positions and the cell stay unchanged; only new waters are
/// replaced by ions. A water's oxygen must lie farther from each solute atom
/// than that atom's radius plus the TIP3P oxygen exclusion radius, and
/// periodic water–water contacts closer than that oxygen radius are removed
/// without changing the bundled water geometry, so cropping at the cell
/// boundary may lower the density.
///
/// Neutralizing counterions are counted first; salt adds
/// `floor((water_sites - counterions) * ionic_strength / 55.4 M + 0.5)`
/// pairs. Ion sites come from a seeded, shuffled greedy search.
///
/// Waters and ions take their Chemical Component Dictionary names, and their
/// (zero) implicit-hydrogen counts are left to valence inference, so the
/// result writes to PDB and mmCIF and reads back as written.
///
/// Existing entities keep their identifiers, order, and annotations. The
/// result has a new topology layout, so old selections and
/// parameterizations do not apply to it; topology and structure owner
/// properties are cleared and listed in the report. Coordinate offsets so
/// large that generated positions cannot hold to 1e-8 nm are rejected.
///
/// # Errors
///
/// The structure is unchanged on error:
/// [`AnalysisErrorKind::MissingCell`] or [`AnalysisErrorKind::NotFullyPeriodic`]
/// for the cell, [`AnalysisErrorKind::InvalidOption`],
/// [`AnalysisErrorKind::InvalidOption`], or
/// [`AnalysisErrorKind::TopologyMismatch`] for the options,
/// [`AnalysisErrorKind::MissingElementRadius`] for a solute element without a
/// reference radius, [`AnalysisErrorKind::NoSolventSpace`] when no water fits,
/// [`AnalysisErrorKind::InsufficientIonSites`] for too few separated sites,
/// and [`AnalysisErrorKind::Limit`] beyond
/// [`SolventOptions::max_candidates`]. The remaining variants report
/// numerical, capacity, or publication failures.
///
/// ```
/// use kekule::{smiles, build::{self, BoxShape, BoxSizing, SolventOptions},
///     structure::{Structure, Positions}, units::Length};
/// let mut structure = Structure::new(smiles::read("[Na+]")?, Positions::zeros(1))?;
/// build::add_periodic_box(&mut structure, &BoxSizing::Padding {
///     padding: Length::from_nm(1.0), shape: BoxShape::Cube,
/// })?;
/// build::solvate_with(
///     &mut structure,
///     &SolventOptions { ionic_strength: 0.15, ..SolventOptions::default() },
/// )?; // The successful report can simply be discarded.
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn solvate(structure: &mut Structure) -> Result<SolventReport, AnalysisError> {
    solvate_with(structure, &Default::default())
}

/// [`solvate()`] under `options`.
///
/// # Errors
///
/// As [`solvate()`].
pub fn solvate_with(
    structure: &mut Structure,
    options: &SolventOptions,
) -> Result<SolventReport, AnalysisError> {
    packing::solvate(structure, options)
}

/// The bounding-box midpoint, as `min / 2 + max / 2` so it cannot overflow.
fn center(points: &[Point3]) -> Result<Point3, GeometryError> {
    let mut low = points[0];
    let mut high = points[0];
    for p in &points[1..] {
        low = Point3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z));
        high = Point3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z));
    }
    let result = Point3::new(
        low.x * 0.5 + high.x * 0.5,
        low.y * 0.5 + high.y * 0.5,
        low.z * 0.5 + high.z * 0.5,
    );
    if !result.is_finite() {
        return Err(GeometryError::cell_numerical_failure());
    }
    Ok(result)
}
