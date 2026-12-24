//! Charge provenance, and the bridge from `kekule-nagl` charges.
use kekule::charges::{ChargeDetail, ChargeModelName, ChargeOrigin};
use kekule::units::Quantity;
use kekule_nagl::{ModelIdentity, NaglCharges, NaglOrigin, NaglSource};

/// Provenance of one molecule's assigned charges.
///
/// In [`crate::ParameterizedTopology::to_partial_charges`], an instance with
/// library charges has an origin named `openff.library` with its
/// `ChargeSource` as the detail and no model ID: the rules do not say which
/// force field they belong to. An instance with NAGL charges has the origin
/// that `kekule-nagl` gives: named `openff.nagl`, with the model's ID, and
/// with the equivalent [`NaglOrigin`] (the model and [`NaglSource`]) as the
/// detail.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub enum ChargeSource {
    /// Complete LibraryCharges coverage.
    Library {
        /// The distinct IDs of the LibraryCharge rules that supplied the
        /// charges, sorted; a rule without an `id` contributes an empty string.
        parameter_ids: Vec<String>,
    },
    /// An exact entry of the NAGL model's lookup table, corrected to
    /// conserve the formal charge.
    Lookup {
        /// The InChI string of the selected lookup entry, as stored in the bundle.
        inchi: String,
        /// The model whose lookup table supplied the charges.
        model: ModelIdentity,
    },
    /// Neural inference, corrected to conserve the formal charge.
    Inference {
        /// The model that inferred the charges.
        model: ModelIdentity,
    },
}

impl ChargeDetail for ChargeSource {}

/// Partial charges for one molecule with their provenance.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChargeAssignment {
    pub(crate) charges: Quantity<Vec<f64>>,
    pub(crate) source: ChargeSource,
}

impl From<NaglCharges> for ChargeAssignment {
    fn from(assigned: NaglCharges) -> Self {
        let model = assigned.model().clone();
        let source = match assigned.source() {
            NaglSource::Lookup { inchi } => ChargeSource::Lookup {
                inchi: inchi.clone(),
                model,
            },
            // `NaglSource` is non-exhaustive; every other path is inference.
            _ => ChargeSource::Inference { model },
        };
        Self {
            charges: assigned.charges().clone(),
            source,
        }
    }
}

/// Library charges, as an origin's model name.
const LIBRARY: ChargeModelName = ChargeModelName::from_static("openff.library");

impl ChargeSource {
    /// The origin of charges from this source: `openff.library` with this
    /// source as its detail, or `openff.nagl` with a [`NaglOrigin`] as its
    /// detail, as `kekule-nagl` gives its own assignments.
    pub(crate) fn to_origin(&self) -> ChargeOrigin {
        match self {
            Self::Library { .. } => ChargeOrigin::new(LIBRARY).with_detail(self.clone()),
            Self::Lookup { inchi, model } => {
                let source = NaglSource::Lookup {
                    inchi: inchi.clone(),
                };
                NaglOrigin::new(model.clone(), source).into()
            }
            Self::Inference { model } => {
                NaglOrigin::new(model.clone(), NaglSource::Inference).into()
            }
        }
    }
}
