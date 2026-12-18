//! Charge provenance, and the bridge from `kekule-nagl` charges.
use kekule::charges::{
    ChargeDetail, ChargeError, ChargeModel, ChargeModelName, ChargeOrigin, ChargeSystem,
    ComputedCharges,
};
use kekule::units::Quantity;
use kekule_nagl::{ModelIdentity, NaglCharges, NaglSource};

/// Provenance of one molecule's assigned charges.
///
/// The [`ChargeOrigin`] of every instance in
/// [`crate::ParameterizedTopology::to_partial_charges`] carries its
/// molecule's source as its detail.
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
/// NAGL charges, as an origin's model name; the same name `kekule-nagl`
/// gives its own assignments.
const NAGL: ChargeModelName = ChargeModelName::from_static("openff.nagl");

/// The charges a parameterization already assigned, offered to
/// [`kekule::charges::assign`] for its checks.
#[derive(Debug)]
pub(crate) struct Assigned<'a> {
    pub(crate) charges: &'a Quantity<Vec<f64>>,
    pub(crate) sources: &'a [ChargeSource],
}

impl ChargeModel for Assigned<'_> {
    fn name(&self) -> ChargeModelName {
        // Assignments of one parameterization mix library and NAGL charges;
        // each instance's origin names its own.
        ChargeModelName::from_static("openff.parameterization")
    }

    fn compute(&self, _system: ChargeSystem<'_>) -> Result<ComputedCharges, ChargeError> {
        let origins = self
            .sources
            .iter()
            .map(|source| {
                let model = match source {
                    ChargeSource::Library { .. } => LIBRARY,
                    ChargeSource::Lookup { .. } | ChargeSource::Inference { .. } => NAGL,
                };
                ChargeOrigin::new(model).with_detail(source.clone())
            })
            .collect();
        Ok(ComputedCharges::new(self.charges.clone(), origins))
    }
}
