/// One step of [`standardize`](super::standardize).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum StandardizationStep {
    /// Writes functional groups one way, by the
    /// [`NormalizationRule`](super::NormalizationRule)s: nitro groups,
    /// sulfoxides and N-oxides charge-separated, sulfones and other
    /// recombinable charges neutral.
    Normalize,
    /// Charges bare alkali, alkaline earth and chlorine atoms, then moves
    /// protons from the strongest acid that holds one to the weakest base
    /// that lacks one, so that the strongest acids are ionized. The total
    /// charge stays, except for what the bare atoms gain and no acid can
    /// balance.
    Reionize,
    /// Removes components on a list of common counterions and solvents, but
    /// never all components.
    RemoveSaltsAndSolvents,
    /// Keeps the component with the most atoms, hydrogens included, then the
    /// greatest atomic weight, then the least canonical SMILES.
    KeepLargestFragment,
    /// Adds and removes hydrogens to remove charges. Negative charges that
    /// balance a positive one without a hydrogen, as in a zwitterion of
    /// quaternary nitrogen, stay unless
    /// [`StandardizationOptions::neutralize_all`] is set.
    Neutralize,
}

named_enum! {
    /// The step's name.
    StandardizationStep, "standardization step", {
        Normalize => "normalize",
        Reionize => "reionize",
        RemoveSaltsAndSolvents => "remove salts and solvents",
        KeepLargestFragment => "keep largest fragment",
        Neutralize => "neutralize",
    }
}

/// The steps of [`standardize`](super::standardize) and how they decide.
///
/// The [`Default`] keeps every component: normalize, then reionize.
/// [`Self::neutral_parent`] gives the steps of
/// [`neutral_parent`](super::neutral_parent).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StandardizationOptions {
    /// The steps, in the order they run. A step may appear more than once.
    pub steps: Vec<StandardizationStep>,
    /// Whether [`StandardizationStep::Neutralize`] removes every charge that
    /// adding or removing hydrogens can remove, even when the total charge
    /// moves away from zero.
    pub neutralize_all: bool,
    /// Whether [`StandardizationStep::Neutralize`] only adds and removes
    /// protons. Without it, a borohydride loses a hydride and a carbocation
    /// that has a hydrogen, such as `C[CH+]C`, gains one. A carbocation
    /// without, such as a triarylmethyl dye, always stays.
    pub protonation_only: bool,
    /// Whether [`StandardizationStep::KeepLargestFragment`] prefers any
    /// component with a carbon atom to one without.
    pub prefer_organic: bool,
}

impl StandardizationOptions {
    /// The options of [`neutral_parent`](super::neutral_parent), for the
    /// neutral form of the main component: normalize, reionize, remove salts
    /// and solvents, keep the largest fragment, neutralize, then normalize
    /// and reionize what neutralizing left.
    pub fn neutral_parent() -> Self {
        use StandardizationStep as Step;
        Self {
            steps: vec![
                Step::Normalize,
                Step::Reionize,
                Step::RemoveSaltsAndSolvents,
                Step::KeepLargestFragment,
                Step::Neutralize,
                Step::Normalize,
                Step::Reionize,
            ],
            ..Self::default()
        }
    }
}

impl Default for StandardizationOptions {
    fn default() -> Self {
        Self {
            steps: vec![
                StandardizationStep::Normalize,
                StandardizationStep::Reionize,
            ],
            neutralize_all: false,
            protonation_only: false,
            prefer_organic: false,
        }
    }
}
