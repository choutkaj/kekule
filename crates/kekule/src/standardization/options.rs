/// One step of [`standardize`](super::standardize).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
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
/// The [`Default`] gives the neutral form of the main component: normalize,
/// reionize, remove salts and solvents, keep the largest fragment, neutralize,
/// then normalize and reionize what neutralizing left.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StandardizationOptions {
    steps: Vec<StandardizationStep>,
    neutralize_all: bool,
    protonation_only: bool,
    prefer_organic: bool,
}

impl Default for StandardizationOptions {
    fn default() -> Self {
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
            neutralize_all: false,
            protonation_only: false,
            prefer_organic: false,
        }
    }
}

impl StandardizationOptions {
    /// The steps, in the order they run.
    pub fn steps(&self) -> &[StandardizationStep] {
        &self.steps
    }

    /// Sets [`Self::steps`]. A step may appear more than once.
    #[must_use]
    pub fn with_steps(mut self, steps: impl IntoIterator<Item = StandardizationStep>) -> Self {
        self.steps = steps.into_iter().collect();
        self
    }

    /// Whether [`StandardizationStep::Neutralize`] removes every charge that
    /// adding or removing hydrogens can remove, even when the total charge
    /// moves away from zero.
    pub const fn neutralize_all(&self) -> bool {
        self.neutralize_all
    }

    /// Sets [`Self::neutralize_all`].
    #[must_use]
    pub const fn with_neutralize_all(mut self, neutralize_all: bool) -> Self {
        self.neutralize_all = neutralize_all;
        self
    }

    /// Whether [`StandardizationStep::Neutralize`] only adds and removes
    /// protons. Without it, a borohydride loses a hydride and a carbocation
    /// that has a hydrogen, such as `C[CH+]C`, gains one. A carbocation
    /// without, such as a triarylmethyl dye, always stays.
    pub const fn protonation_only(&self) -> bool {
        self.protonation_only
    }

    /// Sets [`Self::protonation_only`].
    #[must_use]
    pub const fn with_protonation_only(mut self, protonation_only: bool) -> Self {
        self.protonation_only = protonation_only;
        self
    }

    /// Whether [`StandardizationStep::KeepLargestFragment`] prefers any
    /// component with a carbon atom to one without.
    pub const fn prefer_organic(&self) -> bool {
        self.prefer_organic
    }

    /// Sets [`Self::prefer_organic`].
    #[must_use]
    pub const fn with_prefer_organic(mut self, prefer_organic: bool) -> Self {
        self.prefer_organic = prefer_organic;
        self
    }
}
