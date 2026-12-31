//! The names atoms of one residue take, and the free names a writer or
//! placement gives new atoms by the residue's component templates.
use super::Component;
use kekule_core::molecule::Element;
use std::collections::BTreeSet;

/// The uppercase symbol new atoms of `element` are named by.
#[doc(hidden)]
pub fn name_prefix(element: Element) -> String {
    element.symbol().to_ascii_uppercase()
}

/// The number following `prefix` in `name`, compared without case, when the
/// rest of the name is ASCII digits.
#[doc(hidden)]
pub fn numbered(name: &str, prefix: &str) -> Option<u64> {
    let head = name.get(..prefix.len())?;
    let digits = &name[prefix.len()..];
    (head.eq_ignore_ascii_case(prefix)
        && !digits.is_empty()
        && digits.bytes().all(|byte| byte.is_ascii_digit()))
    .then(|| digits.parse().unwrap_or(u64::MAX))
}

/// The names of one residue: those its atoms take, and the component
/// templates by which readers place named atoms.
#[derive(Debug)]
#[doc(hidden)]
pub struct ResidueNames<'c> {
    taken: BTreeSet<String>,
    /// The template of the residue's component, then its protonation
    /// variants.
    templates: Vec<&'c Component>,
}

impl<'c> ResidueNames<'c> {
    /// The names of a residue of the component `templates` define, whose
    /// atoms take `taken`.
    #[doc(hidden)]
    pub fn new(
        templates: Option<(&'c Component, Vec<&'c Component>)>,
        taken: impl IntoIterator<Item = String>,
    ) -> Self {
        Self {
            taken: taken.into_iter().collect(),
            templates: templates
                .map(|(component, variants)| std::iter::once(component).chain(variants).collect())
                .unwrap_or_default(),
        }
    }

    /// A free name for a new atom of `element` bonded to the atom named
    /// `parent`, taken for later calls. A hydrogen takes the first name the
    /// templates bond to `parent`, else a terminal hydrogen's name readers
    /// bond to it. Any other atom takes [`Self::numbered_name`].
    #[doc(hidden)]
    pub fn allocate(&mut self, element: Element, parent: Option<&str>) -> String {
        let name = parent
            .filter(|_| element.atomic_number() == 1)
            .and_then(|parent| self.hydrogen_on(parent))
            .map_or_else(|| self.numbered_name(element), str::to_owned);
        self.taken.insert(name.clone());
        name
    }

    /// Takes `name` for a new atom when no atom takes it and no template
    /// places it, and returns whether it did.
    #[doc(hidden)]
    pub fn claim(&mut self, name: &str) -> bool {
        let free = !self.is_taken(name) && !self.placed(name);
        if free {
            self.taken.insert(name.to_owned());
        }
        free
    }

    /// The element's uppercase symbol and one more than the largest number
    /// following it in a name of the residue, skipping names the templates
    /// place: readers then bond the atom by distance rather than by a name
    /// that means another atom.
    #[doc(hidden)]
    pub fn numbered_name(&self, element: Element) -> String {
        let prefix = name_prefix(element);
        let start = self
            .taken
            .iter()
            .filter_map(|name| numbered(name, &prefix))
            .max()
            .map_or(1, |largest| largest.saturating_add(1));
        (start..)
            .map(|number| format!("{prefix}{number}"))
            .find(|name| !self.is_taken(name) && !self.placed(name))
            .expect("numbers are unbounded")
    }

    /// Whether an atom takes `name`, or another name of the template atom it
    /// names, as `1HB` takes `HB2`: readers match both to one atom.
    fn is_taken(&self, name: &str) -> bool {
        self.taken.contains(name)
            || self.templates.iter().any(|template| {
                template.atom(name).is_some_and(|(index, _)| {
                    self.taken.iter().any(|taken| {
                        template
                            .atom(taken)
                            .is_some_and(|(other, _)| other == index)
                    })
                })
            })
    }

    /// Whether readers place an atom named `name` by the templates: an atom
    /// name or alternate name, or a terminal hydrogen name.
    fn placed(&self, name: &str) -> bool {
        self.templates.iter().any(|template| {
            template.atom(name).is_some()
                || template
                    .linking()
                    .terminal_hydrogens()
                    .iter()
                    .any(|(hydrogen, _)| *hydrogen == name)
        })
    }

    /// The first free hydrogen name that readers place on the atom named
    /// `parent`: one that every template naming it bonds to `parent`, a
    /// hydrogen that leaves when the residue links last, as `HN1` of `NME`,
    /// else a terminal hydrogen's that no template names.
    fn hydrogen_on(&self, parent: &str) -> Option<&'c str> {
        let free = |name: &str| !self.is_taken(name);
        let unnamed = |name: &str| {
            self.templates
                .iter()
                .all(|template| template.atom(name).is_none())
        };
        let named = |leaving: bool| {
            self.templates
                .iter()
                .flat_map(|template| template.atoms())
                .filter(move |atom| atom.element().atomic_number() == 1)
                .filter(move |atom| atom.leaving() == leaving)
                .map(|atom| atom.name())
        };
        let templated = named(false).chain(named(true)).find(|&name| {
            free(name)
                && self.templates.iter().all(|template| {
                    template.atom(name).is_none() || template.bonds_named(name, parent)
                })
        });
        templated.or_else(|| {
            self.templates
                .first()?
                .linking()
                .terminal_hydrogens()
                .iter()
                .find(|(name, anchors)| anchors.contains(&parent) && free(name) && unnamed(name))
                .map(|(name, _)| *name)
        })
    }
}
