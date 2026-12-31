//! The templates one reading or writing consults, and which applies.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::{Component, ComponentDictionary, ComponentLibrary, ComponentLinking};
use kekule_core::diagnostics::FormatError;
use kekule_core::molecule::Element;

/// The caller's library, and the templates of its component dictionary that
/// one source names. Loading them first leaves the reading nothing that can
/// fail.
#[derive(Debug, Clone, Default)]
pub(crate) struct LoadedTemplates {
    caller: Option<Arc<ComponentLibrary>>,
    dictionary: ComponentLibrary,
}

impl LoadedTemplates {
    /// Loads the templates `dictionary` has for the components `ids`.
    pub(crate) fn load<'n>(
        caller: Option<&Arc<ComponentLibrary>>,
        dictionary: Option<&Arc<ComponentDictionary>>,
        ids: impl IntoIterator<Item = &'n str>,
    ) -> Result<Self, FormatError> {
        let dictionary = match dictionary {
            Some(dictionary) => dictionary.library(ids.into_iter().collect::<BTreeSet<_>>())?,
            None => ComponentLibrary::new(),
        };
        Ok(Self {
            caller: caller.cloned(),
            dictionary,
        })
    }

    pub(crate) fn sources(&self) -> TemplateSources<'_> {
        TemplateSources {
            caller: self.caller.as_deref(),
            dictionary: Some(&self.dictionary),
        }
    }
}

/// Where readers and writers look up templates, borrowed: the caller's
/// library first, then the bundled one, then the force-field libraries, then
/// the caller's component dictionary. What reads without a dictionary reads
/// the same with one.
#[derive(Debug, Clone, Copy, Default)]
#[doc(hidden)]
pub struct TemplateSources<'c> {
    caller: Option<&'c ComponentLibrary>,
    dictionary: Option<&'c ComponentLibrary>,
}

/// The template a residue is read with, its protonation variants, and the
/// force field that names it, if it is not a dictionary template.
pub(crate) struct ResidueTemplate<'c> {
    pub(crate) component: &'c Component,
    pub(crate) variants: Vec<&'c Component>,
    pub(crate) force_field: Option<&'static str>,
    /// Whether the residue's atoms [fit](Component::fits) the template. A
    /// residue that fits none takes the bonds its records state.
    pub(crate) fits: bool,
}

impl<'c> ResidueTemplate<'c> {
    fn new(library: &'c ComponentLibrary, id: &str) -> Option<Self> {
        Some(Self {
            component: library.get(id)?,
            variants: library.variants(id).collect(),
            force_field: None,
            fits: true,
        })
    }
}

impl<'c> TemplateSources<'c> {
    /// The caller's library alone, without a dictionary.
    #[doc(hidden)]
    pub const fn of_caller(caller: Option<&'c ComponentLibrary>) -> Self {
        Self {
            caller,
            dictionary: None,
        }
    }

    /// The libraries of dictionary templates in the order of their
    /// precedence.
    pub(crate) fn libraries(self) -> impl Iterator<Item = &'c ComponentLibrary> {
        self.caller
            .into_iter()
            .chain([ComponentLibrary::bundled()])
            .chain(self.dictionary)
    }

    /// The template of a component by its name alone, and its protonation
    /// variants.
    #[doc(hidden)]
    pub fn named(self, id: &str) -> Option<(&'c Component, Vec<&'c Component>)> {
        let template = self
            .libraries()
            .find_map(|library| ResidueTemplate::new(library, id))?;
        Some((template.component, template.variants))
    }

    /// The linkage of the component's template, `None` without one.
    pub(crate) fn linking(self, id: &str) -> Option<ComponentLinking> {
        self.libraries()
            .find_map(|library| library.get(id))
            .map(Component::linking)
    }

    /// The template readers apply to a residue named `id` whose atoms, by
    /// name and element, are `atoms`.
    ///
    /// The caller's template of that name applies, whether the atoms fit it
    /// or not. Otherwise the first one the atoms [fit](Component::fits)
    /// applies: the bundled one; the bundled one under CHARMM atom names, as
    /// for isoleucine with `CD` or a C-terminal residue with `OT1` and `OT2`,
    /// with the dictionary's hydrogens and charges; the AMBER and the CHARMM
    /// one of that name; the one of the caller's component dictionary. When
    /// they fit none, the bundled one applies all the same, and a reader
    /// rejects or reports the residue. The component dictionary's never
    /// applies to atoms that do not fit it, nor where `holds` finds that it
    /// cannot take the residue's hydrogens: the dictionary defines names,
    /// such as `LIG`, that programs give molecules of their own. `None` when
    /// no template of that name exists or applies.
    pub(crate) fn for_residue<'a>(
        self,
        id: &str,
        atoms: impl IntoIterator<Item = (&'a str, Element)> + Clone,
        holds: impl FnOnce(&Component) -> bool,
    ) -> Option<ResidueTemplate<'c>> {
        if let Some(template) = self
            .caller
            .and_then(|library| ResidueTemplate::new(library, id))
        {
            let fits = template.component.fits(atoms);
            return Some(ResidueTemplate { fits, ..template });
        }
        let bundled = ComponentLibrary::bundled();
        let force_fields = ComponentLibrary::force_fields()
            .into_iter()
            .map(|(library, name)| (library, Some(name)));
        [(bundled, None)]
            .into_iter()
            .chain(force_fields)
            .find_map(|(library, force_field)| {
                let template = ResidueTemplate::new(library, id)
                    .filter(|template| template.component.fits(atoms.clone()))?;
                Some(ResidueTemplate {
                    force_field,
                    ..template
                })
            })
            .or_else(|| {
                ResidueTemplate::new(self.dictionary?, id).filter(|template| {
                    template.component.fits(atoms.clone()) && holds(template.component)
                })
            })
            .or_else(|| {
                let template = ResidueTemplate::new(bundled, id)?;
                Some(ResidueTemplate {
                    fits: false,
                    ..template
                })
            })
    }

    /// The caller's dictionary's template of a component, for a residue that
    /// [`Self::for_residue`] gives none or this one.
    pub(crate) fn dictionary_template(self, id: &str) -> Option<&'c Component> {
        self.dictionary?.get(id)
    }

    /// The element of the atom named `atom` in the first template of a
    /// residue named `id` that names it, as a reader without element symbols
    /// takes it.
    pub(crate) fn element(self, id: &str, atom: &str) -> Option<Element> {
        self.caller
            .into_iter()
            .chain([ComponentLibrary::bundled()])
            .chain(ComponentLibrary::force_fields().map(|(library, _)| library))
            .chain(self.dictionary)
            .find_map(|library| Some(library.get(id)?.atom(atom)?.1.element()))
    }
}
