//! Chemical component templates in the model of the wwPDB Chemical Component
//! Dictionary (CCD): residue and ligand definitions keyed by component
//! identifier, with named atoms, elements, formal charges, and bonds.
//!
//! Structural formats name each residue's component but rarely carry its bonds.
//! Templates are the interpretation context that supplies them.

mod bundled;
mod ccd;
mod charges;
mod codes;
mod force_field;
mod interpret;

pub(crate) use ccd::parent_ids;
pub use charges::{DictionaryAtomCharge, DictionaryCharges};
pub(crate) use codes::dictionary_code;
pub use interpret::{
    ComponentCoordinatePreference, ComponentInterpretIssue, ComponentInterpretOptions,
    ComponentInterpretation, ComponentInterpretationReport,
};

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use crate::diagnostics::{DiagnosticKind, Format, FormatError, SourceLocation};
use crate::math::Point3;
use crate::molecule::Element;
use crate::stereo::StereoDescriptor;
use crate::units::{Quantity, ANGSTROM};

use super::MmcifDocument;

/// Polymer linkage a component takes part in, from its dictionary type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ComponentLinking {
    /// Peptide-linking residues and termini (`L-PEPTIDE LINKING`, ...).
    Peptide,
    /// DNA and RNA linking residues and termini.
    Nucleotide,
    /// Saccharides.
    Saccharide,
    /// Non-polymer and other components.
    None,
}

impl ComponentLinking {
    pub(crate) fn from_type(kind: &str) -> Self {
        let kind = kind.to_ascii_uppercase();
        if kind.contains("PEPTIDE")
            && (kind.contains("LINKING") || kind.contains("TERMINUS"))
            && !kind.contains("PEPTIDE-LIKE")
        {
            Self::Peptide
        } else if kind.contains("DNA") || kind.contains("RNA") {
            Self::Nucleotide
        } else if kind.contains("SACCHARIDE") {
            Self::Saccharide
        } else {
            Self::None
        }
    }

    /// The hydrogen names readers bond to a terminal atom by convention,
    /// each with the names of that atom: `H1` to `H3` of an N terminus on
    /// `N`, and the hydrogens of nucleotide 5' and 3' ends. Templates name
    /// other terminal hydrogens themselves.
    pub(crate) const fn terminal_hydrogens(
        self,
    ) -> &'static [(&'static str, &'static [&'static str])] {
        const N: &[&str] = &["N"];
        const O5: &[&str] = &["O5'", "O5*"];
        const O3: &[&str] = &["O3'", "O3*"];
        match self {
            Self::Peptide => &[
                ("H1", N),
                ("H2", N),
                ("H3", N),
                ("HT1", N),
                ("HT2", N),
                ("HT3", N),
                ("HN1", N),
                ("HN2", N),
                ("HN3", N),
            ],
            Self::Nucleotide => &[
                ("HO5'", O5),
                ("HO5*", O5),
                ("H5T", O5),
                ("HO3*", O3),
                ("H3T", O3),
            ],
            Self::Saccharide | Self::None => &[],
        }
    }
}

/// The coordinate sets of a dictionary entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ComponentCoordinates {
    /// Idealized coordinates computed for the component
    /// (`pdbx_model_Cartn_*_ideal`).
    Ideal,
    /// Coordinates of the component in one experimental structure
    /// (`model_Cartn_*`), the entry that
    /// [`Component::model_coordinates_source`] names.
    Model,
}

impl ComponentCoordinates {
    const fn index(self) -> usize {
        match self {
            Self::Ideal => 0,
            Self::Model => 1,
        }
    }
}

/// One named atom of a component.
///
/// Atoms compare their positions bit for bit.
#[derive(Debug, Clone)]
pub struct ComponentAtom {
    pub(crate) name: String,
    pub(crate) alternate_name: Option<String>,
    pub(crate) element: Element,
    pub(crate) isotope: Option<u16>,
    pub(crate) formal_charge: Option<i8>,
    pub(crate) aromatic: bool,
    pub(crate) leaving: bool,
    pub(crate) stereo: Option<StereoDescriptor>,
    /// Positions in angstroms, indexed by [`ComponentCoordinates::index`].
    pub(crate) positions: [Option<Point3>; 2],
}

impl PartialEq for ComponentAtom {
    fn eq(&self, other: &Self) -> bool {
        let bits = |atom: &Self| {
            atom.positions
                .map(|point| point.map(|point| [point.x, point.y, point.z].map(f64::to_bits)))
        };
        self.name == other.name
            && self.alternate_name == other.alternate_name
            && self.element == other.element
            && self.isotope == other.isotope
            && self.formal_charge == other.formal_charge
            && self.aromatic == other.aromatic
            && self.leaving == other.leaving
            && self.stereo == other.stereo
            && bits(self) == bits(other)
    }
}

impl Eq for ComponentAtom {}

impl ComponentAtom {
    /// The atom name (`_chem_comp_atom.atom_id`), such as `CA`.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// An older name for the same atom, such as `1HB` for `HB2`.
    pub fn alternate_name(&self) -> Option<&str> {
        self.alternate_name.as_deref()
    }

    /// The element of the atom's type symbol.
    pub const fn element(&self) -> Element {
        self.element
    }

    /// Mass number of an isotope-specific element symbol, such as `D`.
    pub const fn isotope(&self) -> Option<u16> {
        self.isotope
    }

    /// The template formal charge, or `None` where the dictionary states it as
    /// unknown.
    pub const fn formal_charge(&self) -> Option<i8> {
        self.formal_charge
    }

    /// Whether the dictionary flags the atom as aromatic.
    pub const fn aromatic(&self) -> bool {
        self.aromatic
    }

    /// Whether the atom leaves when the component forms a polymer or other
    /// covalent link, such as the carboxyl `OXT` of an amino acid.
    pub const fn leaving(&self) -> bool {
        self.leaving
    }

    /// The configuration the dictionary states for the atom
    /// (`pdbx_stereo_config`): [`R`](StereoDescriptor::R) or
    /// [`S`](StereoDescriptor::S), or `None` when it states none.
    pub const fn stereo(&self) -> Option<StereoDescriptor> {
        self.stereo
    }

    /// The atom's position in one coordinate set, or `None` when the
    /// dictionary gives none or flags the set as missing.
    pub fn position(&self, coordinates: ComponentCoordinates) -> Option<Quantity<Point3>> {
        self.positions[coordinates.index()].map(|point| Quantity::new(point, ANGSTROM))
    }

    fn is_named(&self, name: &str) -> bool {
        self.name == name || self.alternate_name.as_deref() == Some(name)
    }
}

/// Bond order as the dictionary states it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum ComponentBondOrder {
    /// `SING`, the default when the order is not stated.
    Single,
    /// `DOUB`.
    Double,
    /// `TRIP`.
    Triple,
    /// `QUAD`.
    Quadruple,
    /// `AROM`.
    Aromatic,
    /// `DELO`: a delocalized bond.
    Delocalized,
    /// `PI`: a pi bond.
    Pi,
    /// `POLY`: a polymeric link.
    Polymeric,
}

/// One bond between two atoms of a component.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ComponentBond {
    pub(crate) atoms: [usize; 2],
    pub(crate) order: ComponentBondOrder,
    pub(crate) aromatic: bool,
    pub(crate) metal_coordination: bool,
    pub(crate) stereo: Option<StereoDescriptor>,
}

impl ComponentBond {
    /// Endpoints as indices into [`Component::atoms`].
    pub const fn atoms(&self) -> [usize; 2] {
        self.atoms
    }

    /// The stated bond order (`_chem_comp_bond.value_order`).
    pub const fn order(&self) -> ComponentBondOrder {
        self.order
    }

    /// Whether the dictionary flags the bond as aromatic.
    pub const fn aromatic(&self) -> bool {
        self.aromatic
    }

    /// Whether the dictionary flags the bond as metal coordination. Such a
    /// bond does not count toward the valence of its ligand atom.
    pub const fn metal_coordination(&self) -> bool {
        self.metal_coordination
    }

    /// The configuration the dictionary states for the double bond
    /// (`pdbx_stereo_config`): [`E`](StereoDescriptor::E) or
    /// [`Z`](StereoDescriptor::Z), or `None` when it states none.
    pub const fn stereo(&self) -> Option<StereoDescriptor> {
        self.stereo
    }
}

/// One component template: a dictionary entry, or a protonation variant
/// derived from one.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub(crate) id: String,
    pub(crate) name: String,
    pub(crate) kind: String,
    pub(crate) variant: Option<String>,
    pub(crate) one_letter_code: Option<String>,
    pub(crate) parents: Vec<String>,
    pub(crate) force_field: Option<String>,
    pub(crate) model_coordinates_source: Option<String>,
    pub(crate) atoms: Vec<ComponentAtom>,
    pub(crate) bonds: Vec<ComponentBond>,
}

impl Component {
    /// The component identifier, such as `ALA` or `HEM`.
    pub fn id(&self) -> &str {
        &self.id
    }

    /// The full component name (`_chem_comp.name`), such as `ALANINE`; empty
    /// when not stated.
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The dictionary type, such as `L-PEPTIDE LINKING` or `NON-POLYMER`.
    pub fn kind(&self) -> &str {
        &self.kind
    }

    /// The one-letter code the dictionary states (`_chem_comp.one_letter_code`),
    /// such as `A` for alanine or `T` for phosphothreonine; `None` when it
    /// states none. A few components that stand for several monomers, such as
    /// fluorescent-protein chromophores, have several letters.
    pub fn one_letter_code(&self) -> Option<&str> {
        self.one_letter_code.as_deref()
    }

    /// The identifiers of the standard components a modified one derives
    /// from (`_chem_comp.mon_nstd_parent_comp_id`), such as `THR` for
    /// phosphothreonine; empty for a standard component.
    pub fn parent_ids(&self) -> &[String] {
        &self.parents
    }

    /// The force field whose residue this template is, such as `AMBER`;
    /// `None` for a dictionary template. A force-field residue name states
    /// its protonation.
    pub fn force_field(&self) -> Option<&str> {
        self.force_field.as_deref()
    }

    /// The polymer linkage implied by [`Self::kind`].
    pub fn linking(&self) -> ComponentLinking {
        ComponentLinking::from_type(&self.kind)
    }

    /// The name of a protonation variant, such as `NE2-protonated` for a
    /// histidine tautomer; `None` for a dictionary entry.
    pub fn variant(&self) -> Option<&str> {
        self.variant.as_deref()
    }

    /// Atoms in dictionary order; [`ComponentBond::atoms`] indexes them.
    pub fn atoms(&self) -> &[ComponentAtom] {
        &self.atoms
    }

    /// Bonds in dictionary order.
    pub fn bonds(&self) -> &[ComponentBond] {
        &self.bonds
    }

    /// The code of the experimental entry the model coordinates come from
    /// (`_chem_comp.pdbx_model_coordinates_db_code`), such as `3IA3`;
    /// `None` when not stated.
    pub fn model_coordinates_source(&self) -> Option<&str> {
        self.model_coordinates_source.as_deref()
    }

    /// Whether every atom has a position in `coordinates`.
    pub fn has_coordinates(&self, coordinates: ComponentCoordinates) -> bool {
        !self.atoms.is_empty()
            && self
                .atoms
                .iter()
                .all(|atom| atom.positions[coordinates.index()].is_some())
    }

    /// Builds the component as a structure at the coordinates `options`
    /// chooses; see [`ComponentInterpretation`].
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`InvalidValue`](DiagnosticKind::InvalidValue) when an atom lacks a
    /// position in the chosen coordinates, and
    /// [`Chemistry`](DiagnosticKind::Chemistry) when the atoms and bonds do
    /// not form a valid molecule, as when aromatic bonds do not localize.
    pub fn interpret(
        &self,
        options: ComponentInterpretOptions,
    ) -> Result<ComponentInterpretation, FormatError> {
        interpret::interpret_component(self, options)
    }

    /// Whether `atoms`, by name and element, are distinct atoms of the
    /// component, except for hydrogens it does not name, such as the `H1`
    /// and `H3` of an N-terminal residue. Readers bond those to the nearest
    /// heavy atom.
    pub(crate) fn fits<'a>(&self, atoms: impl IntoIterator<Item = (&'a str, Element)>) -> bool {
        let mut matched = BTreeSet::new();
        atoms
            .into_iter()
            .all(|(name, element)| match self.atom(name) {
                Some((index, atom)) => atom.element() == element && matched.insert(index),
                None => element.atomic_number() == 1,
            })
    }

    /// Whether a bond joins the atoms named `left` and `right`.
    pub(crate) fn bonds_named(&self, left: &str, right: &str) -> bool {
        let (Some((left, _)), Some((right, _))) = (self.atom(left), self.atom(right)) else {
            return false;
        };
        self.bonds.iter().any(|bond| {
            let [a, b] = bond.atoms();
            (a, b) == (left, right) || (a, b) == (right, left)
        })
    }

    /// Finds an atom by its name or alternate name.
    pub fn atom(&self, name: &str) -> Option<(usize, &ComponentAtom)> {
        self.atoms
            .iter()
            .enumerate()
            .find(|(_, atom)| atom.name == name)
            .or_else(|| {
                self.atoms
                    .iter()
                    .enumerate()
                    .find(|(_, atom)| atom.is_named(name))
            })
    }

    /// Reads one dictionary entry from a CIF data block, such as the one of a
    /// downloaded `<ID>.cif`.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`Syntax`](DiagnosticKind::Syntax) when the block has no
    /// `_chem_comp_atom` category or a row lacks a required field,
    /// [`InvalidValue`](DiagnosticKind::InvalidValue) for an unknown element,
    /// charge, bond order, or stereo configuration, or a coordinate that is
    /// not a number or lacks the others of its position,
    /// [`InvalidReference`](DiagnosticKind::InvalidReference)
    /// for a bond naming an unknown atom, and
    /// [`Inconsistent`](DiagnosticKind::Inconsistent) for duplicate atoms or
    /// bonds, self bonds, or rows of another component.
    pub fn from_mmcif_block(block: &super::MmcifBlock) -> Result<Self, FormatError> {
        ccd::component_from_block(block)
    }
}

/// A failure to read a component definition from a chemical component
/// dictionary block, or to add one to a library.
pub(super) fn component_error(
    kind: DiagnosticKind,
    location: Option<SourceLocation>,
    message: impl Into<String>,
) -> FormatError {
    FormatError::interpret(Format::Mmcif, kind, message).with_location(location)
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct ComponentEntry {
    component: Arc<Component>,
    variants: Vec<Arc<Component>>,
}

/// Component templates keyed by identifier, with any protonation variants.
///
/// Libraries are cheap to clone; components are shared.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ComponentLibrary {
    entries: BTreeMap<String, ComponentEntry>,
}

/// A template a reader applies by default (see
/// [`ComponentLibrary::default_template`]), with the library that holds its
/// protonation variants.
#[derive(Clone, Copy)]
pub(crate) struct DefaultTemplate {
    pub(crate) library: &'static ComponentLibrary,
    pub(crate) component: &'static Component,
    /// The force field whose names the template has, when they are not the
    /// dictionary's.
    pub(crate) force_field: Option<&'static str>,
    /// Whether the residue's atoms fit the template. A residue that fits
    /// none takes the bonds its connection records state.
    pub(crate) fits: bool,
}

impl ComponentLibrary {
    /// An empty library.
    pub fn new() -> Self {
        Self::default()
    }

    /// The templates Kekule bundles: standard amino acids and nucleotides,
    /// water, common ions, cofactors, and crystallization additives, taken
    /// unmodified from the Chemical Component Dictionary, plus protonation
    /// variants derived from them: the neutral histidine tautomers
    /// `NE2-protonated` and `ND1-protonated` of `HIS`, and the acids
    /// protonated on their other oxygen, `OD1-protonated` of `ASP` and
    /// `OE1-protonated` of `GLU`.
    pub fn bundled() -> &'static Self {
        static BUNDLED: OnceLock<ComponentLibrary> = OnceLock::new();
        BUNDLED.get_or_init(bundled::library)
    }

    /// Templates for AMBER residue names, for structures AMBER tools write.
    /// Supply it as interpretation context through
    /// [`ConnectivityOptions::components`](crate::macromolecular::ConnectivityOptions::components);
    /// names it does not define fall back to the bundled templates.
    ///
    /// Each template derives from a bundled entry as the ff14SB, OL15, and OL3
    /// libraries define the residue. Protonation states have names of their
    /// own: `HID`, `HIE`, and `HIP` are the ND1-protonated, NE2-protonated,
    /// and doubly protonated histidines; `ASP` and `GLU` are anions, `ASH` and
    /// `GLH` the acids; `LYN` is neutral lysine; `CYX` a disulfide cysteine
    /// and `CYM` a thiolate. N- and C-terminal residues such as `NALA` and
    /// `CALA` are ammonium and carboxylate ions. `ACE` is the acetyl cap,
    /// `WAT` water, `Na+`, `K+`, and `Cl-` the ions of older libraries, and
    /// `DA5`, `DA3`, `DAN`, `A5`, and the like terminal and free nucleotides.
    /// The N-methyl and amide caps `NME` and `NHE` have only single bonds,
    /// which distance inference finds.
    ///
    /// Readers apply a template of this library by default to a residue
    /// whose name the caller's templates do not define and whose atoms fit
    /// no bundled template of that name, under dictionary or CHARMM atom
    /// names, when its atoms fit the template (see
    /// [`ConnectivityOptions`](crate::macromolecular::ConnectivityOptions)).
    /// Supplying the library as context also applies the names that collide
    /// with dictionary identifiers, such as `ASP` and `GLU`.
    pub fn amber() -> Self {
        force_field::amber()
    }

    /// Templates for CHARMM residue names, for structures CHARMM, NAMD, and
    /// CHARMM-GUI write; see [`Self::amber`] for their use.
    ///
    /// Each template derives from a bundled entry as CHARMM36 defines the
    /// residue, with CHARMM atom names: `HN` for the amide hydrogen, methylene
    /// hydrogens numbered from 1, `CD` for isoleucine's `CD1`, and the
    /// terminal oxygens `OT1` and `OT2`. `HSD`, `HSE`, and `HSP` are the
    /// ND1-protonated, NE2-protonated, and doubly protonated histidines; `ASP`
    /// and `GLU` are anions, `ASPP` and `GLUP` the acids; `LSN` is neutral
    /// lysine and `CYM` a thiolate. `TIP3` is water, and `SOD`, `POT`, `CAL`,
    /// `CLA`, `ZN2`, and `CD2` ions. Terminal hydrogens `HT1`-`HT3` name
    /// different atoms in different terminal patches, so no template names
    /// them: readers bond them to a nearby `N` by name, else by distance.
    /// Atoms that capping patches add to a terminal residue, such as `CAY` or
    /// `NT`, have no template and fail interpretation; supply templates for
    /// them. Nucleic acids keep dictionary names.
    ///
    /// Readers apply its templates by default as they do [`Self::amber`]'s,
    /// after AMBER's. A dictionary residue under CHARMM atom names, such as
    /// a C-terminal isoleucine with `CD`, `OT1`, and `OT2`, reads without
    /// this library as context, with the dictionary's hydrogens and charges.
    /// Supplying the library as context applies its own templates to the
    /// names that collide with dictionary identifiers: CHARMM `ASP` is an
    /// anion, and `CLA` is chloride, the dictionary's chlorophyll a.
    pub fn charmm() -> Self {
        force_field::charmm()
    }

    /// The template a reader applies to a residue named `id` whose atoms, by
    /// name and element, are `atoms`, when the caller's library does not
    /// define `id`. The bundled template applies when the atoms
    /// [fit](Component::fits) it. A dictionary residue under CHARMM atom
    /// names, such as isoleucine with `CD` or a C-terminal residue with `OT1`
    /// and `OT2`, takes the bundled template under those names, with its
    /// hydrogens and charges. Other residues take the AMBER template of that
    /// name, else the CHARMM one, the first that fits. Otherwise the bundled template applies although the atoms do
    /// not fit it, and a reader rejects or reports the residue. `None` when
    /// no template of that name exists or fits.
    pub(crate) fn default_template<'a>(
        id: &str,
        atoms: impl IntoIterator<Item = (&'a str, Element)> + Clone,
    ) -> Option<DefaultTemplate> {
        let fitting = |library: &'static ComponentLibrary, force_field| {
            let component = library.get(id)?;
            component.fits(atoms.clone()).then_some(DefaultTemplate {
                library,
                component,
                force_field,
                fits: true,
            })
        };
        let bundled = Self::bundled();
        let [dictionary, amber, charmm] = Self::force_fields();
        fitting(bundled, None)
            .or_else(|| fitting(dictionary.0, Some(dictionary.1)))
            .or_else(|| fitting(amber.0, Some(amber.1)))
            .or_else(|| fitting(charmm.0, Some(charmm.1)))
            .or_else(|| {
                Some(DefaultTemplate {
                    library: bundled,
                    component: bundled.get(id)?,
                    force_field: None,
                    fits: false,
                })
            })
    }

    /// The force-field libraries in the order readers consult them after the
    /// bundled one: the dictionary under CHARMM names, AMBER, and CHARMM.
    fn force_fields() -> [(&'static Self, &'static str); 3] {
        static AMBER: OnceLock<ComponentLibrary> = OnceLock::new();
        static CHARMM: OnceLock<ComponentLibrary> = OnceLock::new();
        static CHARMM_DICTIONARY: OnceLock<ComponentLibrary> = OnceLock::new();
        [
            (
                CHARMM_DICTIONARY.get_or_init(force_field::charmm_dictionary),
                "CHARMM",
            ),
            (AMBER.get_or_init(force_field::amber), "AMBER"),
            (CHARMM.get_or_init(force_field::charmm), "CHARMM"),
        ]
    }

    /// The element of the atom named `atom` in the first template of a
    /// residue named `id` that names it: the caller's library, the bundled
    /// one, then the force-field ones, as a reader without element symbols
    /// takes it.
    pub(crate) fn template_element(caller: Option<&Self>, id: &str, atom: &str) -> Option<Element> {
        caller
            .into_iter()
            .chain([Self::bundled()])
            .chain(Self::force_fields().map(|(library, _)| library))
            .find_map(|library| Some(library.get(id)?.atom(atom)?.1.element()))
    }

    /// Reads every data block that defines component atoms, such as a CCD
    /// entry file or the complete `components.cif`. A later block replaces an
    /// earlier one of the same identifier.
    ///
    /// # Errors
    ///
    /// The first error of [`Component::from_mmcif_block`] for any such block.
    pub fn from_mmcif(document: &MmcifDocument) -> Result<Self, FormatError> {
        let mut library = Self::new();
        for block in document.blocks() {
            if block.has_category("_chem_comp_atom") {
                library.insert(Component::from_mmcif_block(block)?);
            }
        }
        Ok(library)
    }

    /// Adds or replaces a component. Replacing one discards its variants,
    /// which were derived from the previous definition.
    pub fn insert(&mut self, component: Component) -> Option<Arc<Component>> {
        let id = component.id.to_ascii_uppercase();
        self.entries
            .insert(
                id,
                ComponentEntry {
                    component: Arc::new(component),
                    variants: Vec::new(),
                },
            )
            .map(|entry| entry.component)
    }

    /// Adds a protonation variant of a component already in the library. The
    /// variant must name the component and have a variant name; it replaces
    /// an earlier variant of the same name.
    ///
    /// # Errors
    ///
    /// An interpretation [`FormatError`] of kind
    /// [`InvalidValue`](DiagnosticKind::InvalidValue) when the variant has no
    /// [`Component::variant`] name, or
    /// [`InvalidReference`](DiagnosticKind::InvalidReference) when the library
    /// has no component of its identifier.
    pub fn insert_variant(&mut self, variant: Component) -> Result<(), FormatError> {
        let Some(name) = variant.variant.clone() else {
            return Err(component_error(
                DiagnosticKind::InvalidValue,
                None,
                format!(
                    "A variant of component {:?} has no variant name.",
                    variant.id
                ),
            ));
        };
        let entry = self
            .entries
            .get_mut(&variant.id.to_ascii_uppercase())
            .ok_or_else(|| {
                component_error(
                    DiagnosticKind::InvalidReference,
                    None,
                    format!("Variant {name:?} names unknown component {:?}.", variant.id),
                )
            })?;
        entry
            .variants
            .retain(|existing| existing.variant.as_deref() != Some(name.as_str()));
        entry.variants.push(Arc::new(variant));
        Ok(())
    }

    /// Adds every component of `other`, with its variants, replacing
    /// components of the same identifier.
    pub fn extend(&mut self, other: &Self) {
        for (id, entry) in &other.entries {
            self.entries.insert(id.clone(), entry.clone());
        }
    }

    /// The component with identifier `id`, compared case-insensitively.
    pub fn get(&self, id: &str) -> Option<&Component> {
        self.entry(id).map(|entry| entry.component.as_ref())
    }

    /// Protonation variants of the component with identifier `id`.
    pub fn variants(&self, id: &str) -> impl ExactSizeIterator<Item = &Component> {
        self.entry(id)
            .map_or(&[][..], |entry| entry.variants.as_slice())
            .iter()
            .map(Arc::as_ref)
    }

    /// Components in identifier order.
    pub fn components(&self) -> impl ExactSizeIterator<Item = &Component> {
        self.entries.values().map(|entry| entry.component.as_ref())
    }

    /// The number of components, not counting variants.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Whether the library has no components.
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    fn entry(&self, id: &str) -> Option<&ComponentEntry> {
        self.entries.get(&id.to_ascii_uppercase())
    }
}
