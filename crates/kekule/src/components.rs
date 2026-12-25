//! Chemical component templates: residue and ligand definitions in the model of
//! the wwPDB Chemical Component Dictionary.
//!
//! Structural formats name each residue's component but rarely carry its bonds.
//! [`ComponentLibrary::bundled`](crate::components::ComponentLibrary::bundled) holds
//! the standard amino acids and nucleotides, water, common ions, cofactors, and
//! crystallization additives; read further definitions with
//! [`ComponentLibrary::from_mmcif`](crate::components::ComponentLibrary::from_mmcif).
//! Structures that molecular-mechanics tools write use force-field residue and
//! atom names; [`ComponentLibrary::amber`](crate::components::ComponentLibrary::amber)
//! and [`ComponentLibrary::charmm`](crate::components::ComponentLibrary::charmm)
//! define them. [`ComponentDictionary`] is a file of the complete dictionary
//! whose entries are read when they are needed; readers and writers take one
//! beside a library (`with_dictionary` of
//! [`ConnectivityOptions`](crate::macromolecular::ConnectivityOptions) and the
//! write options). [`DictionaryCharges`] holds the formal charges of the complete
//! dictionary, which readers give residues of components without a template.
//!
//! [`Component::interpret`] builds one entry, such as a downloaded `<ID>.cif`,
//! as a structure at its ideal or model coordinates, with stereo from them
//! checked against the configurations the entry states (see
//! [`ComponentInterpretation`]).
//!
//! ```
//! use kekule::components::ComponentLibrary;
//!
//! let alanine = ComponentLibrary::bundled().get("ALA").expect("bundled");
//! assert_eq!(alanine.name(), "ALANINE");
//! assert_eq!(alanine.atoms().len(), 13);
//! assert!(alanine.atom("CA").is_some());
//! assert!(ComponentLibrary::bundled().get("XYZ").is_none());
//! ```

pub use crate::ccd::{
    Component, ComponentAtom, ComponentBond, ComponentBondOrder, ComponentCoordinates,
    ComponentDetails, ComponentDictionary, ComponentDictionaryEntry, ComponentDictionaryWriter,
    ComponentLibrary, ComponentLinking, DictionaryAtomCharge, DictionaryCharges,
    COMPONENT_DICTIONARY_FILE_EXTENSION, COMPONENT_DICTIONARY_VERSION,
};
pub use crate::io::{
    ComponentCoordinatePreference, ComponentInterpretIssue, ComponentInterpretOptions,
    ComponentInterpretation, ComponentInterpretationReport,
};
