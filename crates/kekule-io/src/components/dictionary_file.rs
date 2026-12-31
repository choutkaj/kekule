//! The component dictionary file: every template of the Chemical Component
//! Dictionary in one indexed file, read one component at a time.
//!
//! `docs/component-dictionary.md` specifies the bytes. [`encode`] writes
//! them, [`decode`] reads single records and the directory, and [`reader`]
//! finds and keeps the records of an open file.

mod bits;
mod decode;
mod encode;
mod reader;

pub use encode::ComponentDictionaryWriter;
pub use reader::ComponentDictionary;

use std::sync::Arc;

use super::{companion, component_error, Component, ComponentDetails};
use kekule_core::diagnostics::{DiagnosticKind, FormatError};
use crate::mmcif::cif::MmcifBlock;
use kekule_core::stereo::StereoDescriptor;

/// The file name extension of a component dictionary file, without its dot.
/// Readers identify the format by its first bytes, not by the name.
pub const COMPONENT_DICTIONARY_FILE_EXTENSION: &str = "kekccd";

/// The component dictionary format version this crate writes, and the newest
/// it reads.
pub const COMPONENT_DICTIONARY_VERSION: u32 = 1;

/// The bytes every file starts with, damaged by text-mode transfers as the
/// native format's are.
const MAGIC: [u8; 8] = [0x8B, b'K', b'C', b'D', 0x0D, 0x0A, 0x1A, 0x0A];
/// The bytes every file ends with.
const END_MAGIC: [u8; 4] = *b"KCDE";
/// The magic and version.
const HEADER_BYTES: usize = 12;
/// The directory's offset, length, and checksum, and the end magic.
const TRAILER_BYTES: usize = 24;
/// The longest record a file may hold. The longest of the dictionary has
/// about 10 kB.
const MAX_RECORD_BYTES: usize = 1 << 20;
/// The longest directory a file may hold.
const MAX_DIRECTORY_BYTES: usize = 1 << 28;
/// The most decimal places coordinates are stored as whole numbers with.
const MAX_DECIMALS: u8 = 6;

/// Which optional fields a component record holds.
mod flag {
    pub(super) const ONE_LETTER_CODE: u8 = 1;
    pub(super) const MODEL_SOURCE: u8 = 1 << 1;
    pub(super) const FORCE_FIELD: u8 = 1 << 2;
    pub(super) const PARENTS: u8 = 1 << 3;
    pub(super) const ALTERNATE_NAMES: u8 = 1 << 4;
    pub(super) const ALL: u8 = (1 << 5) - 1;
}

/// How a coordinate set is stored.
mod coordinates {
    pub(super) const NONE: u8 = 0;
    pub(super) const DECIMAL: u8 = 1;
    pub(super) const BITS: u8 = 2;
    /// Added when some atoms have no position.
    pub(super) const PARTIAL: u8 = 1 << 7;
}

/// The stereo configurations a dictionary states, by code.
const STEREO: [Option<StereoDescriptor>; 5] = [
    None,
    Some(StereoDescriptor::R),
    Some(StereoDescriptor::S),
    Some(StereoDescriptor::E),
    Some(StereoDescriptor::Z),
];

/// One component of a dictionary: its template, what the dictionary states
/// beside it, and its protonation variants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComponentDictionaryEntry {
    pub(super) component: Arc<Component>,
    pub(super) details: ComponentDetails,
    pub(super) variants: Vec<Arc<Component>>,
}

impl ComponentDictionaryEntry {
    /// An entry without protonation variants.
    pub fn new(component: Component, details: ComponentDetails) -> Self {
        Self {
            component: Arc::new(component),
            details,
            variants: Vec::new(),
        }
    }

    /// Reads one entry of the Chemical Component Dictionary from its CIF
    /// data block.
    ///
    /// # Errors
    ///
    /// Those of [`Component::from_mmcif_block`] and
    /// [`ComponentDetails::from_mmcif_block`].
    pub fn from_mmcif_block(block: &MmcifBlock) -> Result<Self, FormatError> {
        Ok(Self::new(
            Component::from_mmcif_block(block)?,
            ComponentDetails::from_mmcif_block(block)?,
        ))
    }

    /// Adds the protonation variant that `block` states, an entry of the
    /// wwPDB Protonation Variants Companion Dictionary such as
    /// `HIS_LL_DHD1`. The variant is named by its identifier's rest,
    /// `LL_DHD1`, and follows those added before it.
    ///
    /// Three things differ from the text. The companion charges a linking
    /// `N` or `C` -1 where a neighbour is cut off; that open valence reads
    /// as 0. A tautomer it writes charge separated, `HIS` with its hydrogen
    /// on `ND1`, reads without charges. Leaving atoms, which it does not
    /// flag, are the component's.
    ///
    /// # Errors
    ///
    /// Those of [`Component::from_mmcif_block`], and an interpretation
    /// [`FormatError`] of kind
    /// [`InvalidReference`](DiagnosticKind::InvalidReference) for a block of
    /// another component, or [`Inconsistent`](DiagnosticKind::Inconsistent)
    /// for a variant the entry already has.
    pub fn add_variant_from_mmcif_block(&mut self, block: &MmcifBlock) -> Result<(), FormatError> {
        let variant = companion::variant_from_block(block, &self.component)?;
        let name = variant.variant();
        if self.variants.iter().any(|known| known.variant() == name) {
            return Err(component_error(
                DiagnosticKind::Inconsistent,
                None,
                format!(
                    "Component {:?} repeats variant {:?}.",
                    variant.id(),
                    name.unwrap_or_default()
                ),
            ));
        }
        self.variants.push(Arc::new(variant));
        Ok(())
    }

    /// The template.
    pub fn component(&self) -> &Component {
        &self.component
    }

    /// The template, shared.
    pub fn shared_component(&self) -> Arc<Component> {
        Arc::clone(&self.component)
    }

    /// What the dictionary states beside the template.
    pub fn details(&self) -> &ComponentDetails {
        &self.details
    }

    /// The protonation variants of the companion dictionary, in its order;
    /// only standard amino acids have any. Their names
    /// ([`Component::variant`]) are the companion's: `LL` is the residue
    /// within a chain, `LSN3` the protonated N terminus, `LEO2` and `LEO2H`
    /// the C-terminal carboxylate and acid, `LFOH` and `LFZW` the free amino
    /// acid, neutral and as a zwitterion. A suffix `_D` and an atom name,
    /// such as `LL_DHD1`, says which side-chain hydrogen is absent, and
    /// `_RNH1` that arginine's charge is on `NH1`.
    ///
    /// Readers do not choose among them: they derive the same states from a
    /// residue's hydrogens and links.
    pub fn variants(&self) -> impl ExactSizeIterator<Item = &Component> {
        self.variants.iter().map(Arc::as_ref)
    }

    /// The variant of that name.
    pub fn variant(&self, name: &str) -> Option<&Component> {
        self.variants()
            .find(|variant| variant.variant() == Some(name))
    }
}
