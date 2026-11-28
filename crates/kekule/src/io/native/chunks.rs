//! Chunk tags and the framing constants of the native container.

/// A chunk's four-letter tag. An uppercase first letter marks a critical
/// chunk, a lowercase one an ancillary chunk.
pub(super) type Tag = [u8; 4];

/// One molecule's represented chemistry and properties.
pub(super) const MOLE: Tag = *b"MOLE";
/// A molecule's valence perception.
pub(super) const PVAL: Tag = *b"pval";
/// A molecule's ring perception.
pub(super) const PRNG: Tag = *b"prng";
/// A molecule's aromaticity perception.
pub(super) const PARO: Tag = *b"paro";
/// A molecule's conjugation perception.
pub(super) const PCNJ: Tag = *b"pcnj";
/// A molecule's resonance perception.
pub(super) const PRES: Tag = *b"pres";
/// A molecule's CIP descriptors.
pub(super) const PCIP: Tag = *b"pcip";
/// A topology's definitions, instances, atom order, hierarchy, and
/// properties.
pub(super) const TOPO: Tag = *b"TOPO";
/// One geometry.
pub(super) const GEOM: Tag = *b"GEOM";
/// A structure set's properties, geometry count, order, columns, and
/// sampling record.
pub(super) const SSET: Tag = *b"SSET";
/// Marks a structure set whose geometries are stored elsewhere.
pub(super) const GEXT: Tag = *b"GEXT";
/// One structure interpretation report.
pub(super) const REPT: Tag = *b"REPT";
/// Weights.
pub(super) const WGHT: Tag = *b"WGHT";
/// A clustering.
pub(super) const CLST: Tag = *b"CLST";
/// The end marker, followed by the checksum. It is no chunk.
pub(super) const KEND: Tag = *b"KEND";

/// Every chunk tag this Kekule reads, in no particular order.
pub(super) const KNOWN: [Tag; 14] = [
    MOLE, PVAL, PRNG, PARO, PCNJ, PRES, PCIP, TOPO, GEOM, SSET, GEXT, REPT, WGHT, CLST,
];

/// The payload bytes of every block of a chunk but its last.
pub(super) const BLOCK_BYTES: usize = 65_536;

/// The largest block length a reader accepts.
pub(super) const MAX_BLOCK_BYTES: u32 = 1 << 31;

/// Whether `tag` marks an ancillary chunk, one a reader may skip.
pub(super) const fn is_ancillary(tag: Tag) -> bool {
    tag[0].is_ascii_lowercase()
}

/// The tag as text, for messages. Tags are ASCII letters, checked before a
/// message names one.
pub(super) fn name(tag: Tag) -> String {
    tag.iter().map(|&byte| char::from(byte)).collect()
}
