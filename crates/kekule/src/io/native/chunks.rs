//! Chunk tags and the framing constants of the native container.

/// A chunk's four-letter tag. An uppercase first letter marks a critical
/// chunk, a lowercase one an ancillary chunk.
pub(super) type Tag = [u8; 4];

/// A topology's atoms, bonds, stereo, hierarchy, and properties.
pub(super) const TOPO: Tag = *b"TOPO";
/// One geometry.
pub(super) const GEOM: Tag = *b"GEOM";
/// A structure set's properties, geometry count, order, columns, and column
/// periods.
pub(super) const SSET: Tag = *b"SSET";
/// Marks a structure set whose geometries are stored elsewhere.
pub(super) const GEXT: Tag = *b"GEXT";
/// The provenance of one structure.
pub(super) const PROV: Tag = *b"PROV";
/// The end marker, followed by the checksum. It is no chunk.
pub(super) const KEND: Tag = *b"KEND";

/// Every chunk tag this Kekule reads, in no particular order.
pub(super) const KNOWN: [Tag; 5] = [TOPO, GEOM, SSET, GEXT, PROV];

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
