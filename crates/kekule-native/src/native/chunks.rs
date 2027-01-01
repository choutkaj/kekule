//! Chunk tags and the framing constants of the native container.

/// A chunk's four-letter tag. An uppercase first letter marks a critical
/// chunk, a lowercase one an ancillary chunk.
pub(super) type Tag = [u8; 4];

/// A topology's atoms, bonds, stereo, hierarchy, and properties.
pub(super) const TOPO: Tag = *b"TOPO";
/// One geometry.
pub(super) const GEOM: Tag = *b"GEOM";
/// A structure set's properties and geometry count.
pub(super) const SSET: Tag = *b"SSET";
/// The provenance of one structure.
pub(super) const PROV: Tag = *b"PROV";
/// The head of a multi-topology set: its properties, its number of
/// topologies, and the topology of each geometry.
pub(super) const MSET: Tag = *b"MSET";
/// The Kekule version that wrote the file, for inspection. Decoding ignores
/// it.
pub(super) const KVER: Tag = *b"kver";
/// The end marker, followed by the checksum. It is no chunk.
pub(super) const KEND: Tag = *b"KEND";

/// Every chunk tag this Kekule reads, in no particular order.
pub(super) const KNOWN: [Tag; 6] = [KVER, TOPO, GEOM, SSET, MSET, PROV];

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
