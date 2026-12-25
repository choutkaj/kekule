//! Columns of unsigned values of one bit width, least significant bit first.

/// The bits that hold every value up to `largest`.
pub(super) const fn width_of(largest: u64) -> u32 {
    u64::BITS - largest.leading_zeros()
}

/// The bytes that hold `count` values of `width` bits, or `None` when that
/// overflows.
pub(super) fn packed_bytes(count: usize, width: u32) -> Option<usize> {
    Some(count.checked_mul(width as usize)?.div_ceil(8))
}

/// Appends `values`, each below 2^`width`; `width` is at most 32.
pub(super) fn pack(output: &mut Vec<u8>, width: u32, values: impl IntoIterator<Item = u64>) {
    let mut pending = 0u64;
    let mut filled = 0;
    for value in values {
        debug_assert!(width_of(value) <= width, "values fit their width");
        pending |= value << filled;
        filled += width;
        while filled >= 8 {
            output.push((pending & 0xFF) as u8);
            pending >>= 8;
            filled -= 8;
        }
    }
    if filled > 0 {
        output.push((pending & 0xFF) as u8);
    }
}

/// The values of `width` bits that `bytes` hold; `width` is at most 32.
pub(super) struct Unpacked<'b> {
    bytes: std::slice::Iter<'b, u8>,
    width: u32,
    pending: u64,
    filled: u32,
}

impl<'b> Unpacked<'b> {
    pub(super) fn new(bytes: &'b [u8], width: u32) -> Self {
        Self {
            bytes: bytes.iter(),
            width,
            pending: 0,
            filled: 0,
        }
    }

    /// The next value; bits past the end are zero.
    pub(super) fn next_value(&mut self) -> u64 {
        while self.filled < self.width {
            let byte = self.bytes.next().copied().unwrap_or(0);
            self.pending |= u64::from(byte) << self.filled;
            self.filled += 8;
        }
        let value = self.pending & ((1u64 << self.width) - 1);
        self.pending >>= self.width;
        self.filled -= self.width;
        value
    }

    /// Whether the bits after the last value are zero, as the writer leaves
    /// them.
    pub(super) fn is_finished(&self) -> bool {
        self.pending == 0 && self.bytes.len() == 0
    }
}
