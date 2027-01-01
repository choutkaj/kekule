//! The objects that follow each other in one native stream.

use std::io::{ErrorKind, Read};

use super::decode::read_native_at;
use super::{NativeObject, NativeReadOptions};
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};

/// Iterator over the objects of one native stream, made by
/// [`native::objects`](crate::native::objects).
///
/// It ends after the last object, or after the first error.
#[derive(Debug)]
pub struct NativeObjects<R> {
    reader: R,
    options: NativeReadOptions,
    /// The offset of the next object in the stream.
    offset: u64,
    done: bool,
}

impl<R: Read> NativeObjects<R> {
    pub(super) fn new(reader: R, options: NativeReadOptions) -> Self {
        Self {
            reader,
            options,
            offset: 0,
            done: false,
        }
    }

    /// The next object, or `None` where the input ends before one.
    fn read(&mut self) -> Result<Option<NativeObject>, FormatError> {
        self.options.check()?;
        let Some(first) = self.first_byte()? else {
            return Ok(None);
        };
        let first = [first];
        let mut input = first.as_slice().chain(&mut self.reader);
        let (object, end) = read_native_at(&mut input, self.offset, self.options)?;
        self.offset = end;
        Ok(Some(object))
    }

    /// The first byte of the next object, which tells a stream that ends
    /// between objects from one that ends inside an object.
    fn first_byte(&mut self) -> Result<Option<u8>, FormatError> {
        let mut byte = [0];
        loop {
            return match self.reader.read(&mut byte) {
                Ok(0) => Ok(None),
                Ok(_) => Ok(Some(byte[0])),
                Err(error) if error.kind() == ErrorKind::Interrupted => continue,
                Err(error) => Err(FormatError::parse(Format::Native, DiagnosticKind::Io, "")
                    .at_byte(self.offset)
                    .with_source(error)),
            };
        }
    }
}

impl<R: Read> Iterator for NativeObjects<R> {
    type Item = Result<NativeObject, FormatError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let item = self.read().transpose();
        self.done = !matches!(item, Some(Ok(_)));
        item
    }
}

impl<R: Read> std::iter::FusedIterator for NativeObjects<R> {}
