use super::{DiagnosticKind, Format, FormatError, LimitExceeded, Resource};

/// Normalizes line terminators of `input` to `\n`, copying it once.
///
/// Every terminator (`\r\n`, `\r`, `\n`) counts as one line, so line numbers in
/// the normalized text equal line numbers in the original input.
pub(crate) fn normalize_line_endings(input: &str) -> String {
    if !input.contains('\r') {
        return input.to_owned();
    }
    let mut normalized = String::with_capacity(input.len());
    let mut chars = input.chars().peekable();
    while let Some(character) = chars.next() {
        if character == '\r' {
            if chars.peek() == Some(&'\n') {
                chars.next();
            }
            normalized.push('\n');
        } else {
            normalized.push(character);
        }
    }
    normalized
}

/// Reads at most `max_bytes` of UTF-8 text from `reader`, failing with a
/// parse-stage [`FormatError`] of `format` without a location.
pub(crate) fn read_bounded(
    reader: impl std::io::Read,
    max_bytes: usize,
    format: Format,
) -> Result<String, FormatError> {
    use std::io::Read;

    let limit = u64::try_from(max_bytes)
        .unwrap_or(u64::MAX)
        .saturating_add(1);
    let mut bytes = Vec::new();
    reader
        .take(limit)
        .read_to_end(&mut bytes)
        .map_err(|error| FormatError::parse(format, DiagnosticKind::Io, "").with_source(error))?;
    if bytes.len() > max_bytes {
        let limit = LimitExceeded::new(Resource::InputBytes, max_bytes, bytes.len());
        return Err(FormatError::parse(
            format,
            DiagnosticKind::Limit,
            format!("The input exceeds its {}.", limit.describe()),
        )
        .exceeding(limit));
    }
    String::from_utf8(bytes).map_err(|error| {
        FormatError::parse(format, DiagnosticKind::Io, "The input is not valid UTF-8.")
            .with_source(error)
    })
}

/// Reads one line ended by `\n`, `\r\n`, or `\r` into `line`, keeping at most
/// `limit` bytes. Returns `None` at the end of input, or whether bytes were
/// dropped.
pub(crate) fn read_line(
    reader: &mut impl std::io::BufRead,
    line: &mut Vec<u8>,
    limit: usize,
) -> std::io::Result<Option<bool>> {
    line.clear();
    let mut truncated = false;
    let mut read_any = false;
    loop {
        let (consumed, terminator) = {
            let buffer = match reader.fill_buf() {
                Ok(buffer) => buffer,
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error),
            };
            if buffer.is_empty() {
                return Ok(read_any.then_some(truncated));
            }
            read_any = true;
            let end = buffer
                .iter()
                .position(|&byte| byte == b'\n' || byte == b'\r');
            let content = &buffer[..end.unwrap_or(buffer.len())];
            let room = limit.saturating_sub(line.len());
            truncated |= content.len() > room;
            line.extend_from_slice(&content[..content.len().min(room)]);
            match end {
                Some(end) => (end + 1, Some(buffer[end])),
                None => (buffer.len(), None),
            }
        };
        reader.consume(consumed);
        match terminator {
            None => continue,
            Some(b'\r') => loop {
                // `\r\n` is one terminator.
                match reader.fill_buf() {
                    Ok(next) => {
                        if next.first() == Some(&b'\n') {
                            reader.consume(1);
                        }
                        break;
                    }
                    Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(error) => return Err(error),
                }
            },
            Some(_) => {}
        }
        return Ok(Some(truncated));
    }
}

#[cfg(test)]
mod tests;
