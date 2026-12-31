//! Writes component dictionary files.

use std::collections::HashMap;
use std::io::Write;

use super::bits::{pack, width_of};
use super::{
    coordinates, flag, ComponentDictionaryEntry, COMPONENT_DICTIONARY_VERSION, END_MAGIC,
    HEADER_BYTES, MAGIC, MAX_DECIMALS, MAX_DIRECTORY_BYTES, MAX_RECORD_BYTES, STEREO,
};
use crate::components::{Component, ComponentBondOrder, ComponentDetails};
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::stereo::StereoDescriptor;
use crc32fast::Hasher as Crc32;

fn write_error(kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
    FormatError::write(Format::ComponentDictionary, kind, message)
}

/// Writes a component dictionary file, one entry at a time.
///
/// Entries come in ascending order of their identifiers in ASCII capitals,
/// so equal entries give equal files.
///
/// ```
/// use kekule::components::{
///     ComponentDetails, ComponentDictionary, ComponentDictionaryEntry, ComponentDictionaryWriter,
///     ComponentLibrary,
/// };
///
/// let mut writer = ComponentDictionaryWriter::new(Vec::new())?;
/// for component in ComponentLibrary::bundled().components() {
///     let entry = ComponentDictionaryEntry::new(component.clone(), ComponentDetails::default());
///     writer.add(&entry)?;
/// }
/// let file = writer.finish()?;
///
/// let dictionary = ComponentDictionary::from_reader(std::io::Cursor::new(file))?;
/// let heme = dictionary.get("HEM")?.expect("written");
/// assert_eq!(Some(heme.component()), ComponentLibrary::bundled().get("HEM"));
/// # Ok::<(), kekule::diagnostics::FormatError>(())
/// ```
#[derive(Debug)]
pub struct ComponentDictionaryWriter<W> {
    writer: W,
    header: [u8; HEADER_BYTES],
    offset: u64,
    symbols: Symbols,
    entries: Vec<(String, usize, u32)>,
    release: String,
}

/// The names that records refer to by number, in order of first use.
#[derive(Debug, Default)]
struct Symbols {
    names: Vec<String>,
    numbers: HashMap<String, usize>,
}

impl Symbols {
    fn number(&mut self, name: &str) -> usize {
        if let Some(&number) = self.numbers.get(name) {
            return number;
        }
        let number = self.names.len();
        self.names.push(name.to_owned());
        self.numbers.insert(name.to_owned(), number);
        number
    }
}

impl<W: Write> ComponentDictionaryWriter<W> {
    /// Starts a file in `writer`. Wrap an unbuffered file in a
    /// [`BufWriter`](std::io::BufWriter).
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] of kind [`Io`](DiagnosticKind::Io) when
    /// `writer` fails.
    pub fn new(writer: W) -> Result<Self, FormatError> {
        let mut header = [0; HEADER_BYTES];
        header[..MAGIC.len()].copy_from_slice(&MAGIC);
        header[MAGIC.len()..].copy_from_slice(&COMPONENT_DICTIONARY_VERSION.to_le_bytes());
        let mut writer = Self {
            writer,
            header,
            offset: 0,
            symbols: Symbols::default(),
            entries: Vec::new(),
            release: String::new(),
        };
        writer.write(&header)?;
        Ok(writer)
    }

    /// Writes one entry.
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] of kind [`Io`](DiagnosticKind::Io) when the
    /// writer fails, [`Inconsistent`](DiagnosticKind::Inconsistent) when the
    /// entry does not follow the ones before it in identifier order or its
    /// template is itself a variant, or
    /// [`Limit`](DiagnosticKind::Limit) when it is too large for the format.
    pub fn add(&mut self, entry: &ComponentDictionaryEntry) -> Result<(), FormatError> {
        let component = entry.component();
        let id = component.id().to_ascii_uppercase();
        if component.variant().is_some() {
            return Err(write_error(
                DiagnosticKind::Inconsistent,
                format!("Component {id:?} is a protonation variant."),
            ));
        }
        if let Some((last, ..)) = self.entries.last().filter(|(last, ..)| *last >= id) {
            return Err(write_error(
                DiagnosticKind::Inconsistent,
                format!("Component {id:?} comes after component {last:?}. Sort the entries."),
            ));
        }
        let mut record = Vec::new();
        text(&mut record, component.id());
        self.component(&mut record, component)?;
        self.details(&mut record, entry.details());
        varint(&mut record, entry.variants().len() as u64);
        for variant in entry.variants() {
            text(&mut record, variant.variant().unwrap_or_default());
            self.component(&mut record, variant)?;
        }
        if record.len() > MAX_RECORD_BYTES {
            return Err(write_error(
                DiagnosticKind::Limit,
                format!(
                    "Component {id:?} takes {} bytes. A record has at most {MAX_RECORD_BYTES}.",
                    record.len()
                ),
            ));
        }
        if let Some(modified) = entry.details().modified() {
            if modified > self.release.as_str() {
                modified.clone_into(&mut self.release);
            }
        }
        let mut crc = Crc32::new();
        crc.update(&record);
        self.write(&record)?;
        self.entries.push((id, record.len(), crc.finalize()));
        Ok(())
    }

    /// Writes the directory and gives the writer back, flushed.
    ///
    /// # Errors
    ///
    /// A write [`FormatError`] of kind [`Io`](DiagnosticKind::Io) when the
    /// writer fails, or [`Limit`](DiagnosticKind::Limit) when the directory
    /// is too large for the format.
    pub fn finish(mut self) -> Result<W, FormatError> {
        let mut directory = Vec::new();
        text(&mut directory, &self.release);
        varint(&mut directory, self.symbols.names.len() as u64);
        for name in &self.symbols.names {
            text(&mut directory, name);
        }
        varint(&mut directory, self.entries.len() as u64);
        for (id, length, crc) in &self.entries {
            text(&mut directory, id);
            varint(&mut directory, *length as u64);
            directory.extend(crc.to_le_bytes());
        }
        if directory.len() > MAX_DIRECTORY_BYTES {
            return Err(write_error(
                DiagnosticKind::Limit,
                format!(
                    "The directory takes {} bytes. It has at most {MAX_DIRECTORY_BYTES}.",
                    directory.len()
                ),
            ));
        }
        let mut crc = Crc32::new();
        crc.update(&self.header);
        crc.update(&directory);
        let offset = self.offset;
        self.write(&directory)?;
        let mut trailer = Vec::new();
        trailer.extend(offset.to_le_bytes());
        trailer.extend((directory.len() as u64).to_le_bytes());
        trailer.extend(crc.finalize().to_le_bytes());
        trailer.extend(END_MAGIC);
        self.write(&trailer)?;
        self.writer
            .flush()
            .map_err(|error| FormatError::sink(Format::ComponentDictionary, error))?;
        Ok(self.writer)
    }

    fn write(&mut self, bytes: &[u8]) -> Result<(), FormatError> {
        self.writer
            .write_all(bytes)
            .map_err(|error| FormatError::sink(Format::ComponentDictionary, error))?;
        self.offset += bytes.len() as u64;
        Ok(())
    }

    fn symbol(&mut self, output: &mut Vec<u8>, name: &str) {
        varint(output, self.symbols.number(name) as u64);
    }

    fn details(&mut self, output: &mut Vec<u8>, details: &ComponentDetails) {
        self.symbol(output, details.release_status().unwrap_or_default());
        self.symbol(output, details.modified().unwrap_or_default());
        texts(output, details.replaced_by());
        texts(output, details.synonyms());
        text(output, details.smiles().unwrap_or_default());
        text(output, details.inchi_key().unwrap_or_default());
    }

    fn component(
        &mut self,
        output: &mut Vec<u8>,
        component: &Component,
    ) -> Result<(), FormatError> {
        let alternates = component
            .atoms
            .iter()
            .any(|atom| atom.alternate_name.is_some());
        let mut flags = 0;
        for (present, bit) in [
            (component.one_letter_code.is_some(), flag::ONE_LETTER_CODE),
            (
                component.model_coordinates_source.is_some(),
                flag::MODEL_SOURCE,
            ),
            (component.force_field.is_some(), flag::FORCE_FIELD),
            (!component.parents.is_empty(), flag::PARENTS),
            (alternates, flag::ALTERNATE_NAMES),
        ] {
            if present {
                flags |= bit;
            }
        }
        output.push(flags);
        text(output, &component.name);
        self.symbol(output, &component.kind);
        for optional in [
            &component.one_letter_code,
            &component.model_coordinates_source,
            &component.force_field,
        ]
        .into_iter()
        .flatten()
        {
            text(output, optional);
        }
        if !component.parents.is_empty() {
            texts(output, &component.parents);
        }

        varint(output, component.atoms.len() as u64);
        for atom in &component.atoms {
            self.symbol(output, &atom.name);
        }
        if alternates {
            let present = component
                .atoms
                .iter()
                .map(|atom| u64::from(atom.alternate_name.is_some()));
            pack(output, 1, present);
            for atom in &component.atoms {
                if let Some(name) = &atom.alternate_name {
                    self.symbol(output, name);
                }
            }
        }
        let mut classes = Vec::with_capacity(component.atoms.len());
        for atom in &component.atoms {
            let mut class = vec![atom.element.atomic_number()];
            varint(
                &mut class,
                atom.isotope.map_or(0, |isotope| u64::from(isotope) + 1),
            );
            // Zero is unknown; a known charge follows its zigzag code by one.
            varint(
                &mut class,
                atom.formal_charge
                    .map_or(0, |charge| zigzag(i64::from(charge)) + 1),
            );
            class.push(
                u8::from(atom.aromatic) | u8::from(atom.leaving) << 1 | stereo(atom.stereo)? << 2,
            );
            classes.push(class);
        }
        dictionary_column(output, &classes);
        for set in 0..2 {
            let points = component
                .atoms
                .iter()
                .map(|atom| atom.positions[set].map(|point| [point.x, point.y, point.z]))
                .collect::<Vec<_>>();
            positions(output, &points);
        }

        varint(output, component.bonds.len() as u64);
        let mut classes = Vec::with_capacity(component.bonds.len());
        for bond in &component.bonds {
            classes.push(vec![
                order(bond.order),
                u8::from(bond.aromatic)
                    | u8::from(bond.metal_coordination) << 1
                    | stereo(bond.stereo)? << 2,
            ]);
        }
        dictionary_column(output, &classes);
        let width = width_of(component.atoms.len().saturating_sub(1) as u64);
        let ends = component.bonds.iter().flat_map(|bond| bond.atoms);
        pack(output, width, ends.map(|atom| atom as u64));
        Ok(())
    }
}

/// A code of [`STEREO`], for a configuration a dictionary can state.
fn stereo(descriptor: Option<StereoDescriptor>) -> Result<u8, FormatError> {
    STEREO
        .iter()
        .position(|&known| known == descriptor)
        .map(|code| code as u8)
        .ok_or_else(|| {
            write_error(
                DiagnosticKind::Unsupported,
                "The format states only the configurations R, S, E, and Z.",
            )
        })
}

const fn order(order: ComponentBondOrder) -> u8 {
    match order {
        ComponentBondOrder::Single => 1,
        ComponentBondOrder::Double => 2,
        ComponentBondOrder::Triple => 3,
        ComponentBondOrder::Quadruple => 4,
        ComponentBondOrder::Aromatic => 5,
        ComponentBondOrder::Delocalized => 6,
        ComponentBondOrder::Pi => 7,
        ComponentBondOrder::Polymeric => 8,
    }
}

const fn zigzag(value: i64) -> u64 {
    ((value << 1) ^ (value >> 63)) as u64
}

fn varint(output: &mut Vec<u8>, mut value: u64) {
    while value >= 0x80 {
        output.push((value & 0x7F) as u8 | 0x80);
        value >>= 7;
    }
    output.push(value as u8);
}

fn text(output: &mut Vec<u8>, text: &str) {
    varint(output, text.len() as u64);
    output.extend(text.as_bytes());
}

fn texts(output: &mut Vec<u8>, values: &[String]) {
    varint(output, values.len() as u64);
    for value in values {
        text(output, value);
    }
}

/// The distinct `values` in order of first use, then each value's place
/// among them.
fn dictionary_column(output: &mut Vec<u8>, values: &[Vec<u8>]) {
    let mut distinct = Vec::<&Vec<u8>>::new();
    let places = values
        .iter()
        .map(|value| {
            let place = distinct.iter().position(|known| *known == value);
            place.unwrap_or_else(|| {
                distinct.push(value);
                distinct.len() - 1
            }) as u64
        })
        .collect::<Vec<_>>();
    varint(output, distinct.len() as u64);
    for value in &distinct {
        output.extend(*value);
    }
    pack(
        output,
        width_of(distinct.len().saturating_sub(1) as u64),
        places,
    );
}

/// One coordinate set: as whole numbers of the fewest decimal places that
/// give every coordinate back exactly, else as their bits.
fn positions(output: &mut Vec<u8>, points: &[Option<[f64; 3]>]) {
    let present = points.iter().flatten().copied().collect::<Vec<_>>();
    if present.is_empty() {
        output.push(coordinates::NONE);
        return;
    }
    let partial = if present.len() < points.len() {
        coordinates::PARTIAL
    } else {
        0
    };
    let scaled = (0..=MAX_DECIMALS).find_map(|decimals| {
        let scale = 10f64.powi(i32::from(decimals));
        let whole = present
            .iter()
            .flatten()
            .map(|&value| {
                let whole = (value * scale).round();
                let exact = whole.abs() <= f64::from(i32::MAX / 4)
                    && (whole / scale).to_bits() == value.to_bits();
                exact.then_some(whole as i64)
            })
            .collect::<Option<Vec<_>>>()?;
        Some((decimals, whole))
    });
    output.push(
        partial
            | scaled
                .as_ref()
                .map_or(coordinates::BITS, |_| coordinates::DECIMAL),
    );
    if partial != 0 {
        pack(
            output,
            1,
            points.iter().map(|point| u64::from(point.is_some())),
        );
    }
    let Some((decimals, whole)) = scaled else {
        for value in present.iter().flatten() {
            output.extend(value.to_bits().to_le_bytes());
        }
        return;
    };
    output.push(decimals);
    for axis in 0..3 {
        let column = whole.iter().skip(axis).step_by(3).copied();
        let lowest = column.clone().min().unwrap_or(0);
        let highest = column.clone().max().unwrap_or(0);
        let width = width_of((highest - lowest) as u64);
        varint(output, zigzag(lowest));
        output.push(width as u8);
        pack(output, width, column.map(|value| (value - lowest) as u64));
    }
}
