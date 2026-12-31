//! Reads the records and the directory of component dictionary files.
//!
//! The input is untrusted: every count is checked against the bytes that
//! are left before storage is reserved, and everything a template promises,
//! such as distinct atom names and bonds between its atoms, is checked.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::bits::{packed_bytes, width_of, Unpacked};
use super::{coordinates, flag, ComponentDictionaryEntry, MAX_DECIMALS, STEREO};
use crate::components::{
    Component, ComponentAtom, ComponentBond, ComponentBondOrder, ComponentDetails,
};
use kekule_core::diagnostics::{DiagnosticKind, Format, FormatError};
use kekule_core::math::Point3;
use kekule_core::{molecule::Element, stereo::StereoDescriptor};

type Result<T> = std::result::Result<T, FormatError>;

/// A cursor over one record or the directory, whose first byte lies at
/// `start` of the file.
pub(super) struct Decoder<'b> {
    bytes: &'b [u8],
    start: u64,
    position: usize,
}

/// One directory row: a record's component, length, and checksum.
pub(super) struct DirectoryRow {
    pub(super) id: Box<str>,
    pub(super) length: usize,
    pub(super) crc: u32,
}

/// The directory of a file.
pub(super) struct Directory {
    pub(super) release: String,
    pub(super) symbols: Vec<Box<str>>,
    pub(super) rows: Vec<DirectoryRow>,
}

/// What one atom class states.
#[derive(Clone, Copy)]
struct AtomClass {
    element: Element,
    isotope: Option<u16>,
    formal_charge: Option<i8>,
    aromatic: bool,
    leaving: bool,
    stereo: Option<StereoDescriptor>,
}

/// What one bond class states.
#[derive(Clone, Copy)]
struct BondClass {
    order: ComponentBondOrder,
    aromatic: bool,
    metal_coordination: bool,
    stereo: Option<StereoDescriptor>,
}

impl<'b> Decoder<'b> {
    pub(super) const fn new(bytes: &'b [u8], start: u64) -> Self {
        Self {
            bytes,
            start,
            position: 0,
        }
    }

    fn error(&self, kind: DiagnosticKind, message: impl Into<String>) -> FormatError {
        FormatError::parse(Format::ComponentDictionary, kind, message)
            .at_byte(self.start + self.position as u64)
    }

    fn invalid(&self, message: impl Into<String>) -> FormatError {
        self.error(DiagnosticKind::InvalidValue, message)
    }

    const fn left(&self) -> usize {
        self.bytes.len() - self.position
    }

    fn take(&mut self, count: usize) -> Result<&'b [u8]> {
        if count > self.left() {
            return Err(self.error(DiagnosticKind::Syntax, "A record ends before its fields."));
        }
        let taken = &self.bytes[self.position..self.position + count];
        self.position += count;
        Ok(taken)
    }

    fn array<const N: usize>(&mut self) -> Result<[u8; N]> {
        let mut array = [0; N];
        array.copy_from_slice(self.take(N)?);
        Ok(array)
    }

    fn byte(&mut self) -> Result<u8> {
        Ok(self.array::<1>()?[0])
    }

    fn varint(&mut self) -> Result<u64> {
        let mut value = 0u64;
        for shift in (0..u64::BITS).step_by(7) {
            let byte = self.byte()?;
            let part = u64::from(byte & 0x7F);
            if part << shift >> shift != part || (byte == 0 && shift > 0) {
                return Err(self.invalid("A number is malformed."));
            }
            value |= part << shift;
            if byte & 0x80 == 0 {
                return Ok(value);
            }
        }
        Err(self.invalid("A number is malformed."))
    }

    /// A count of items that take at least `bits` bits each.
    fn count(&mut self, bits: usize) -> Result<usize> {
        let count = self.varint()?;
        let most = self.left() as u64 * 8 / bits as u64;
        if count > most {
            return Err(self.error(
                DiagnosticKind::Syntax,
                format!("A list of {count} items ends early."),
            ));
        }
        Ok(count as usize)
    }

    fn text(&mut self) -> Result<&'b str> {
        let length = self.count(8)?;
        let bytes = self.take(length)?;
        std::str::from_utf8(bytes).map_err(|_| self.invalid("A text is not valid UTF-8."))
    }

    fn optional_text(&mut self) -> Result<Option<String>> {
        let text = self.text()?;
        Ok((!text.is_empty()).then(|| text.to_owned()))
    }

    fn texts(&mut self) -> Result<Vec<String>> {
        let count = self.count(8)?;
        (0..count).map(|_| self.text().map(str::to_owned)).collect()
    }

    fn symbol<'s>(&mut self, symbols: &'s [Box<str>]) -> Result<&'s str> {
        let number = self.varint()?;
        usize::try_from(number)
            .ok()
            .and_then(|number| symbols.get(number))
            .map(|name| &**name)
            .ok_or_else(|| {
                self.error(
                    DiagnosticKind::InvalidReference,
                    format!("Name {number} does not exist."),
                )
            })
    }

    fn unpacked(&mut self, count: usize, width: u32) -> Result<Unpacked<'b>> {
        let bytes = packed_bytes(count, width).unwrap_or(usize::MAX);
        Ok(Unpacked::new(self.take(bytes)?, width))
    }

    fn finished(&self, values: &Unpacked<'_>) -> Result<()> {
        if values.is_finished() {
            Ok(())
        } else {
            Err(self.invalid("The unused bits of a column are not zero."))
        }
    }

    fn end(&self) -> Result<()> {
        if self.left() == 0 {
            Ok(())
        } else {
            Err(self.error(
                DiagnosticKind::Syntax,
                format!("{} bytes follow the last field.", self.left()),
            ))
        }
    }

    pub(super) fn directory(&mut self) -> Result<Directory> {
        let release = self.text()?.to_owned();
        let count = self.count(8)?;
        let mut symbols = Vec::with_capacity(count);
        for _ in 0..count {
            symbols.push(Box::from(self.text()?));
        }
        // An identifier's length, its length in the file, and its checksum.
        let count = self.count(8 * 6)?;
        let mut rows = Vec::<DirectoryRow>::with_capacity(count);
        for _ in 0..count {
            let id = self.text()?;
            if rows.last().is_some_and(|last| &*last.id >= id)
                || id.bytes().any(|byte| byte.is_ascii_lowercase())
            {
                return Err(self.error(
                    DiagnosticKind::Inconsistent,
                    format!("Component {id:?} is out of order."),
                ));
            }
            let length = self.varint()?;
            rows.push(DirectoryRow {
                id: id.into(),
                length: usize::try_from(length)
                    .ok()
                    .filter(|&length| length <= super::MAX_RECORD_BYTES)
                    .ok_or_else(|| self.invalid(format!("Component {id:?} has {length} bytes.")))?,
                crc: u32::from_le_bytes(self.array()?),
            });
        }
        self.end()?;
        Ok(Directory {
            release,
            symbols,
            rows,
        })
    }

    /// The entry of a record that the directory lists as `id`.
    pub(super) fn entry(
        &mut self,
        symbols: &[Box<str>],
        id: &str,
    ) -> Result<ComponentDictionaryEntry> {
        let stated = self.text()?;
        if !stated.eq_ignore_ascii_case(id) {
            return Err(self.error(
                DiagnosticKind::Inconsistent,
                format!("The record of component {id:?} holds component {stated:?}."),
            ));
        }
        let component = self.component(symbols, stated)?;
        let details = self.details(symbols)?;
        let count = self.count(8)?;
        let mut variants = Vec::<Arc<Component>>::new();
        for _ in 0..count {
            let name = self.text()?;
            if name.is_empty() || variants.iter().any(|known| known.variant() == Some(name)) {
                return Err(self.error(
                    DiagnosticKind::Inconsistent,
                    format!("Component {id:?} repeats or does not name a variant."),
                ));
            }
            let mut variant = self.component(symbols, stated)?;
            variant.variant = Some(name.to_owned());
            variants.push(Arc::new(variant));
        }
        self.end()?;
        Ok(ComponentDictionaryEntry {
            component: Arc::new(component),
            details,
            variants,
        })
    }

    fn details(&mut self, symbols: &[Box<str>]) -> Result<ComponentDetails> {
        let optional = |name: &str| (!name.is_empty()).then(|| name.to_owned());
        Ok(ComponentDetails {
            release_status: optional(self.symbol(symbols)?),
            modified: optional(self.symbol(symbols)?),
            replaced_by: self.texts()?,
            synonyms: self.texts()?,
            smiles: self.optional_text()?,
            inchi_key: self.optional_text()?,
        })
    }

    fn component(&mut self, symbols: &[Box<str>], id: &str) -> Result<Component> {
        let flags = self.byte()?;
        if flags & !flag::ALL != 0 {
            return Err(self.invalid(format!("Component {id:?} has unknown fields.")));
        }
        let name = self.text()?.to_owned();
        let kind = self.symbol(symbols)?.to_owned();
        let mut flagged = |bit| {
            (flags & bit != 0)
                .then(|| self.text().map(str::to_owned))
                .transpose()
        };
        let one_letter_code = flagged(flag::ONE_LETTER_CODE)?;
        let model_coordinates_source = flagged(flag::MODEL_SOURCE)?;
        let force_field = flagged(flag::FORCE_FIELD)?;
        let parents = if flags & flag::PARENTS != 0 {
            self.texts()?
        } else {
            Vec::new()
        };
        let atoms = self.atoms(symbols, id, flags & flag::ALTERNATE_NAMES != 0)?;
        let bonds = self.bonds(id, atoms.len())?;
        Ok(Component {
            id: id.to_owned(),
            name,
            kind,
            variant: None,
            one_letter_code,
            parents,
            force_field,
            model_coordinates_source,
            atoms,
            bonds,
        })
    }

    fn atoms(
        &mut self,
        symbols: &[Box<str>],
        id: &str,
        alternates: bool,
    ) -> Result<Vec<ComponentAtom>> {
        let count = self.count(8)?;
        let mut names = Vec::with_capacity(count);
        for _ in 0..count {
            names.push(self.symbol(symbols)?);
        }
        let mut distinct = names.clone();
        distinct.sort_unstable();
        if distinct.windows(2).any(|pair| pair[0] == pair[1]) || distinct.first() == Some(&"") {
            return Err(self.error(
                DiagnosticKind::Inconsistent,
                format!("Component {id:?} repeats or does not name an atom."),
            ));
        }
        let mut alternate_names = vec![None; count];
        if alternates {
            let mut present = self.unpacked(count, 1)?;
            for name in &mut alternate_names {
                if present.next_value() == 1 {
                    *name = Some(self.symbol(symbols)?.to_owned());
                }
            }
            self.finished(&present)?;
        }
        let classes = self.dictionary_column(count, Self::atom_class)?;
        let ideal = self.positions(count)?;
        let model = self.positions(count)?;
        Ok(names
            .into_iter()
            .zip(alternate_names)
            .zip(classes)
            .zip(ideal.into_iter().zip(model))
            .map(
                |(((name, alternate_name), class), (ideal, model))| ComponentAtom {
                    name: name.to_owned(),
                    alternate_name,
                    element: class.element,
                    isotope: class.isotope,
                    formal_charge: class.formal_charge,
                    aromatic: class.aromatic,
                    leaving: class.leaving,
                    stereo: class.stereo,
                    positions: [ideal, model],
                },
            )
            .collect())
    }

    fn atom_class(&mut self) -> Result<AtomClass> {
        let number = self.byte()?;
        let element = Element::from_atomic_number(number)
            .ok_or_else(|| self.invalid(format!("Element {number} does not exist.")))?;
        let isotope = match self.varint()? {
            0 => None,
            next => Some(
                u16::try_from(next - 1)
                    .map_err(|_| self.invalid(format!("Mass number {} is invalid.", next - 1)))?,
            ),
        };
        let formal_charge = match self.varint()? {
            0 => None,
            next => Some(
                i8::try_from(unzigzag(next - 1))
                    .map_err(|_| self.invalid("A charge is invalid."))?,
            ),
        };
        let flags = self.byte()?;
        Ok(AtomClass {
            element,
            isotope,
            formal_charge,
            aromatic: flags & 1 != 0,
            leaving: flags & 2 != 0,
            stereo: self.stereo(flags >> 2)?,
        })
    }

    fn stereo(&self, code: u8) -> Result<Option<StereoDescriptor>> {
        STEREO
            .get(usize::from(code))
            .copied()
            .ok_or_else(|| self.invalid(format!("Stereo configuration {code} is unknown.")))
    }

    fn dictionary_column<T: Copy>(
        &mut self,
        count: usize,
        mut value: impl FnMut(&mut Self) -> Result<T>,
    ) -> Result<Vec<T>> {
        let distinct = self.count(8)?;
        if distinct > count || (distinct == 0 && count > 0) {
            return Err(self.invalid(format!("{count} items have {distinct} distinct values.")));
        }
        let mut values = Vec::with_capacity(distinct);
        for _ in 0..distinct {
            values.push(value(self)?);
        }
        let mut places = self.unpacked(count, width_of(distinct.saturating_sub(1) as u64))?;
        let mut column = Vec::new();
        for _ in 0..count {
            let place = places.next_value() as usize;
            column.push(*values.get(place).ok_or_else(|| {
                self.error(
                    DiagnosticKind::InvalidReference,
                    format!("Value {place} of a column does not exist."),
                )
            })?);
        }
        self.finished(&places)?;
        Ok(column)
    }

    fn positions(&mut self, count: usize) -> Result<Vec<Option<Point3>>> {
        let code = self.byte()?;
        let mode = code & !coordinates::PARTIAL;
        if mode == coordinates::NONE && code == mode {
            return Ok(vec![None; count]);
        }
        let mut present = vec![true; count];
        if code != mode {
            let mut bits = self.unpacked(count, 1)?;
            for present in &mut present {
                *present = bits.next_value() == 1;
            }
            self.finished(&bits)?;
        }
        let given = present.iter().filter(|&&present| present).count();
        let mut points = vec![[0.0f64; 3]; given];
        match mode {
            coordinates::DECIMAL => {
                let decimals = self.byte()?;
                if decimals > MAX_DECIMALS {
                    return Err(self.invalid(format!("{decimals} decimal places are too many.")));
                }
                let scale = 10f64.powi(i32::from(decimals));
                for axis in 0..3 {
                    let lowest = unzigzag(self.varint()?);
                    let width = u32::from(self.byte()?);
                    if width > 32 || i32::try_from(lowest).is_err() {
                        return Err(self.invalid("A coordinate column is malformed."));
                    }
                    let mut values = self.unpacked(given, width)?;
                    for point in &mut points {
                        // Both terms are below 2^33, so the sum is exact.
                        point[axis] = (lowest + values.next_value() as i64) as f64 / scale;
                    }
                    self.finished(&values)?;
                }
            }
            coordinates::BITS => {
                for value in points.iter_mut().flatten() {
                    *value = f64::from_bits(u64::from_le_bytes(self.array()?));
                    if !value.is_finite() {
                        return Err(self.invalid("A coordinate is not finite."));
                    }
                }
            }
            _ => return Err(self.invalid(format!("Coordinate encoding {code} is unknown."))),
        }
        let mut points = points.into_iter();
        Ok(present
            .into_iter()
            .map(|present| {
                present
                    .then(|| points.next())
                    .flatten()
                    .map(|[x, y, z]| Point3::new(x, y, z))
            })
            .collect())
    }

    fn bonds(&mut self, id: &str, atoms: usize) -> Result<Vec<ComponentBond>> {
        let count = self.varint()?;
        let width = width_of(atoms.saturating_sub(1) as u64);
        // Bonds join distinct atoms, so each takes at least two bits.
        let most = if width == 0 {
            0
        } else {
            self.left() as u64 * 8 / (2 * u64::from(width))
        };
        if count > most {
            return Err(self.error(
                DiagnosticKind::Syntax,
                format!("The list of {count} bonds of component {id:?} ends early."),
            ));
        }
        let count = count as usize;
        let classes = self.dictionary_column(count, Self::bond_class)?;
        let mut ends = self.unpacked(2 * count, width)?;
        let mut pairs = BTreeSet::new();
        let mut bonds = Vec::new();
        for class in classes {
            let [a, b] = [ends.next_value() as usize, ends.next_value() as usize];
            if a >= atoms || b >= atoms || a == b || !pairs.insert((a.min(b), a.max(b))) {
                return Err(self.error(
                    DiagnosticKind::InvalidReference,
                    format!("Component {id:?} cannot bond atoms {a} and {b}."),
                ));
            }
            bonds.push(ComponentBond {
                atoms: [a, b],
                order: class.order,
                aromatic: class.aromatic,
                metal_coordination: class.metal_coordination,
                stereo: class.stereo,
            });
        }
        self.finished(&ends)?;
        Ok(bonds)
    }

    fn bond_class(&mut self) -> Result<BondClass> {
        let order = match self.byte()? {
            1 => ComponentBondOrder::Single,
            2 => ComponentBondOrder::Double,
            3 => ComponentBondOrder::Triple,
            4 => ComponentBondOrder::Quadruple,
            5 => ComponentBondOrder::Aromatic,
            6 => ComponentBondOrder::Delocalized,
            7 => ComponentBondOrder::Pi,
            8 => ComponentBondOrder::Polymeric,
            code => return Err(self.invalid(format!("Bond order {code} is unknown."))),
        };
        let flags = self.byte()?;
        Ok(BondClass {
            order,
            aromatic: flags & 1 != 0,
            metal_coordination: flags & 2 != 0,
            stereo: self.stereo(flags >> 2)?,
        })
    }
}

const fn unzigzag(code: u64) -> i64 {
    (code >> 1) as i64 ^ -((code & 1) as i64)
}
