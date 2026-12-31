//! V2000 CTAB rendering of a prepared record.
use kekule_core::diagnostics::FormatError;
use crate::formats::write_policy::MOLFILE_WRITE;
use crate::molfile::v2000::{V2000_MAX_ATOMS, V2000_MAX_BONDS};
use crate::molfile::MolfileVersion;

use super::record::{bond_code, bond_stereo_code, radical_code, MolfileAtom};
use super::MolfileRecord;

/// Coordinates occupy fixed 10-column fields with four decimal places.
const COORDINATE_DECIMALS: usize = 4;

/// The value a coordinate takes once written, so stereo projection and the
/// header's dimensional code can judge the geometry readers will see.
pub(super) fn emitted_coordinate(value: f64) -> f64 {
    format!("{value:.COORDINATE_DECIMALS$}")
        .parse()
        .expect("a formatted coordinate is a valid floating-point number")
}

/// Rejects records whose size or enhanced stereo V2000 cannot hold. It needs
/// only counts, so a caller can test a source before preparing a record.
pub(super) fn check_capacity(
    atoms: usize,
    bonds: usize,
    has_stereo_groups: bool,
) -> Result<(), FormatError> {
    if has_stereo_groups {
        return Err(
            MOLFILE_WRITE.unsupported("V2000 cannot hold stereo groups. Write V3000 instead.")
        );
    }
    if atoms > V2000_MAX_ATOMS || bonds > V2000_MAX_BONDS {
        return Err(MOLFILE_WRITE.unsupported(format!(
            "The molecule has {atoms} atoms and {bonds} bonds. V2000 holds at most 999 of each."
        )));
    }
    Ok(())
}

pub(super) fn render(record: &MolfileRecord<'_>, title: &str) -> Result<String, FormatError> {
    check_capacity(
        record.atoms.len(),
        record.bonds.len(),
        !record.stereo_groups.is_empty(),
    )?;

    let mut out = String::new();
    record.push_header(&mut out, title);
    out.push_str(&format!(
        "{:>3}{:>3}  0  0{:>3}  0            999 V2000\n",
        record.atoms.len(),
        record.bonds.len(),
        u8::from(record.chiral)
    ));

    for record_atom in &record.atoms {
        let atom = record_atom.atom;
        let point = record_atom.position;
        if atom.atom_map().is_some_and(|atom_map| atom_map.get() > 999) {
            return Err(MOLFILE_WRITE.unsupported(format!(
                "The atom map {} exceeds the V2000 maximum of 999.",
                atom.atom_map().expect("atom map was checked")
            )));
        }
        if [point.x, point.y, point.z]
            .into_iter()
            .any(|coordinate| format!("{coordinate:.COORDINATE_DECIMALS$}").len() > 10)
        {
            return Err(MOLFILE_WRITE.unsupported(
                "A coordinate does not fit the V2000 coordinate field. Write V3000 instead.",
            ));
        }
        let valence_code = valence_code(record_atom)?;
        out.push_str(&format!(
            "{:>10.COORDINATE_DECIMALS$}{:>10.COORDINATE_DECIMALS$}{:>10.COORDINATE_DECIMALS$} {:<3}{:>2}{:>3}  0  0  0{:>3}  0  0  0{:>3}  0  0\n",
            point.x,
            point.y,
            point.z,
            atom.element().symbol(),
            0,
            v2000_charge_code(atom.formal_charge()),
            valence_code,
            atom.atom_map().map_or(0, std::num::NonZero::get)
        ));
    }

    for bond in &record.bonds {
        let order_code = bond_code(bond.order, MolfileVersion::V2000)?;
        let stereo_code = bond_stereo_code(bond, MolfileVersion::V2000)?.unwrap_or(0);
        out.push_str(&format!(
            "{:>3}{:>3}{:>3}{:>3}  0  0  0\n",
            bond.from, bond.to, order_code, stereo_code
        ));
    }

    let (mut charges, mut isotopes, mut radicals) = (Vec::new(), Vec::new(), Vec::new());
    for (serial, record_atom) in (1u64..).zip(&record.atoms) {
        let atom = record_atom.atom;
        if atom.formal_charge() != 0 {
            charges.push((serial, i32::from(atom.formal_charge())));
        }
        if let Some(isotope) = atom.isotope() {
            isotopes.push((serial, i32::from(isotope.get())));
        }
        if let Some(radical) = atom.radical() {
            let code = radical_code(radical, MolfileVersion::V2000)?;
            radicals.push((serial, i32::from(code)));
        }
    }
    push_m_record(&mut out, "CHG", &charges);
    push_m_record(&mut out, "ISO", &isotopes);
    push_m_record(&mut out, "RAD", &radicals);
    out.push_str("M  END\n");
    Ok(out)
}

fn v2000_charge_code(charge: i8) -> i8 {
    match charge {
        3 => 1,
        2 => 2,
        1 => 3,
        -1 => 5,
        -2 => 6,
        -3 => 7,
        _ => 0,
    }
}

/// The valence field: 0 when no valence is stated, 15 for a stated zero.
fn valence_code(atom: &MolfileAtom<'_>) -> Result<u8, FormatError> {
    match atom.stated_valence() {
        None => Ok(0),
        Some(0) => Ok(15),
        Some(valence @ 1..=14) => Ok(u8::try_from(valence).expect("range checked")),
        Some(valence) => Err(MOLFILE_WRITE.unsupported(format!(
            "V2000 cannot state the valence {valence} of {}.",
            atom.id
        ))),
    }
}

/// Writes `M  <code>` lines of at most eight atom-value pairs each.
fn push_m_record(out: &mut String, code: &str, pairs: &[(u64, i32)]) {
    for chunk in pairs.chunks(8) {
        out.push_str(&format!("M  {code} {:>2}", chunk.len()));
        for (atom, value) in chunk {
            out.push_str(&format!("{atom:>4}{value:>4}"));
        }
        out.push('\n');
    }
}
