//! V3000 CTAB rendering of a prepared record.
use crate::molfile::MolfileVersion;
use kekule_core::diagnostics::FormatError;

use super::record::{bond_code, bond_stereo_code, radical_code};
use super::MolfileRecord;

/// CTfile lines hold at most 80 characters.
const MAX_LINE: usize = 80;
const PREFIX: &str = "M  V30 ";

pub(super) fn render(record: &MolfileRecord<'_>, title: &str) -> Result<String, FormatError> {
    let mut out = String::new();
    record.push_header(&mut out, title);
    out.push_str("  0  0  0  0  0  0            999 V3000\n");
    push_line(&mut out, "BEGIN CTAB");
    push_line(
        &mut out,
        &format!(
            "COUNTS {} {} 0 0 {}",
            record.atoms.len(),
            record.bonds.len(),
            u8::from(record.chiral)
        ),
    );
    push_line(&mut out, "BEGIN ATOM");
    for (index, record_atom) in (1u64..).zip(record.atoms.iter()) {
        let atom = record_atom.atom;
        let point = record_atom.position;
        let mut line = format!(
            "{index} {} {} {} {} {}",
            atom.element().symbol(),
            point.x,
            point.y,
            point.z,
            atom.atom_map().map_or(0, std::num::NonZero::get)
        );
        if atom.formal_charge() != 0 {
            line.push_str(&format!(" CHG={}", atom.formal_charge()));
        }
        if let Some(isotope) = atom.isotope() {
            line.push_str(&format!(" MASS={isotope}"));
        }
        if let Some(radical) = atom.radical() {
            let code = radical_code(radical, MolfileVersion::V3000)?;
            line.push_str(&format!(" RAD={code}"));
        }
        // HCOUNT is a query constraint in CTfile, not a molecular hydrogen
        // declaration, so VAL states the hydrogens without making a query atom.
        if let Some(valence) = record_atom.stated_valence() {
            // VAL=0 means unspecified, whereas -1 explicitly means zero.
            if valence == 0 {
                line.push_str(" VAL=-1");
            } else {
                line.push_str(&format!(" VAL={valence}"));
            }
        }
        push_line(&mut out, &line);
    }
    push_line(&mut out, "END ATOM");
    push_line(&mut out, "BEGIN BOND");
    for (serial, bond) in (1u64..).zip(record.bonds.iter()) {
        let order_code = bond_code(bond.order, MolfileVersion::V3000)?;
        let mut line = format!("{serial} {order_code} {} {}", bond.from, bond.to);
        if let Some(cfg) = bond_stereo_code(bond, MolfileVersion::V3000)? {
            line.push_str(&format!(" CFG={cfg}"));
        }
        push_line(&mut out, &line);
    }
    push_line(&mut out, "END BOND");
    if !record.stereo_groups.is_empty() {
        push_line(&mut out, "BEGIN COLLECTION");
        for group in &record.stereo_groups {
            let mut line = format!("{} ATOMS=({}", group.kind.name(), group.atoms.len());
            for member in &group.atoms {
                line.push_str(&format!(" {member}"));
            }
            line.push(')');
            push_line(&mut out, &line);
        }
        push_line(&mut out, "END COLLECTION");
    }
    push_line(&mut out, "END CTAB");
    out.push_str("M  END\n");
    Ok(out)
}

/// Writes one `M  V30` record, continuing it on following lines that end in
/// `-` when it exceeds the CTfile line length. Each break follows a space, so
/// no continuation starts with whitespace that readers trim; a single token
/// too long for one line is split inside.
fn push_line(out: &mut String, body: &str) {
    let room = MAX_LINE - PREFIX.len() - 1;
    let mut rest = body;
    while PREFIX.len() + rest.len() > MAX_LINE {
        // Readers strip one trailing `-` per line, so a token split inside
        // keeps any `-` of its own.
        let split = rest[..room].rfind(' ').map_or(room, |space| space + 1);
        out.push_str(PREFIX);
        out.push_str(&rest[..split]);
        out.push_str("-\n");
        rest = &rest[split..];
    }
    out.push_str(PREFIX);
    out.push_str(rest);
    out.push('\n');
}
