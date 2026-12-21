//! The parameter file format and the ranges of its values.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use kekule::molecule::Element;
use serde::de::{self, Deserializer, MapAccess, Visitor};
use serde::Deserialize;

use super::{AlpbSetStatus, AtomValues, Globals, Set};
use crate::kernels::lebedev;
use crate::AlpbParametersError;

const FORMAT: &str = "alpb-ff/parameters";
const VERSION: u64 = 4;

/// The least that an intrinsic radius exceeds the Born offset, and a sphere
/// radius the switch's half-width, in nm: it keeps reduced radii and the
/// distances between surface points and atoms away from 0.
const GAP: f64 = 1e-3;

/// What is read first, so that another format or version fails as such.
#[derive(Deserialize)]
struct Header {
    format: String,
    version: u64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct File {
    #[serde(rename = "format")]
    _format: String,
    #[serde(rename = "version")]
    _version: u64,
    name: String,
    description: Option<String>,
    solvent: String,
    charge_model: String,
    provenance: Provenance,
    globals: GlobalsFile,
    #[serde(deserialize_with = "unique_elements")]
    elements: BTreeMap<String, ElementFile>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Provenance {
    #[serde(rename = "created")]
    _created: String,
    method: String,
    sources: Vec<String>,
    #[serde(rename = "parent")]
    _parent: Option<String>,
    #[serde(rename = "notes")]
    _notes: Option<String>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GlobalsFile {
    solvent_dielectric: f64,
    alpb_alpha: f64,
    p16_zeta: f64,
    obc: [f64; 3],
    born_scale: f64,
    born_offset_nm: f64,
    probe_radius_nm: f64,
    sasa_smoothing_nm: f64,
    lebedev_points: usize,
    #[serde(default)]
    energy_shift_kj_per_mol: f64,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ElementFile {
    born_radius_nm: f64,
    descreening: f64,
    sasa_radius_nm: f64,
    surface_tension_kj_per_mol_nm2: f64,
    hbond_strength_kj_per_mol_e2: f64,
    #[serde(rename = "source")]
    _source: Option<String>,
}

/// Reads and checks a parameter file.
pub(super) fn parse(text: &str) -> Result<Set, AlpbParametersError> {
    let header: Header = serde_json::from_str(text).map_err(invalid)?;
    if header.format != FORMAT {
        return Err(AlpbParametersError::UnsupportedFormat {
            found: header.format.into(),
        });
    }
    if header.version != VERSION {
        return Err(AlpbParametersError::UnsupportedVersion {
            found: header.version,
            supported: VERSION,
        });
    }
    let file: File = serde_json::from_str(text).map_err(invalid)?;
    for (key, value) in [
        ("name", &file.name),
        ("solvent", &file.solvent),
        ("charge_model", &file.charge_model),
    ] {
        if value.trim().is_empty() {
            return Err(AlpbParametersError::EmptyText { key: key.into() });
        }
    }
    let globals = file.globals.check()?;
    let elements = file
        .elements
        .into_iter()
        .map(|(key, values)| {
            let element = Element::from_symbol(&key)
                .filter(|element| element.symbol() == key)
                .ok_or_else(|| AlpbParametersError::InvalidElement {
                    key: key.as_str().into(),
                })?;
            Ok((element.atomic_number(), values.check(&key, &globals)?))
        })
        .collect::<Result<_, AlpbParametersError>>()?;
    let status = if file.provenance.method == "fit" {
        AlpbSetStatus::Fitted
    } else {
        AlpbSetStatus::Unfitted
    };
    Ok(Set {
        name: file.name,
        description: file.description,
        solvent: file.solvent,
        charge_model: file.charge_model,
        status,
        sources: file.provenance.sources,
        license: None,
        globals,
        elements,
    })
}

impl GlobalsFile {
    fn check(&self) -> Result<Globals, AlpbParametersError> {
        let within = |key: &str, value, minimum, maximum| {
            check(|| format!("globals.{key}"), value, minimum, maximum)
        };
        let [alpha, beta, gamma] = self.obc;
        within("obc[0]", alpha, 0.0, 100.0)?;
        within("obc[2]", gamma, 0.0, 100.0)?;
        // At most 2 sqrt(alpha gamma), so that descreening never shrinks a
        // Born radius.
        within(
            "obc[1]",
            beta,
            -100.0,
            (2.0 * (alpha * gamma).sqrt()).min(100.0),
        )?;
        positive(|| "globals.p16_zeta".to_owned(), self.p16_zeta)?;
        Ok(Globals {
            dielectric: within("solvent_dielectric", self.solvent_dielectric, 1.0, 1e4)?,
            alpha: within("alpb_alpha", self.alpb_alpha, 0.0, 10.0)?,
            zeta: within("p16_zeta", self.p16_zeta, 0.0, 100.0)?,
            obc: self.obc,
            born_scale: within("born_scale", self.born_scale, 0.1, 10.0)?,
            born_offset: within("born_offset_nm", self.born_offset_nm, 1e-4, 1.0)?,
            probe_radius: within("probe_radius_nm", self.probe_radius_nm, 0.0, 1.0)?,
            smoothing: within("sasa_smoothing_nm", self.sasa_smoothing_nm, 1e-3, 1.0)?,
            grid: lebedev::grid(self.lebedev_points).ok_or(
                AlpbParametersError::UnsupportedGrid {
                    points: self.lebedev_points,
                },
            )?,
            shift: within(
                "energy_shift_kj_per_mol",
                self.energy_shift_kj_per_mol,
                -1e4,
                1e4,
            )?,
        })
    }
}

impl ElementFile {
    fn check(&self, key: &str, globals: &Globals) -> Result<AtomValues, AlpbParametersError> {
        let name = |field: &str| format!("elements.{key}.{field}");
        positive(|| name("sasa_radius_nm"), self.sasa_radius_nm)?;
        Ok(AtomValues {
            born_radius: check(
                || name("born_radius_nm"),
                self.born_radius_nm,
                globals.born_offset + GAP,
                1.0,
            )?,
            descreening: check(|| name("descreening"), self.descreening, 0.0, 100.0)?,
            // A sphere, the probe included, must exceed the switch's
            // half-width.
            surface_radius: check(
                || name("sasa_radius_nm"),
                self.sasa_radius_nm,
                (globals.smoothing + GAP - globals.probe_radius).max(0.0),
                1.0,
            )?,
            surface_tension: check(
                || name("surface_tension_kj_per_mol_nm2"),
                self.surface_tension_kj_per_mol_nm2,
                -1e3,
                1e3,
            )?,
            hydrogen_bond: check(
                || name("hbond_strength_kj_per_mol_e2"),
                self.hbond_strength_kj_per_mol_e2,
                -1e4,
                1e4,
            )?,
        })
    }
}

/// `value`, if it lies in `[minimum, maximum]`.
fn check(
    key: impl FnOnce() -> String,
    value: f64,
    minimum: f64,
    maximum: f64,
) -> Result<f64, AlpbParametersError> {
    if (minimum..=maximum).contains(&value) {
        Ok(value)
    } else {
        Err(AlpbParametersError::OutOfRange {
            key: key().into(),
            value,
            minimum,
            maximum,
        })
    }
}

/// Nothing, if `value` exceeds 0.
fn positive(key: impl FnOnce() -> String, value: f64) -> Result<(), AlpbParametersError> {
    if value > 0.0 {
        Ok(())
    } else {
        Err(AlpbParametersError::NotPositive {
            key: key().into(),
            value,
        })
    }
}

fn invalid(error: serde_json::Error) -> AlpbParametersError {
    AlpbParametersError::Invalid {
        line: error.line(),
        column: error.column(),
        source: Arc::new(error),
    }
}

/// Reads the elements, rejecting a repeated one instead of keeping the last.
fn unique_elements<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<BTreeMap<String, ElementFile>, D::Error> {
    struct Elements;

    impl<'de> Visitor<'de> for Elements {
        type Value = BTreeMap<String, ElementFile>;

        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str("an object of elements")
        }

        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
            let mut elements = BTreeMap::new();
            while let Some((key, values)) = map.next_entry::<String, ElementFile>()? {
                if elements.contains_key(&key) {
                    return Err(de::Error::custom(format_args!("repeated element {key:?}")));
                }
                elements.insert(key, values);
            }
            Ok(elements)
        }
    }

    deserializer.deserialize_map(Elements)
}
