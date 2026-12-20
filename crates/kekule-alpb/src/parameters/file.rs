//! The parameter file format and the ranges of its values.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use kekule::molecule::Element;
use serde::de::{self, Deserializer, MapAccess, Visitor};
use serde::Deserialize;

use super::{Globals, Set, TypeValues, FIELDS};
use crate::kernels::lebedev;
use crate::AlpbParametersError;

const FORMAT: &str = "alpb-ff/parameters";
const VERSION: u64 = 3;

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
    charge_model: String,
    provenance: Provenance,
    globals: GlobalsFile,
    #[serde(deserialize_with = "unique_types")]
    types: BTreeMap<String, TypeFile>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Provenance {
    #[serde(rename = "created")]
    _created: String,
    #[serde(rename = "method")]
    _method: String,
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
struct TypeFile {
    born_radius_nm: Option<f64>,
    descreening: Option<f64>,
    sasa_radius_nm: Option<f64>,
    surface_tension_kj_per_mol_nm2: Option<f64>,
    hbond_strength_kj_per_mol_e2: Option<f64>,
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
    for (key, value) in [("name", &file.name), ("charge_model", &file.charge_model)] {
        if value.trim().is_empty() {
            return Err(AlpbParametersError::EmptyText { key: key.into() });
        }
    }
    let globals = file.globals.check()?;
    let types = file
        .types
        .into_iter()
        .map(|(key, values)| {
            let values = values.check(&key, &globals)?;
            Ok((key, values))
        })
        .collect::<Result<_, AlpbParametersError>>()?;
    Ok(Set {
        name: file.name,
        description: file.description,
        charge_model: file.charge_model,
        sources: file.provenance.sources,
        license: None,
        globals,
        types,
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
        within("obc[1]", beta, -100.0, 2.0 * (alpha * gamma).sqrt())?;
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

impl TypeFile {
    fn check(&self, key: &str, globals: &Globals) -> Result<TypeValues, AlpbParametersError> {
        let mut parts = key.split('.');
        let element = parts.next().unwrap_or_default();
        let named =
            |part: &str| !part.is_empty() && part.bytes().all(|b| b.is_ascii_alphanumeric());
        if Element::from_symbol(element).is_none_or(|e| e.symbol() != element) || !parts.all(named)
        {
            return Err(AlpbParametersError::InvalidAtomType { key: key.into() });
        }
        let values = [
            self.born_radius_nm,
            self.descreening,
            self.sasa_radius_nm,
            self.surface_tension_kj_per_mol_nm2,
            self.hbond_strength_kj_per_mol_e2,
        ];
        let ranges = [
            (globals.born_offset + GAP, 1.0),
            (0.0, 100.0),
            (
                (globals.smoothing + GAP - globals.probe_radius).max(0.0),
                1.0,
            ),
            (-1e3, 1e3),
            (-1e4, 1e4),
        ];
        for ((field, value), (minimum, maximum)) in FIELDS.into_iter().zip(values).zip(ranges) {
            if let Some(value) = value {
                check(|| format!("types.{key}.{field}"), value, minimum, maximum)?;
            }
        }
        Ok(TypeValues(values))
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

fn invalid(error: serde_json::Error) -> AlpbParametersError {
    AlpbParametersError::Invalid {
        line: error.line(),
        column: error.column(),
        source: Arc::new(error),
    }
}

/// Reads the types, rejecting a repeated one instead of keeping the last.
fn unique_types<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<BTreeMap<String, TypeFile>, D::Error> {
    struct Types;

    impl<'de> Visitor<'de> for Types {
        type Value = BTreeMap<String, TypeFile>;

        fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str("an object of atom types")
        }

        fn visit_map<A: MapAccess<'de>>(self, mut map: A) -> Result<Self::Value, A::Error> {
            let mut types = BTreeMap::new();
            while let Some((key, values)) = map.next_entry::<String, TypeFile>()? {
                if types.contains_key(&key) {
                    return Err(de::Error::custom(format_args!("repeated type {key:?}")));
                }
                types.insert(key, values);
            }
            Ok(types)
        }
    }

    deserializer.deserialize_map(Types)
}
