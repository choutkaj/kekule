//! Reads one small-molecule input into connected components keyed by source.

use kekule::diagnostics::{FormatError, FormatStage};
use kekule::perception::Perception;
use kekule::sdf::SdfRead;
use kekule::structure::{Positions, Structure};
use kekule::topology::{AtomIndex, Topology, TopologyEditor};
use kekule::units::Length;
use kekule::{molfile, sdf, smiles};

use crate::Failure;

/// One connected molecule as a topology of its own, and the source position
/// of each of its atoms.
pub(crate) struct Component {
    pub topology: Topology,
    /// Perception of `topology`; empty until the task prepares it.
    pub perception: Perception,
    /// Source atom index, by `AtomIndex::index()`.
    pub source: Vec<usize>,
    /// Coordinates in component atom order, when the source has them.
    pub positions: Option<Positions>,
}

impl Component {
    pub(crate) fn atom(&self, atom: AtomIndex) -> usize {
        self.source[atom.index()]
    }
}

/// Every component of one input record, in topology molecule order.
pub(crate) fn read(format: &str, text: &str) -> Result<Vec<Component>, Failure> {
    match format {
        "smiles" => read_smiles(text),
        "mol" => {
            let read =
                molfile::read(text, &Default::default()).map_err(|e| Failure::new("parse", e))?;
            from_structure(&read.structure)
        }
        "sdf" => {
            let read = read_one_sdf(text).map_err(|failure| match failure {
                OneSdf::Failed(e) => Failure::new("parse", e),
                OneSdf::Records(count) => {
                    Failure::new("request", format!("expected one SDF record, found {count}"))
                }
            })?;
            from_structure(&read.molfile.structure)
        }
        other => Err(Failure::new("request", format!("unknown format {other:?}"))),
    }
}

/// Why an SDF input does not read as one record.
pub(crate) enum OneSdf {
    /// A record does not parse, or the only record does not read.
    Failed(FormatError),
    /// The input parses into this many records, not one.
    Records(usize),
}

/// The only record of an SDF input.
///
/// Every record is parsed first, so a record that does not parse fails
/// before the record count is checked, and the only record's failure to
/// read fails after it.
pub(crate) fn read_one_sdf(text: &str) -> Result<SdfRead, OneSdf> {
    let mut records = sdf::records(text.as_bytes(), &Default::default()).collect::<Vec<_>>();
    if records.len() == 1 {
        return records.pop().expect("one record").map_err(OneSdf::Failed);
    }
    let count = records.len();
    match records
        .into_iter()
        .filter_map(Result::err)
        .find(|error| error.stage() == FormatStage::Parse)
    {
        Some(error) => Err(OneSdf::Failed(error)),
        None => Err(OneSdf::Records(count)),
    }
}

/// SMILES interpretation keeps record atom order as the topology order, so a
/// topology atom index is the source atom.
fn read_smiles(text: &str) -> Result<Vec<Component>, Failure> {
    let line = text.lines().next().unwrap_or_default().trim();
    let read = smiles::read(line, &Default::default()).map_err(|e| Failure::new("parse", e))?;
    Ok(read
        .topology
        .molecules()
        .map(|molecule| {
            let (topology, map) = molecule.to_topology();
            let source = map
                .inverse_atoms()
                .iter()
                .map(|atom| {
                    atom.expect("a copied molecule's atoms have sources")
                        .index()
                })
                .collect();
            Component {
                perception: Perception::empty(&topology),
                topology,
                source,
                positions: None,
            }
        })
        .collect())
}

/// Molfile and SDF interpretation keeps source atom-block order as the
/// topology order, so a topology atom index is the source row.
fn from_structure(structure: &Structure) -> Result<Vec<Component>, Failure> {
    structure
        .topology()
        .molecules()
        .map(|molecule| {
            let (topology, map) = molecule.to_topology();
            let sources = map
                .inverse_atoms()
                .into_iter()
                .map(|atom| atom.expect("a copied molecule's atoms have sources"))
                .collect::<Vec<_>>();
            let points = sources
                .iter()
                .map(|&atom| {
                    structure
                        .position(atom)
                        .expect("atoms come from the structure topology")
                        .scaled(Length::from_nm(1.0).as_angstrom())
                })
                .collect::<Vec<_>>();
            let positions =
                Positions::from_angstrom(points).map_err(|e| Failure::new("parse", e))?;
            Ok(Component {
                perception: Perception::empty(&topology),
                topology,
                source: sources.iter().map(|a| a.index()).collect(),
                positions: Some(positions),
            })
        })
        .collect()
}
/// Components appended into one topology, and the component and component
/// atom of each of its atoms.
pub(crate) struct Combined {
    pub topology: Topology,
    /// Default perception of `topology`.
    pub perception: Perception,
    pub origins: Vec<(usize, AtomIndex)>,
}

impl Combined {
    /// The source atom index of `atom` of the combined topology.
    pub(crate) fn source(&self, components: &[Component], atom: AtomIndex) -> usize {
        let (component, local) = self.origins[atom.index()];
        components[component].atom(local)
    }
}

/// Appends `components` in order into one perceived topology; failures are
/// reported as `kind`.
pub(crate) fn combine(components: &[Component], kind: &'static str) -> Result<Combined, Failure> {
    let mut editor = TopologyEditor::new();
    let appended = components
        .iter()
        .map(|component| editor.append(&component.topology))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|e| Failure::new(kind, e))?;
    let (topology, published) = editor.finish().map_err(|e| Failure::new(kind, e))?;
    let perception = Perception::of(&topology).map_err(|e| Failure::new("perception", e))?;
    let mut origins = vec![(0, AtomIndex::new(0)); topology.atom_count()];
    for (index, (component, map)) in components.iter().zip(&appended).enumerate() {
        for local in component.topology.atom_ids() {
            let atom = map
                .atom(local)
                .and_then(|draft| published.atom(draft))
                .expect("appended atoms survive publication");
            origins[atom.index()] = (index, local);
        }
    }
    Ok(Combined {
        topology,
        perception,
        origins,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const INTERLEAVED: &str = "\n  test\n\n  3  1  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\n    4.0000    0.0000    0.0000 Na  0  0  0  0  0  0  0  0  0  0  0  0\n    1.4000    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0\n  1  3  1  0\nM  CHG  1   2   1\nM  END\n";

    #[test]
    fn molfile_components_keep_their_atom_block_rows() {
        let components = read("mol", INTERLEAVED).unwrap();
        let rows = components
            .iter()
            .map(|c| {
                let symbols = c
                    .topology
                    .atoms()
                    .map(|(id, atom)| (c.atom(id), atom.element().symbol()))
                    .collect::<Vec<_>>();
                (symbols, c.positions.as_ref().map(Positions::len))
            })
            .collect::<Vec<_>>();
        assert_eq!(
            rows,
            [
                (vec![(0, "C"), (2, "O")], Some(2)),
                (vec![(1, "Na")], Some(1)),
            ]
        );
    }
}
