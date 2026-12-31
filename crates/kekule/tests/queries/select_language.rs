//! The selection language: parsing, canonical printing, errors with spans,
//! host extensions, and a conformance suite whose expectations come from
//! per-atom reference predicates independent of the evaluator.

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::sync::Arc;

use kekule::diagnostics::{AnalysisError, AnalysisErrorKind, DiagnosticKind, Format};
use kekule::math::Point3;
use kekule::molecule::Element;
use kekule::parallel::Run;
use kekule::perception::Perception;
use kekule::properties::{PropertyColumn, PropertyKey, PropertyUnit};
use kekule::select::{
    self, HostRequest, HostRole, HostTerm, HostTermError, HostTermKind, HostValue, ReferencePoints,
    SelectEvaluateOptions, SelectParseOptions, SelectionExpr, SelectionResolver,
};
use kekule::structure::{Positions, Structure};
use kekule::topology::{
    AtomIndex, AtomSelection, ChainIndex, MoleculeClass, ResidueClass, ResidueIndex, Topology,
    TopologyEditor,
};
use kekule::{mmcif, smiles};

use super::support::fixture;

fn parse(text: &str) -> SelectionExpr {
    select::parse(text, SelectParseOptions::default())
        .unwrap_or_else(|error| panic!("{text:?}: {error}"))
}

fn host_options() -> SelectParseOptions {
    SelectParseOptions {
        host_keywords: ["displayed", "selected"].map(String::from).into(),
        ..SelectParseOptions::default()
    }
}

#[test]
fn canonical_printing_normalizes_and_round_trips() {
    let cases = [
        ("elem C", "element C"),
        ("  protein   and  name CA ", "protein and name CA"),
        (
            "(protein and name CA) and chain A",
            "protein and name CA and chain A",
        ),
        ("protein or (water or ion)", "protein or water or ion"),
        ("protein and (water or ion)", "protein and (water or ion)"),
        ("not (protein or water)", "not (protein or water)"),
        ("not (protein)", "not protein"),
        ("same residue as name CA", "byres name CA"),
        ("same chain as resid 5", "bychain resid 5"),
        ("same molecule as ligand", "bymolecule ligand"),
        ("within 5 A of resname LIG", "within 5 of resname LIG"),
        ("within 5.0 Å of resname LIG", "within 5 of resname LIG"),
        ("within 0.5 nm of ligand", "within 0.5 nm of ligand"),
        (
            "within 5 of resname LIG and not water",
            "within 5 of resname LIG and not water",
        ),
        (
            "within 5 of (resname LIG and not water)",
            "within 5 of (resname LIG and not water)",
        ),
        ("resid 10 to 50", "resid 10-50"),
        ("resid 52A-60 7", "resid 52A-60 7"),
        ("charge -2 to -1", "charge -2 to -1"),
        ("charge -2--1", "charge -2 to -1"),
        ("charge = -1", "charge == -1"),
        ("bfactor>50", "bfactor > 50"),
        ("bfactor 20-50.5", "bfactor 20-50.5"),
        ("name \"C1'\" C1'", "name C1' C1'"),
        ("resname \"and\" 'x y'", "resname \"and\" \"x y\""),
        ("smarts [OH]", "smarts \"[OH]\""),
        ("property q < -0.5 e", "property q < -0.5 e"),
        ("property q '12' 12", "property q \"12\" 12"),
        ("property flag", "property flag"),
        ("property tag a-b", "property tag a-b"),
        ("property q 1-2 e", "property q 1 e to 2 e"),
        ("property q -1 to 2 e", "property q -1 e to 2 e"),
        // Text that would read back as a range or a unit stays quoted.
        ("property tag \"1-2\"", "property tag \"1-2\""),
        (
            "property tag '-1-2' \"1--2\" \"1-2e-3\"",
            "property tag \"-1-2\" \"1--2\" \"1-2e-3\"",
        ),
        ("property tag 1-2e 1e-5", "property tag 1-2e 1e-5"),
        ("property label 5 \"K\"", "property label 5 \"K\""),
        ("property label 1-2 \"Da\"", "property label 1 to 2 \"Da\""),
        (
            "property label 5 'A' \"Å\" \"kJ/mol\" \"kcal/mol\"",
            "property label 5 \"A\" \"Å\" \"kJ/mol\" \"kcal/mol\"",
        ),
        ("property label 5 K K", "property label 5 K \"K\""),
        ("property label == \"K\"", "property label == \"K\""),
        ("resclass amino_acid dna", "resclass amino_acid dna"),
        ("molclass small_molecule", "molclass small_molecule"),
        (
            "molclass water ion and water",
            "molclass water ion and water",
        ),
        ("bonded to element O", "bonded to element O"),
        ("all", "all"),
        ("none or all", "none or all"),
        ("#2-5 or $site", "#2-5 or $site"),
    ];
    for (input, canonical) in cases {
        let expression = parse(input);
        assert_eq!(expression.to_string(), canonical, "{input:?}");
        let reparsed = parse(canonical);
        assert_eq!(reparsed, expression, "{input:?}");
        assert_eq!(reparsed.to_string(), canonical, "{input:?}");
    }
    let hosted = select::parse("displayed and not selected", host_options()).unwrap();
    assert_eq!(hosted.to_string(), "displayed and not selected");
    let terms = hosted
        .host_terms()
        .iter()
        .map(|term| (term.kind(), term.text().to_owned()))
        .collect::<Vec<_>>();
    assert_eq!(
        terms,
        [
            (HostTermKind::Keyword, "displayed".to_owned()),
            (HostTermKind::Keyword, "selected".to_owned())
        ]
    );
}

#[test]
fn parse_errors_are_typed_and_located() {
    let cases: [(&str, DiagnosticKind, std::ops::Range<usize>); 12] = [
        ("protein water", DiagnosticKind::Syntax, 8..13),
        ("resname", DiagnosticKind::Syntax, 7..7),
        ("(protein", DiagnosticKind::Syntax, 0..1),
        ("protein)", DiagnosticKind::Syntax, 7..8),
        ("element Xx", DiagnosticKind::InvalidValue, 8..10),
        ("within -1 of protein", DiagnosticKind::InvalidValue, 7..9),
        ("bfactor > abc", DiagnosticKind::InvalidValue, 10..13),
        ("name < CA", DiagnosticKind::Syntax, 5..6),
        ("smarts \"C(\"", DiagnosticKind::InvalidValue, 7..11),
        ("frobnicate", DiagnosticKind::Syntax, 0..10),
        ("resname \"ALA", DiagnosticKind::Syntax, 8..12),
        ("", DiagnosticKind::Syntax, 0..0),
    ];
    for (input, kind, span) in cases {
        let error = select::parse(input, SelectParseOptions::default()).unwrap_err();
        assert_eq!(error.format(), Format::Selection, "{input:?}");
        assert_eq!(error.kind(), kind, "{input:?}: {error}");
        assert_eq!(error.span(), Some(span.clone()), "{input:?}: {error}");
        let location = error.location().expect("selection errors are located");
        assert_eq!(location.column(), Some(span.start + 1), "{input:?}");
    }
    let deep = format!("{}all", "not ".repeat(300));
    let error = select::parse(&deep, SelectParseOptions::default()).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Limit);
    assert!(select::parse(
        "all",
        SelectParseOptions {
            host_keywords: ["and"].map(String::from).into(),
            ..SelectParseOptions::default()
        }
    )
    .is_err());
    assert!(select::parse(
        "all",
        SelectParseOptions {
            host_keywords: ["two words"].map(String::from).into(),
            ..SelectParseOptions::default()
        }
    )
    .is_err());
    // Values print bare unless they are lower-case words, so a host keyword
    // with an upper-case letter or a digit could read back as a value.
    assert!(select::parse(
        "all",
        SelectParseOptions {
            host_keywords: ["Shown"].map(String::from).into(),
            ..SelectParseOptions::default()
        }
    )
    .is_err());
    assert!(select::parse(
        "all",
        SelectParseOptions {
            host_keywords: ["set2"].map(String::from).into(),
            ..SelectParseOptions::default()
        }
    )
    .is_err());
}

fn structure(name: &str) -> Structure {
    let text = std::fs::read_to_string(fixture(name)).unwrap();
    mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

/// The default perception of `structure`'s topology.
fn perception(structure: &Structure) -> Perception {
    Perception::of(structure.topology()).unwrap()
}

#[test]
fn backbone_and_sidechain_take_force_field_terminal_oxygens() {
    // Crambin's C terminus, ASN 46, under PDB, CHARMM, and GROMACS names:
    // `O` is `OT1` or `OC1`, and `OXT` is `OT2` or `OC2`.
    let text = std::fs::read_to_string(fixture("pdb/1CRN.pdb")).unwrap();
    let source = kekule::pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    let names = |o: &str, oxt: &str, expression: &str| {
        let topology = source.topology();
        let renames = topology
            .atom_ids()
            .filter_map(|atom| {
                let residue = topology.residue_of(atom)?;
                let name = match topology.author_atom_name(atom)? {
                    "O" => o,
                    "OXT" => oxt,
                    _ => return None,
                };
                (residue.author_seq_id().map(str::trim) == Some("46")).then_some((atom, name))
            })
            .collect::<Vec<_>>();
        assert_eq!(renames.len(), 2);
        let mut editor = topology.edit();
        for (atom, name) in renames {
            editor.set_author_atom_name(atom, Some(name)).unwrap();
            editor.set_label_atom_name(atom, Some(name)).unwrap();
        }
        let (edited, map) = editor.finish().unwrap();
        let structure = source.edited(edited, &map, &[]).unwrap();
        let selected = parse(expression).evaluate_structure(&structure, Default::default());
        let topology = structure.topology();
        let mut names = selected
            .unwrap()
            .indices()
            .iter()
            .map(|&atom| topology.author_atom_name(atom).unwrap().to_owned())
            .collect::<Vec<_>>();
        let count = names.len();
        names.sort();
        names.dedup();
        (count, names)
    };
    let terminus = "resid 46 and ";
    for (o, oxt) in [("O", "OXT"), ("OT1", "OT2"), ("OC1", "OC2")] {
        assert_eq!(
            names(o, oxt, &format!("{terminus}backbone")).1,
            ["C", "CA", "N", o],
            "{o} {oxt}"
        );
        assert_eq!(
            names(o, oxt, &format!("{terminus}sidechain")).1,
            ["CB", "CG", "ND2", "OD1"],
            "{o} {oxt}"
        );
        assert_eq!(names(o, oxt, "backbone").0, 4 * 46, "{o} {oxt}");
        assert_eq!(
            names(o, oxt, "sidechain").0,
            names("O", "OXT", "sidechain").0,
            "{o} {oxt}"
        );
    }
}

/// What a reference predicate may read about one atom.
struct Atom<'a> {
    topology: &'a Topology,
    perception: &'a Perception,
    atom: AtomIndex,
    structure: &'a Structure,
    /// Each molecule's unique-molecule class, by molecule position.
    classes: Arc<[usize]>,
}

/// The reference atoms of a structure, in atom order.
fn reference_atoms<'a>(structure: &'a Structure, perception: &'a Perception) -> Vec<Atom<'a>> {
    let topology = structure.topology();
    let unique = topology.unique_molecules();
    let classes = (0..topology.molecule_count())
        .map(|molecule| unique.class_of(molecule).unwrap())
        .collect::<Arc<[usize]>>();
    topology
        .atom_ids()
        .map(|atom| Atom {
            topology,
            perception,
            atom,
            structure,
            classes: Arc::clone(&classes),
        })
        .collect()
}

impl Atom<'_> {
    fn data(&self) -> &kekule::molecule::Atom {
        self.topology.atom(self.atom).unwrap()
    }

    fn element(&self) -> Element {
        self.data().element()
    }

    fn name(&self) -> Option<&str> {
        self.topology
            .author_atom_name(self.atom)
            .or(self.topology.label_atom_name(self.atom))
    }

    fn resname(&self) -> Option<&str> {
        self.topology
            .residue_of(self.atom)
            .map(|residue| residue.name())
    }

    fn resid(&self) -> Option<(i64, Option<String>)> {
        let residue = self.topology.residue_of(self.atom)?;
        match residue.author_seq_id() {
            Some(text) => text
                .trim()
                .parse()
                .ok()
                .map(|number| (number, residue.insertion_code().map(str::to_owned))),
            None => residue
                .label_seq_id()
                .map(|number| (i64::from(number), None)),
        }
    }

    fn chain(&self) -> Option<&str> {
        let chain = self.topology.chain_of(self.atom)?;
        Some(chain.author_id().unwrap_or(chain.label_id()))
    }

    fn residue_index(&self) -> Option<ResidueIndex> {
        self.topology
            .residue_of(self.atom)
            .map(|residue| residue.index())
    }

    fn chain_index(&self) -> Option<ChainIndex> {
        self.topology.chain_of(self.atom).map(|chain| chain.index())
    }

    fn class(&self) -> MoleculeClass {
        self.topology.molecule_of(self.atom).unwrap().class()
    }

    fn residue_class(&self) -> Option<ResidueClass> {
        self.topology
            .residue_of(self.atom)
            .map(|residue| residue.class())
    }

    fn is_aromatic(&self) -> Option<bool> {
        self.perception.atom_is_aromatic(self.atom)
    }

    fn b_factor(&self) -> Option<f64> {
        self.structure
            .b_factor(self.atom)
            .map(|value| value.as_angstrom2())
    }

    fn position(&self) -> Point3 {
        self.structure.positions().values()[self.atom.index()]
    }

    fn index(&self) -> usize {
        self.atom.index()
    }

    fn charge(&self) -> i64 {
        i64::from(self.data().formal_charge())
    }

    fn isotope(&self) -> Option<u16> {
        self.data().isotope().map(|number| number.get())
    }

    fn label_name(&self) -> Option<&str> {
        self.topology.label_atom_name(self.atom)
    }

    fn label_resid(&self) -> Option<i64> {
        self.topology
            .residue_of(self.atom)?
            .label_seq_id()
            .map(i64::from)
    }

    fn label_chain(&self) -> Option<&str> {
        Some(self.topology.chain_of(self.atom)?.label_id())
    }

    fn occupancy(&self) -> Option<f64> {
        self.structure.occupancy(self.atom)
    }

    /// The position of the atom's molecule, which `molecule` selects.
    fn molecule(&self) -> i64 {
        let molecule = self.topology.molecule_of(self.atom).unwrap().index();
        i64::try_from(molecule).unwrap()
    }

    /// The unique-molecule class of the atom's molecule, which
    /// `unique_molecule` selects.
    fn unique_molecule(&self) -> i64 {
        let molecule = self.topology.molecule_of(self.atom).unwrap().index();
        i64::try_from(self.classes[molecule]).unwrap()
    }

    fn neighbor_indices(&self) -> impl Iterator<Item = usize> + '_ {
        self.topology
            .neighbors(self.atom)
            .unwrap()
            .map(|neighbor| neighbor.index())
    }

    fn neighbors(&self) -> impl Iterator<Item = Element> + '_ {
        self.topology
            .neighbors(self.atom)
            .unwrap()
            .map(|neighbor| self.topology.atom(neighbor).unwrap().element())
    }

    fn is_nucleic_backbone(&self) -> bool {
        matches!(self.class(), MoleculeClass::Dna | MoleculeClass::Rna)
            && matches!(
                self.residue_class(),
                Some(ResidueClass::DnaNucleotide | ResidueClass::RnaNucleotide)
            )
            && matches!(
                self.name(),
                Some(
                    "P" | "OP1"
                        | "OP2"
                        | "OP3"
                        | "O1P"
                        | "O2P"
                        | "O5'"
                        | "C5'"
                        | "C4'"
                        | "C3'"
                        | "O3'"
                )
            )
    }

    fn is_protein_backbone(&self) -> bool {
        self.class() == MoleculeClass::Protein
            && self.residue_class() == Some(ResidueClass::AminoAcid)
            && matches!(self.name(), Some("N" | "CA" | "C" | "O" | "OT1" | "OC1"))
    }

    /// Whether the atom is backbone or a C terminus's `OXT`, under any name.
    fn is_protein_main_chain(&self) -> bool {
        self.is_protein_backbone() || matches!(self.name(), Some("OXT" | "OT2" | "OC2"))
    }
}

/// A reference predicate: the expected membership of every atom.
type Predicate = Box<dyn Fn(&[Atom<'_>]) -> Vec<bool>>;

/// Atoms within `cutoff` ångströms of any atom satisfying `of`, by brute
/// force over every pair.
fn near(all: &[Atom<'_>], cutoff: f64, of: impl Fn(&Atom<'_>) -> bool) -> Vec<bool> {
    let cutoff = cutoff / 10.0;
    let references = all
        .iter()
        .filter(|atom| of(atom))
        .map(Atom::position)
        .collect::<Vec<_>>();
    all.iter()
        .map(|atom| {
            let here = atom.position();
            references.iter().any(|there| {
                let (x, y, z) = (here.x - there.x, here.y - there.y, here.z - there.z);
                (x * x + y * y + z * z).sqrt() <= cutoff
            })
        })
        .collect()
}

/// Every atom that shares the key of an atom satisfying `of`; atoms without
/// a key take their own membership.
fn same<K: Ord>(
    all: &[Atom<'_>],
    key: impl Fn(&Atom<'_>) -> Option<K>,
    of: impl Fn(&Atom<'_>) -> bool,
) -> Vec<bool> {
    let keys = all
        .iter()
        .filter(|atom| of(atom))
        .filter_map(&key)
        .collect::<std::collections::BTreeSet<_>>();
    all.iter()
        .map(|atom| key(atom).map_or_else(|| of(atom), |key| keys.contains(&key)))
        .collect()
}

/// Whether each atom lies on a cycle of the bond graph: two of its
/// neighbors stay connected without it.
fn on_cycle(all: &[Atom<'_>]) -> Vec<bool> {
    let neighbors = |index: usize| all[index].neighbor_indices().collect::<Vec<_>>();
    (0..all.len())
        .map(|center| {
            let around = neighbors(center);
            around.iter().enumerate().any(|(position, &start)| {
                let mut seen = vec![false; all.len()];
                seen[center] = true;
                seen[start] = true;
                let mut stack = vec![start];
                while let Some(atom) = stack.pop() {
                    for next in neighbors(atom) {
                        if !seen[next] {
                            seen[next] = true;
                            stack.push(next);
                        }
                    }
                }
                around[position + 1..].iter().any(|&other| seen[other])
            })
        })
        .collect()
}

/// The atom properties the conformance suite gives SAM, by dense index.
mod sam {
    pub(super) fn mass(index: usize) -> f64 {
        1.0 + index as f64
    }

    pub(super) fn time(index: usize) -> f64 {
        0.25 * index as f64
    }

    pub(super) fn energy(index: usize) -> f64 {
        4.184 * index as f64
    }

    pub(super) fn angle(index: usize) -> f64 {
        7.5 * index as f64
    }

    pub(super) fn temperature(index: usize) -> f64 {
        280.0 + index as f64
    }

    pub(super) fn flag(index: usize) -> Option<bool> {
        (!index.is_multiple_of(5)).then_some(index.is_multiple_of(2))
    }

    /// In nanometres.
    pub(super) fn radius(index: usize) -> f64 {
        0.01 * index as f64
    }

    pub(super) fn id(index: usize) -> i64 {
        10 * index as i64
    }
}

/// SAM from the dictionary's ideal coordinates, with atom
/// properties of every unit dimension the language names.
fn sam_structure() -> Structure {
    sam_with("")
}

/// SAM with 15N at its first atom, 13C at its second, and 2H at its
/// 28th, its first hydrogen.
fn labelled_sam() -> Structure {
    sam_with("M  ISO  3   1  15   2  13  28   2\n")
}

/// SAM as [`sam_structure`] describes, with `records` added to its V2000
/// property block.
fn sam_with(records: &str) -> Structure {
    let text = std::fs::read_to_string(fixture("placement/ccd-ideal.sdf")).unwrap();
    let start = text.find("\nSAM\n").unwrap() + 1;
    let end = start + text[start..].find("M  END").unwrap();
    let text = format!("{}{records}{}", &text[..end], &text[end..]);
    let mut structure = kekule::sdf::records(text.as_bytes(), &Default::default())
        .map(Result::unwrap)
        .find(|record| record.molfile.title == "SAM")
        .unwrap()
        .molfile
        .structure;
    let count = structure.topology().atom_count();
    let charges = structure
        .topology()
        .atoms()
        .map(|(_, atom)| Some(f64::from(atom.formal_charge())))
        .collect();
    let labels = structure
        .topology()
        .atoms()
        .map(|(_, atom)| {
            let element = atom.element();
            (element != Element::H).then(|| element.symbol().to_owned())
        })
        .collect();
    let real = |unit, value: fn(usize) -> f64| PropertyColumn::Real {
        unit,
        values: (0..count).map(|index| Some(value(index))).collect(),
    };
    let columns = [
        (
            "q",
            PropertyColumn::Real {
                unit: PropertyUnit::ElementaryCharge,
                values: charges,
            },
        ),
        ("mass", real(PropertyUnit::Dalton, sam::mass)),
        ("radius", real(PropertyUnit::Nanometer, sam::radius)),
        ("t", real(PropertyUnit::Picosecond, sam::time)),
        ("energy", real(PropertyUnit::KilojoulePerMole, sam::energy)),
        ("angle", real(PropertyUnit::Degree, sam::angle)),
        ("temperature", real(PropertyUnit::Kelvin, sam::temperature)),
        ("label", PropertyColumn::String(labels)),
        (
            "flag",
            PropertyColumn::Bool((0..count).map(sam::flag).collect()),
        ),
        (
            "id",
            PropertyColumn::Int((0..count).map(|index| Some(sam::id(index))).collect()),
        ),
    ];
    let mut properties = structure.topology_properties_mut();
    let mut atoms = properties.atoms_mut();
    for (name, column) in columns {
        atoms
            .insert(PropertyKey::new(name).unwrap(), column)
            .unwrap();
    }
    structure
}

/// The conformance cases: an expression and its reference predicate.
fn cases() -> Vec<(&'static str, &'static str, Predicate)> {
    fn each(
        structure: &'static str,
        expression: &'static str,
        predicate: impl Fn(&Atom<'_>) -> bool + 'static,
    ) -> (&'static str, &'static str, Predicate) {
        (
            structure,
            expression,
            Box::new(move |all| all.iter().map(&predicate).collect()),
        )
    }
    fn whole(
        structure: &'static str,
        expression: &'static str,
        predicate: impl Fn(&[Atom<'_>]) -> Vec<bool> + 'static,
    ) -> (&'static str, &'static str, Predicate) {
        (structure, expression, Box::new(predicate))
    }
    let ligand = |atom: &Atom<'_>| atom.resname() == Some("AP5");
    vec![
        each("1AKE", "all", |_| true),
        each("1AKE", "none", |_| false),
        each("1AKE", "protein", |atom| {
            atom.class() == MoleculeClass::Protein
        }),
        each("1AKE", "water", |atom| atom.class() == MoleculeClass::Water),
        each("1AKE", "ligand", |atom| {
            atom.class() == MoleculeClass::SmallMolecule
        }),
        each("1AKE", "not protein and not water", |atom| {
            !matches!(atom.class(), MoleculeClass::Protein | MoleculeClass::Water)
        }),
        each("1AKE", "chain B", |atom| atom.chain() == Some("B")),
        each("1AKE", "resname AP5", ligand),
        each("1AKE", "resname GLY ALA", |atom| {
            matches!(atom.resname(), Some("GLY" | "ALA"))
        }),
        each("1AKE", "resid 10-50", |atom| {
            atom.resid().is_some_and(|(number, code)| {
                (10..=50).contains(&number) && (number != 50 || code.is_none())
            })
        }),
        each("1AKE", "resid > 200 and chain A", |atom| {
            atom.resid()
                .is_some_and(|(number, code)| number > 200 || (number == 200 && code.is_some()))
                && atom.chain() == Some("A")
        }),
        each("1AKE", "name CA", |atom| atom.name() == Some("CA")),
        each("1AKE", "name CA and chain B", |atom| {
            atom.name() == Some("CA") && atom.chain() == Some("B")
        }),
        each("1AKE", "backbone", |atom| atom.is_protein_backbone()),
        each("1AKE", "sidechain", |atom| {
            atom.class() == MoleculeClass::Protein
                && atom.residue_class() == Some(ResidueClass::AminoAcid)
                && !atom.is_protein_main_chain()
                && atom.element() != Element::H
        }),
        each("1AKE", "element C N", |atom| {
            matches!(atom.element(), Element::C | Element::N)
        }),
        each("1AKE", "heavy", |atom| atom.element() != Element::H),
        each("1AKE", "bfactor > 50", |atom| {
            atom.b_factor().is_some_and(|value| value > 50.0)
        }),
        whole("1AKE", "within 5 of resname AP5", move |all| {
            near(all, 5.0, ligand)
        }),
        whole(
            "1AKE",
            "within 0.5 nm of resname AP5 and protein",
            move |all| {
                near(all, 5.0, ligand)
                    .into_iter()
                    .zip(all)
                    .map(|(near, atom)| near && atom.class() == MoleculeClass::Protein)
                    .collect()
            },
        ),
        whole(
            "1AKE",
            "byres (within 4 of resname AP5 and protein)",
            move |all| {
                let near = near(all, 4.0, ligand);
                let residues = all
                    .iter()
                    .zip(&near)
                    .filter(|(atom, near)| **near && atom.class() == MoleculeClass::Protein)
                    .filter_map(|(atom, _)| atom.residue_index())
                    .collect::<std::collections::BTreeSet<_>>();
                all.iter()
                    .map(|atom| {
                        atom.residue_index()
                            .is_some_and(|residue| residues.contains(&residue))
                    })
                    .collect()
            },
        ),
        whole("1AKE", "bonded to name CA", |all| {
            all.iter()
                .map(|atom| {
                    atom.neighbor_indices()
                        .any(|neighbor| all[neighbor].name() == Some("CA"))
                })
                .collect()
        }),
        each("1AKE", "aromatic and resname PHE", |atom| {
            atom.is_aromatic() == Some(true) && atom.resname() == Some("PHE")
        }),
        each("1AKE", "resclass amino_acid and not protein", |atom| {
            atom.residue_class() == Some(ResidueClass::AminoAcid)
                && atom.class() != MoleculeClass::Protein
        }),
        each("1AKE", "molclass water and index < 3500", |atom| {
            atom.class() == MoleculeClass::Water && atom.index() < 3500
        }),
        each("1CRN", "resname CYS and name SG", |atom| {
            atom.resname() == Some("CYS") && atom.name() == Some("SG")
        }),
        each("1CRN", "sidechain and resname THR", |atom| {
            atom.resname() == Some("THR") && !atom.is_protein_main_chain()
        }),
        each("1CRN", "bychain resid 1", |_| true),
        each("1CRN", "polar_hydrogen or hydrogen", |atom| {
            atom.element() == Element::H
        }),
        // Every keyword, alias, operator, comparison, unit, and class name.
        each("1AKE", "elem O and chain A", |atom| {
            atom.element() == Element::O && atom.chain() == Some("A")
        }),
        each("1AKE", "label_name OXT", |atom| {
            atom.label_name() == Some("OXT")
        }),
        each("1AKE", "label_resid 1-3 and label_chain A", |atom| {
            atom.label_resid()
                .is_some_and(|number| (1..=3).contains(&number))
                && atom.label_chain() == Some("A")
        }),
        each("1AKE", "label_chain C D", |atom| {
            matches!(atom.label_chain(), Some("C" | "D"))
        }),
        each("1AKE", "resid 10 to 12 and name \"CA\"", |atom| {
            atom.resid().is_some_and(|(number, code)| {
                (10..=12).contains(&number) && (number != 12 || code.is_none())
            }) && atom.name() == Some("CA")
        }),
        each("1AKE", "resname 'AP5' and name C1F", |atom| {
            atom.resname() == Some("AP5") && atom.name() == Some("C1F")
        }),
        each("1AKE", "occupancy < 1", |atom| {
            atom.occupancy().is_some_and(|value| value < 1.0)
        }),
        each("1AKE", "occupancy >= 1 and resid 1", |atom| {
            atom.occupancy().is_some_and(|value| value >= 1.0) && atom.resid() == Some((1, None))
        }),
        each("1AKE", "bfactor <= 10", |atom| {
            atom.b_factor().is_some_and(|value| value <= 10.0)
        }),
        each("1AKE", "index >= 3800 or index <= 2", |atom| {
            atom.index() >= 3800 || atom.index() <= 2
        }),
        each("1AKE", "molecule 0 2", |atom| {
            matches!(atom.molecule(), 0 | 2)
        }),
        each("1AKE", "unique_molecule 1", |atom| {
            atom.unique_molecule() == 1
        }),
        each("1AKE", "molclass protein small_molecule", |atom| {
            matches!(
                atom.class(),
                MoleculeClass::Protein | MoleculeClass::SmallMolecule
            )
        }),
        whole("1AKE", "bymolecule (index 0)", |all| {
            same(all, |atom| Some(atom.molecule()), |atom| atom.index() == 0)
        }),
        whole("1AKE", "same molecule as resname AP5", |all| {
            same(
                all,
                |atom| Some(atom.molecule()),
                |atom| atom.resname() == Some("AP5"),
            )
        }),
        whole("1AKE", "same chain as (resname AP5 and chain A)", |all| {
            same(
                all,
                |atom| atom.chain_index(),
                |atom| atom.resname() == Some("AP5") && atom.chain() == Some("A"),
            )
        }),
        whole("1CRN", "same residue as name SG", |all| {
            same(
                all,
                |atom| atom.residue_index(),
                |atom| atom.name() == Some("SG"),
            )
        }),
        whole("1CRN", "byres (bonded to name SG)", |all| {
            let bonded = all
                .iter()
                .map(|atom| {
                    atom.neighbor_indices()
                        .any(|neighbor| all[neighbor].name() == Some("SG"))
                })
                .collect::<Vec<_>>();
            same(
                all,
                |atom| atom.residue_index(),
                |atom| bonded[atom.index()],
            )
        }),
        each("1EHZ", "nucleic", |atom| {
            matches!(atom.class(), MoleculeClass::Dna | MoleculeClass::Rna)
        }),
        each("1EHZ", "ion", |atom| atom.class() == MoleculeClass::Ion),
        each("1EHZ", "backbone", |atom| atom.is_nucleic_backbone()),
        each("1EHZ", "name O5' \"O3'\" and resid 1-2", |atom| {
            matches!(atom.name(), Some("O5'" | "O3'"))
                && atom.resid().is_some_and(|(number, code)| {
                    (1..=2).contains(&number) && (number != 2 || code.is_none())
                })
        }),
        each("1EHZ", "nucleic and not resclass rna", |atom| {
            matches!(atom.class(), MoleculeClass::Dna | MoleculeClass::Rna)
                && atom.residue_class() != Some(ResidueClass::RnaNucleotide)
        }),
        each("1K1H", "resclass dna carbohydrate", |atom| {
            matches!(
                atom.residue_class(),
                Some(ResidueClass::DnaNucleotide | ResidueClass::Carbohydrate)
            )
        }),
        each("1EHZ", "resclass water ion other", |atom| {
            matches!(
                atom.residue_class(),
                Some(ResidueClass::Water | ResidueClass::Ion | ResidueClass::Other)
            )
        }),
        each("1EHZ", "molclass rna ion", |atom| {
            matches!(atom.class(), MoleculeClass::Rna | MoleculeClass::Ion)
        }),
        each("1K1H", "molclass dna carbohydrate other", |atom| {
            matches!(
                atom.class(),
                MoleculeClass::Dna | MoleculeClass::Carbohydrate | MoleculeClass::Other
            )
        }),
        each("1K1H", "backbone and resid 1-2", |atom| {
            atom.is_nucleic_backbone()
                && atom.resid().is_some_and(|(number, code)| {
                    (1..=2).contains(&number) && (number != 2 || code.is_none())
                })
        }),
        each("1K1H", "nucleic and not molclass rna", |atom| {
            atom.class() == MoleculeClass::Dna
        }),
        each("SAM", "all", |_| true),
        each("SAM", "hydrogen", |atom| atom.element() == Element::H),
        each("SAM", "polar_hydrogen", |atom| {
            atom.element() == Element::H
                && atom
                    .neighbors()
                    .any(|element| matches!(element, Element::N | Element::O | Element::S))
        }),
        each("SAM", "aromatic", |atom| atom.is_aromatic() == Some(true)),
        whole("SAM", "ring", on_cycle),
        whole("SAM", "ring and not aromatic", |all| {
            on_cycle(all)
                .into_iter()
                .zip(all)
                .map(|(ring, atom)| ring && atom.is_aromatic() != Some(true))
                .collect()
        }),
        each("SAM", "smarts \"[OX2H]\"", |atom| {
            atom.element() == Element::O
                && atom.neighbors().count() == 2
                && atom
                    .neighbors()
                    .filter(|&element| element == Element::H)
                    .count()
                    == 1
        }),
        each("SAM", "bonded to element S", |atom| {
            atom.neighbors().any(|element| element == Element::S)
        }),
        each("SAM", "charge = -1", |atom| atom.charge() == -1),
        each("SAM", "charge == 1", |atom| atom.charge() == 1),
        each("SAM", "charge != 0", |atom| atom.charge() != 0),
        each("SAM", "charge > 0 or charge < 0", |atom| atom.charge() != 0),
        each("SAM", "charge -2--1", |atom| {
            (-2..=-1).contains(&atom.charge())
        }),
        each("SAM", "charge -1 to 0 and element O", |atom| {
            (-1..=0).contains(&atom.charge()) && atom.element() == Element::O
        }),
        each("SAM", "isotope 13", |_| false),
        each("SAM", "not isotope 1-300", |_| true),
        whole("SAM", "within 1.9 of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 1.9 A of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 1.9 Å of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 1.9 angstrom of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 0.19 nm of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 190 pm of element S", |all| {
            near(all, 1.9, |atom| atom.element() == Element::S)
        }),
        whole("SAM", "within 3.6 bohr of element S", |all| {
            near(all, 3.6 * 0.529_177_210_903, |atom| {
                atom.element() == Element::S
            })
        }),
        each("SAM", "property q < -0.5 e", |atom| atom.charge() == -1),
        each("SAM", "property q == 1", |atom| atom.charge() == 1),
        each("SAM", "property mass >= 20 Da", |atom| {
            sam::mass(atom.index()) >= 20.0
        }),
        each("SAM", "property t < 2100 fs", |atom| {
            sam::time(atom.index()) < 2.1
        }),
        each("SAM", "property t 1 ps to 2 ps", |atom| {
            (1.0..=2.0).contains(&sam::time(atom.index()))
        }),
        each("SAM", "property energy < 10.5 kcal/mol", |atom| {
            sam::energy(atom.index()) < 10.5 * 4.184
        }),
        each("SAM", "property energy > 50 kJ/mol", |atom| {
            sam::energy(atom.index()) > 50.0
        }),
        each("SAM", "property angle >= 1.5 rad", |atom| {
            sam::angle(atom.index()) >= 1.5_f64.to_degrees()
        }),
        each("SAM", "property angle < 45.5 deg", |atom| {
            sam::angle(atom.index()) < 45.5
        }),
        each("SAM", "property temperature > 300.5 K", |atom| {
            sam::temperature(atom.index()) > 300.5
        }),
        each("SAM", "property label N S", |atom| {
            matches!(atom.element(), Element::N | Element::S)
        }),
        each("SAM", "property flag", |atom| {
            sam::flag(atom.index()) == Some(true)
        }),
        each("SAM", "property flag false", |atom| {
            sam::flag(atom.index()) == Some(false)
        }),
        each("SAM", "property id 30-60 100", |atom| {
            let id = sam::id(atom.index());
            (30..=60).contains(&id) || id == 100
        }),
        each("SAM", "property id != 30 and property id <= 50", |atom| {
            let id = sam::id(atom.index());
            id != 30 && id <= 50
        }),
        each("SAM-labelled", "isotope 13 15", |atom| {
            matches!(atom.isotope(), Some(13 | 15))
        }),
        each("SAM-labelled", "isotope > 2", |atom| {
            atom.isotope().is_some_and(|number| number > 2)
        }),
        each("SAM-labelled", "hydrogen and isotope 2", |atom| {
            atom.element() == Element::H && atom.isotope() == Some(2)
        }),
        each("SAM-labelled", "not isotope 1-14", |atom| {
            !atom
                .isotope()
                .is_some_and(|number| (1..=14).contains(&number))
        }),
        each("SAM", "property radius < 1.55 A", |atom| {
            sam::radius(atom.index()) < 0.155
        }),
        each("SAM", "property radius >= 2.05 Å", |atom| {
            sam::radius(atom.index()) >= 0.205
        }),
        each(
            "SAM",
            "property radius 1.05 angstrom to 2.05 angstrom",
            |atom| (0.105..=0.205).contains(&sam::radius(atom.index())),
        ),
        each("SAM", "property radius > 0.305 nm", |atom| {
            sam::radius(atom.index()) > 0.305
        }),
        each("SAM", "property radius <= 125 pm", |atom| {
            sam::radius(atom.index()) <= 0.125
        }),
        each("SAM", "property radius < 3.05 bohr", |atom| {
            sam::radius(atom.index()) < 3.05 * 0.052_917_721_090_3
        }),
    ]
}

fn ranges(indices: &[usize]) -> String {
    let mut text = String::new();
    let mut iter = indices.iter().copied().peekable();
    while let Some(start) = iter.next() {
        let mut end = start;
        while iter.peek() == Some(&(end + 1)) {
            end += 1;
            iter.next();
        }
        if !text.is_empty() {
            text.push(',');
        }
        if start == end {
            write!(text, "{start}").unwrap();
        } else {
            write!(text, "{start}-{end}").unwrap();
        }
    }
    if text.is_empty() {
        text.push('-');
    }
    text
}

#[test]
fn conformance_suite_matches_reference_predicates_and_the_committed_file() {
    let structures = [
        ("1AKE", structure("mmcif/1AKE.cif")),
        ("1CRN", structure("mmcif/1CRN.cif")),
        ("1EHZ", structure("mmcif/1EHZ.cif")),
        ("1K1H", structure("mmcif/1K1H.cif")),
        ("SAM", sam_structure()),
        ("SAM-labelled", labelled_sam()),
    ]
    .into_iter()
    .map(|(name, structure)| {
        let perception = perception(&structure);
        (name, (structure, perception))
    })
    .collect::<BTreeMap<_, _>>();
    let mut file = String::from(
        "# Selection-language conformance: structure, expression, and the expected\n\
         # dense atom indices as inclusive ranges (`-` for none). Structures are the\n\
         # perceived first models of tests/fixtures/mmcif/<structure>.cif, and SAM of\n\
         # tests/fixtures/placement/ccd-ideal.sdf with the test's atom properties.\n\
         # SAM-labelled adds 15N, 13C, and 2H at its first, second, and 28th atoms.\n\
         # Expected sets come from per-atom reference predicates, not from the\n\
         # evaluator. From 1.0 the corpus is append-only: a line never changes or\n\
         # goes. Every keyword, operator, unit, and class name has a line.\n",
    );
    for (name, expression, predicate) in cases() {
        let (structure, perception) = &structures[name];
        let atoms = reference_atoms(structure, perception);
        let expected = predicate(&atoms)
            .into_iter()
            .enumerate()
            .filter_map(|(index, member)| member.then_some(index))
            .collect::<Vec<_>>();
        let selected = parse(expression)
            .evaluate_structure(
                structure,
                SelectEvaluateOptions {
                    perception: Some(perception),
                    ..SelectEvaluateOptions::default()
                },
            )
            .unwrap_or_else(|error| panic!("{expression}: {error}"));
        let actual = selected
            .indices()
            .iter()
            .map(|index| index.index())
            .collect::<Vec<_>>();
        assert_eq!(actual, expected, "{name}: {expression}");
        writeln!(file, "{name}\t{expression}\t{}", ranges(&expected)).unwrap();
    }
    let path = fixture("select/conformance.txt");
    let committed = std::fs::read_to_string(&path)
        .unwrap()
        .replace("\r\n", "\n");
    if std::env::var_os("KEKULE_BLESS").is_some() {
        // From 1.0 blessing only appends lines: the meaning of existing ones is
        // frozen. Before 1.0 a language change rewrites the lines it changes.
        if env!("CARGO_PKG_VERSION_MAJOR") != "0" {
            let cases = |text: &str| {
                text.lines()
                    .filter(|line| !line.starts_with('#'))
                    .map(str::to_owned)
                    .collect::<Vec<_>>()
            };
            let (old, new) = (cases(&committed), cases(&file));
            assert!(
                new.starts_with(&old),
                "From 1.0 the selection corpus is append-only. Change no line, and add new ones last."
            );
        }
        std::fs::write(&path, &file).unwrap();
        return;
    }
    assert_eq!(
        committed, file,
        "rerun with KEKULE_BLESS=1 after adding cases"
    );
}

#[test]
fn expansion_terms_select_what_atom_selection_expansions_select() {
    let structure = structure("mmcif/1AKE.cif");
    let topology = structure.shared_topology();
    let evaluate = |text: &str| {
        parse(text)
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .unwrap_or_else(|error| panic!("{text:?}: {error}"))
    };
    for inner in [
        "resname AP5",
        "name CA and resid 10",
        "water and index < 3500",
        "chain B and resid 1",
        "none",
    ] {
        let atoms = evaluate(inner);
        let expansions = [
            ("byres", atoms.expand_to_residues()),
            ("bychain", atoms.expand_to_chains()),
            ("bymolecule", atoms.expand_to_molecules()),
        ];
        for (term, expanded) in expansions {
            let text = format!("{term} ({inner})");
            assert_eq!(evaluate(&text), expanded, "{text}");
        }
    }
}

#[test]
fn topology_evaluation_reports_terms_that_need_more() {
    let structure = structure("mmcif/1CRN.cif");
    let topology = structure.shared_topology();
    let error = parse("protein and within 5 of name SG")
        .evaluate(topology.clone(), SelectEvaluateOptions::default())
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::RequiresStructure { .. }
    ));
    assert_eq!(error.span(), Some(12..31));
    assert!(matches!(
        parse("bfactor > 10")
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::RequiresStructure { .. })
    ));
    let unperceived = smiles::read("c1ccccc1O", &Default::default())
        .unwrap()
        .topology;
    let error = parse("aromatic")
        .evaluate(unperceived.clone(), SelectEvaluateOptions::default())
        .unwrap_err();
    assert!(matches!(
        error.kind(),
        AnalysisErrorKind::MissingPerception { .. }
    ));
    assert!(matches!(
        parse("smarts \"cO\"")
            .evaluate(unperceived, SelectEvaluateOptions::default())
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::SmartsMatch { .. })
    ));
    // Topology-only terms need no structure.
    let names = parse("name SG")
        .evaluate(topology, SelectEvaluateOptions::default())
        .unwrap();
    assert_eq!(names.len(), 6);
}

#[test]
fn value_lists_select_what_any_of_their_values_selects() {
    let structure = structure("mmcif/1AKE.cif");
    let structure_perception = perception(&structure);
    let atoms = reference_atoms(&structure, &structure_perception);
    let evaluate = |text: &str| {
        parse(text)
            .evaluate_structure(
                &structure,
                SelectEvaluateOptions {
                    perception: Some(&structure_perception),
                    ..SelectEvaluateOptions::default()
                },
            )
            .unwrap_or_else(|error| panic!("{text}: {error}"))
            .indices()
            .iter()
            .map(|index| index.index())
            .collect::<Vec<_>>()
    };
    let expected = |member: &dyn Fn(usize, &Atom<'_>) -> bool| {
        atoms
            .iter()
            .enumerate()
            .filter_map(|(index, atom)| member(index, atom).then_some(index))
            .collect::<Vec<_>>()
    };
    let within = |value: i64, ranges: &[(i64, i64)]| {
        ranges
            .iter()
            .any(|&(low, high)| low <= value && value <= high)
    };
    let list = |ranges: &[(i64, i64)]| {
        ranges
            .iter()
            .map(|&(low, high)| {
                if low == high {
                    low.to_string()
                } else {
                    format!("{low}-{high}")
                }
            })
            .collect::<Vec<_>>()
            .join(" ")
    };
    // Overlapping, repeated, reversed, and out-of-range values.
    let index = [
        (900, 1000),
        (950, 1100),
        (5, 5),
        (3, 3),
        (5, 5),
        (2000, 1990),
        (63, 64),
        (3300, 99_999),
    ];
    let selected = evaluate(&format!("index {}", list(&index)));
    assert_eq!(selected, expected(&|dense, _| within(dense as i64, &index)));
    assert!(!selected.is_empty());
    let resid = [(10, 20), (15, 30), (5, 5), (120, 118), (200, 9999), (2, 2)];
    assert_eq!(
        evaluate(&format!("resid {}", list(&resid))),
        expected(&|_, atom| atom
            .resid()
            .is_some_and(|(number, code)| code.is_none() && within(number, &resid)))
    );
    assert_eq!(
        evaluate("name CA C N CA OXT"),
        expected(&|_, atom| matches!(atom.name(), Some("CA" | "C" | "N" | "OXT")))
    );
    assert_eq!(
        evaluate("resname LYS ALA GLY ALA"),
        expected(&|_, atom| matches!(atom.resname(), Some("LYS" | "ALA" | "GLY")))
    );
}

#[test]
fn boolean_terms_skip_nothing_that_could_fail() {
    let structure = structure("mmcif/1CRN.cif");
    let topology = structure.shared_topology();
    let on_topology =
        |text: &str| parse(text).evaluate(topology.clone(), SelectEvaluateOptions::default());
    // Terms that need a structure still fail once the result is settled.
    for text in [
        "none and bfactor > 10",
        "none and within 5 of water",
        "all or occupancy < 1",
        "all or within 5 of water",
    ] {
        assert!(
            matches!(
                on_topology(text).map_err(|error| error.kind().clone()),
                Err(AnalysisErrorKind::RequiresStructure { .. })
            ),
            "{text}"
        );
    }
    let unperceived = smiles::read("c1ccccc1O", &Default::default())
        .unwrap()
        .topology;
    assert!(matches!(
        parse("none and aromatic")
            .evaluate(unperceived.clone(), SelectEvaluateOptions::default())
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::MissingPerception { .. })
    ));
    assert!(matches!(
        parse("all or property charge > 0")
            .evaluate(unperceived, SelectEvaluateOptions::default())
            .map_err(|error| error.kind().clone()),
        Err(AnalysisErrorKind::UnknownProperty { .. })
    ));
    // Results stay those of every operand.
    let count = |text: &str| on_topology(text).unwrap().len();
    let atoms = topology.atom_count();
    assert_eq!(count("name SG and none and index 1-10"), 0);
    assert_eq!(count("none and not (resid 3 or bonded to name SG)"), 0);
    assert_eq!(count("index 5 or all or byres (name SG)"), atoms);
    assert_eq!(count("all or (resname CYS and name SG)"), atoms);
    assert_eq!(count("name SG and (name CB or index 0-10000)"), 6);
}

#[test]
fn chemistry_terms_read_supplied_perception() {
    let topology = Arc::new(
        smiles::read("c1ccccc1CC(=O)[OH].[Na+]", &Default::default())
            .unwrap()
            .topology,
    );
    let perception = Perception::of(&topology).unwrap();
    let count = |text: &str| {
        parse(text)
            .evaluate(
                topology.clone(),
                SelectEvaluateOptions {
                    perception: Some(&perception),
                    ..SelectEvaluateOptions::default()
                },
            )
            .unwrap()
            .len()
    };
    assert_eq!(count("aromatic"), 6);
    assert_eq!(count("ring"), 6);
    assert_eq!(count("smarts \"[OX2H]\""), 1);
    assert_eq!(count("smarts \"C(=O)O\""), 3);
    assert_eq!(count("ion"), 1);
    assert_eq!(count("charge > 0"), 1);
    assert_eq!(count("element na"), 1);
    assert_eq!(count("not aromatic and heavy"), 5);
}

#[test]
fn hydrogen_terms_distinguish_polar_hydrogens() {
    let topology = Arc::new(
        smiles::read("[H]OC([H])([H])N([H])[H]", &Default::default())
            .unwrap()
            .topology,
    );
    let count = |text: &str| {
        parse(text)
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .unwrap()
            .len()
    };
    assert_eq!(count("hydrogen"), 5);
    assert_eq!(count("polar_hydrogen"), 3);
    assert_eq!(count("heavy"), 3);
    assert_eq!(count("bonded to element O"), 2);
    // The selection and the topology agree on which hydrogens are polar.
    let selected = parse("polar_hydrogen")
        .evaluate(topology.clone(), SelectEvaluateOptions::default())
        .unwrap();
    let polar = topology
        .atom_ids()
        .filter(|&atom| topology.is_polar_hydrogen(atom))
        .collect::<Vec<_>>();
    assert_eq!(polar.len(), 3);
    assert_eq!(selected.indices(), polar.as_slice());
}

#[test]
fn polar_hydrogen_takes_thiol_hydrogens() {
    let topology = Arc::new(
        smiles::read("[H]SC([H])([H])[H]", &Default::default())
            .unwrap()
            .topology,
    );
    let select = |text: &str| {
        parse(text)
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .unwrap()
            .len()
    };
    assert_eq!(select("hydrogen"), 4);
    assert_eq!(select("polar_hydrogen"), 1);
    assert_eq!(select("polar_hydrogen and bonded to element S"), 1);
    assert_eq!(select("polar_hydrogen and bonded to element C"), 0);
}

#[test]
fn properties_compare_in_their_units_and_scopes() {
    let mut topology = smiles::read("CCO", &Default::default()).unwrap().topology;
    let key = |name: &str| PropertyKey::new(name).unwrap();
    {
        let mut properties = topology.properties_mut();
        let mut atoms = properties.atoms_mut();
        atoms
            .insert(
                key("q"),
                PropertyColumn::Real {
                    unit: PropertyUnit::ElementaryCharge,
                    values: vec![Some(-0.2), Some(0.1), Some(-0.6)],
                },
            )
            .unwrap();
        atoms
            .insert(
                key("radius"),
                PropertyColumn::Real {
                    unit: PropertyUnit::Nanometer,
                    values: vec![Some(0.17), None, Some(0.15)],
                },
            )
            .unwrap();
        atoms
            .insert(
                key("tag"),
                PropertyColumn::String(vec![Some("x".into()), None, Some("y".into())]),
            )
            .unwrap();
        atoms
            .insert(
                key("flag"),
                PropertyColumn::Bool(vec![Some(true), Some(false), None]),
            )
            .unwrap();
        atoms
            .insert(
                key("id"),
                PropertyColumn::Int(vec![
                    Some(9_007_199_254_740_992),
                    Some(9_007_199_254_740_993),
                    Some(-3),
                ]),
            )
            .unwrap();
    }
    let indices = |text: &str| {
        parse(text)
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .unwrap_or_else(|error| panic!("{text}: {error}"))
            .indices()
            .iter()
            .map(|index| index.index())
            .collect::<Vec<_>>()
    };
    assert_eq!(indices("property q < 0"), [0, 2]);
    assert_eq!(indices("property q < -0.5 e"), [2]);
    assert_eq!(indices("property radius > 1.6 A"), [0]);
    assert_eq!(indices("property radius 0.15"), [2]);
    assert_eq!(indices("property tag x"), [0]);
    assert_eq!(indices("property flag"), [0]);
    assert_eq!(indices("property flag false"), [1]);
    assert_eq!(indices("property id == 9007199254740993"), [1]);
    assert_eq!(indices("property id 9007199254740992"), [0]);
    assert_eq!(indices("property id < -2.5"), [2]);
    assert_eq!(indices("property id > 9007199254740992.5"), [1]);
    let error = |text: &str| {
        parse(text)
            .evaluate(topology.clone(), SelectEvaluateOptions::default())
            .unwrap_err()
    };
    assert!(matches!(
        error("property missing 1").kind(),
        AnalysisErrorKind::UnknownProperty { .. }
    ));
    assert!(matches!(
        error("property q > 1 nm").kind(),
        AnalysisErrorKind::PropertyType { .. }
    ));
    assert!(matches!(
        error("property tag 1 nm").kind(),
        AnalysisErrorKind::PropertyType { .. }
    ));
}

struct Resolver {
    other: ReferencePoints,
}

impl SelectionResolver for Resolver {
    fn resolve(
        &self,
        term: &HostTerm<'_>,
        request: HostRequest<'_>,
    ) -> Result<HostValue, HostTermError> {
        match (term.kind(), term.text(), request.role()) {
            (HostTermKind::Named, "first", _) => Ok(HostValue::Atoms(
                AtomSelection::from_atoms(request.shared_topology(), [AtomIndex::new(0)]).unwrap(),
            )),
            (HostTermKind::Reference, "2", HostRole::Reference) => {
                Ok(HostValue::Points(self.other.clone()))
            }
            (HostTermKind::Reference, "2", HostRole::Atoms) => Ok(HostValue::Atoms(
                AtomSelection::empty(request.shared_topology()),
            )),
            (HostTermKind::Keyword, "selected", _) => Ok(HostValue::Atoms(AtomSelection::all(
                request.shared_topology(),
            ))),
            (HostTermKind::Reference, "9", _) => Ok(HostValue::Points(self.other.clone())),
            (HostTermKind::Reference, "foreign", _) => Ok(HostValue::Atoms(AtomSelection::all(
                smiles::read("C", &Default::default()).unwrap().topology,
            ))),
            _ => Err(HostTermError::new(format!("unknown {}", term.text()))),
        }
    }
}

#[test]
fn host_terms_resolve_atoms_and_points_across_objects() {
    let topology = Arc::new(smiles::read("C.C.C", &Default::default()).unwrap().topology);
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(10.0, 0.0, 0.0),
        Point3::new(20.0, 0.0, 0.0),
    ];
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let resolver = Resolver {
        other: Positions::from_angstrom(vec![Point3::new(19.0, 0.0, 0.0)])
            .unwrap()
            .into(),
    };
    let options = SelectEvaluateOptions {
        resolver: Some(&resolver),
        ..SelectEvaluateOptions::default()
    };
    let indices = |text: &str| {
        select::parse(text, host_options())
            .unwrap()
            .evaluate_structure(&structure, options)
            .unwrap_or_else(|error| panic!("{text}: {error}"))
            .indices()
            .iter()
            .map(|index| index.index())
            .collect::<Vec<_>>()
    };
    assert_eq!(indices("$first"), [0]);
    assert_eq!(indices("within 2 of #2"), [2]);
    assert_eq!(indices("#2"), Vec::<usize>::new());
    assert_eq!(indices("selected and not $first"), [1, 2]);
    assert_eq!(indices("within 11 of $first"), [0, 1]);

    let error = |text: &str, options| {
        select::parse(text, host_options())
            .unwrap()
            .evaluate_structure(&structure, options)
            .unwrap_err()
    };
    assert!(matches!(
        error("$first", SelectEvaluateOptions::default()).kind(),
        AnalysisErrorKind::NoResolver { .. }
    ));
    assert!(matches!(
        error("#9", options).kind(),
        AnalysisErrorKind::HostPoints { .. }
    ));
    assert!(matches!(
        error("#foreign", options).kind(),
        AnalysisErrorKind::HostTopologyMismatch { .. }
    ));
    let unknown = error("$nothing", options);
    assert!(matches!(unknown.kind(), AnalysisErrorKind::Host { .. }));
    assert_eq!(unknown.span(), Some(0..8));
}

/// Structures kept apart in one frame, as a viewer holds a receptor and its
/// ligand: a `within` reference evaluated on one also measures against the
/// atoms it selects in the others.
struct Scene<'a> {
    structures: &'a [Structure],
    /// Perceptions by structure position; a structure past the end, or with
    /// `None`, is evaluated without one.
    perceptions: &'a [Option<Perception>],
    /// The evaluated structure.
    current: usize,
}

impl Scene<'_> {
    /// Options evaluating on the current structure, resolving through `self`.
    fn options(&self) -> SelectEvaluateOptions<'_> {
        let options = SelectEvaluateOptions {
            resolver: Some(self),
            ..SelectEvaluateOptions::default()
        };
        match self.perceptions.get(self.current) {
            Some(Some(perception)) => SelectEvaluateOptions {
                perception: Some(perception),
                ..options
            },
            _ => options,
        }
    }

    fn select(&self, text: &str) -> Result<Vec<usize>, AnalysisError> {
        let options = self.options();
        let selection = parse(text).evaluate_structure(&self.structures[self.current], options)?;
        Ok(selection
            .indices()
            .iter()
            .map(|index| index.index())
            .collect())
    }
}

impl SelectionResolver for Scene<'_> {
    fn resolve(&self, term: &HostTerm<'_>, _: HostRequest<'_>) -> Result<HostValue, HostTermError> {
        Err(HostTermError::new(format!("unknown {}", term.text())))
    }

    fn reference_points(
        &self,
        reference: &SelectionExpr,
        request: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        let evaluated = &self.structures[self.current];
        assert_eq!(request.role(), HostRole::Reference);
        assert!(request.topology().shares_layout(evaluated.topology()));
        assert!(request
            .structure()
            .is_some_and(|view| std::ptr::eq(view.positions(), evaluated.positions())));
        let mut points = Vec::new();
        for (index, structure) in self.structures.iter().enumerate() {
            if index == self.current {
                continue;
            }
            let scene = Scene {
                structures: self.structures,
                perceptions: self.perceptions,
                current: index,
            };
            let options = scene.options();
            let atoms = reference
                .evaluate_structure(structure, options)
                .map_err(|error| {
                    HostTermError::new(format!("evaluating on structure {index} failed"))
                        .with_source(error)
                })?;
            let positions: &[Point3] = structure.positions().values();
            points.extend(atoms.indices().iter().map(|atom| positions[atom.index()]));
        }
        Positions::from_nm(points)
            .map(ReferencePoints::new)
            .map_err(|error| HostTermError::new("invalid points").with_source(error))
    }
}

/// Indices of the points within `cutoff` ångströms of any reference, by brute
/// force over every pair.
fn within_points(points: &[Point3], references: &[Point3], cutoff: f64) -> Vec<usize> {
    let cutoff = cutoff / 10.0;
    points
        .iter()
        .enumerate()
        .filter(|(_, here)| {
            references.iter().any(|there| {
                let (x, y, z) = (here.x - there.x, here.y - there.y, here.z - there.z);
                (x * x + y * y + z * z).sqrt() <= cutoff
            })
        })
        .map(|(index, _)| index)
        .collect()
}

#[test]
fn within_measures_against_structures_the_resolver_holds() {
    // 1AKE split as a docking project keeps it: receptor, ligand, and water
    // as separate structures.
    let complex = structure("mmcif/1AKE.cif");
    let part = |text: &str| {
        let atoms = parse(text)
            .evaluate_structure(&complex, SelectEvaluateOptions::default())
            .unwrap();
        (complex.subset(&atoms).unwrap(), atoms)
    };
    let (receptor, protein) = part("protein");
    let structures = [receptor, part("ligand").0, part("water").0];
    let points = |index: usize| structures[index].positions().values().to_vec();
    let on_receptor = Scene {
        structures: &structures,
        perceptions: &[],
        current: 0,
    };
    // The subset keeps the protein atoms in dense order.
    let in_complex = |text: &str| {
        parse(text)
            .evaluate_structure(&complex, SelectEvaluateOptions::default())
            .unwrap()
            .indices()
            .iter()
            .map(|index| protein.indices().binary_search(index).unwrap())
            .collect::<Vec<_>>()
    };

    // The pocket: receptor atoms within 5 Å of a ligand atom.
    let pocket = on_receptor.select("within 5 of ligand").unwrap();
    assert!(!pocket.is_empty());
    assert_eq!(pocket, within_points(&points(0), &points(1), 5.0));
    assert_eq!(pocket, in_complex("within 5 of ligand and protein"));

    // Water-mediated contacts: the nested reference reaches the resolver
    // again from the water structure, which measures against the ligand structure.
    let bridged = on_receptor
        .select("within 3.5 of (water and within 3.5 of ligand)")
        .unwrap();
    let water = points(2);
    let bridging = within_points(&water, &points(1), 3.5)
        .into_iter()
        .map(|index| water[index])
        .collect::<Vec<_>>();
    assert!(!bridging.is_empty() && !bridged.is_empty());
    assert_eq!(bridged, within_points(&points(0), &bridging, 3.5));
    assert_eq!(
        bridged,
        in_complex("within 3.5 of (water and within 3.5 of ligand) and protein")
    );

    // Without reference points, the receptor alone holds no ligand.
    let evaluate = |options| {
        parse("within 5 of ligand")
            .evaluate_structure(&structures[0], options)
            .unwrap()
    };
    assert!(evaluate(SelectEvaluateOptions::default()).is_empty());
    let terms_only = Resolver {
        other: ReferencePoints::default(),
    };
    assert!(evaluate(SelectEvaluateOptions {
        resolver: Some(&terms_only),
        ..SelectEvaluateOptions::default()
    })
    .is_empty());
}

/// Structures in one frame answered as a host evaluating one selection over
/// all of them does: each reference's points over every structure, the
/// evaluated one included, built once and shared by every evaluation.
struct SharedScene<'a> {
    structures: &'a [Structure],
    current: usize,
    /// Reference points by canonical text, and how often they were built.
    built: &'a RefCell<BTreeMap<String, (ReferencePoints, usize)>>,
}

impl SharedScene<'_> {
    fn select(&self, text: &str) -> Vec<usize> {
        let options = SelectEvaluateOptions {
            resolver: Some(self),
            ..SelectEvaluateOptions::default()
        };
        parse(text)
            .evaluate_structure(&self.structures[self.current], options)
            .unwrap_or_else(|error| panic!("{text}: {error}"))
            .indices()
            .iter()
            .map(|index| index.index())
            .collect()
    }
}

impl SelectionResolver for SharedScene<'_> {
    fn resolve(&self, term: &HostTerm<'_>, _: HostRequest<'_>) -> Result<HostValue, HostTermError> {
        Err(HostTermError::new(format!("unknown {}", term.text())))
    }

    fn reference_points(
        &self,
        reference: &SelectionExpr,
        _: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        let key = reference.to_string();
        if let Some((points, count)) = self.built.borrow_mut().get_mut(&key) {
            *count += 1;
            return Ok(points.clone());
        }
        let mut points = Vec::new();
        for (index, structure) in self.structures.iter().enumerate() {
            let scene = SharedScene {
                current: index,
                ..*self
            };
            let options = SelectEvaluateOptions {
                resolver: Some(&scene),
                ..SelectEvaluateOptions::default()
            };
            let atoms = reference.evaluate_structure(structure, options).unwrap();
            let positions: &[Point3] = structure.positions().values();
            points.extend(atoms.indices().iter().map(|atom| positions[atom.index()]));
        }
        let points = ReferencePoints::new(Positions::from_nm(points).unwrap());
        self.built.borrow_mut().insert(key, (points.clone(), 1));
        Ok(points)
    }
}

#[test]
fn shared_reference_points_select_what_per_structure_points_select() {
    // 1AKE as many structures in one frame: each protein chain cut in two,
    // the ligands, and the water.
    let complex = structure("mmcif/1AKE.cif");
    let part = |text: &str| {
        let atoms = parse(text)
            .evaluate_structure(&complex, SelectEvaluateOptions::default())
            .unwrap();
        complex.subset(&atoms).unwrap()
    };
    let structures = [
        part("protein and chain A and resid 1-100"),
        part("protein and chain A and resid 101-300"),
        part("protein and chain B and resid 1-100"),
        part("protein and chain B and resid 101-300"),
        part("ligand"),
        part("water"),
    ];
    let expressions = [
        "within 5 of ligand",
        "within 5 of protein",
        "within 4 of protein and not within 2 of protein",
        "within 3.5 of (water and within 3.5 of ligand)",
        "byres (within 5 of ligand) and protein",
        "within 0 of chain A",
    ];
    let built = RefCell::new(BTreeMap::new());
    let mut selected = 0;
    for expression in expressions {
        for current in 0..structures.len() {
            let apart = Scene {
                structures: &structures,
                perceptions: &[],
                current,
            }
            .select(expression)
            .unwrap();
            let shared = SharedScene {
                structures: &structures,
                current,
                built: &built,
            }
            .select(expression);
            assert_eq!(shared, apart, "{expression} on structure {current}");
            selected += shared.len();
        }
    }
    assert!(selected > 0);
    // Each reference was built once and reused by every other structure.
    for (reference, (_, count)) in built.borrow().iter() {
        assert!(*count >= structures.len(), "{reference}: {count}");
    }
    assert_eq!(
        built
            .borrow()
            .keys()
            .map(String::as_str)
            .collect::<Vec<_>>(),
        [
            "chain A",
            "ligand",
            "protein",
            "water and within 3.5 of ligand"
        ]
    );
}

#[test]
fn shared_host_points_measure_each_cutoff_exactly() {
    let topology = smiles::read("C.C.C.C", &Default::default())
        .unwrap()
        .topology;
    let points = (0..4)
        .map(|index| Point3::new(f64::from(index), 0.5 * f64::from(index), 0.0))
        .collect::<Vec<_>>();
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let others = vec![Point3::new(3.2, 1.5, 0.0), Point3::new(-1.0, 0.0, 0.0)];
    let resolver = Resolver {
        other: Positions::from_angstrom(others).unwrap().into(),
    };
    // One set of points, measured at several cutoffs in turn, two of them
    // equal: each answers as a fresh set of points does.
    for cutoff in [1.0, 0.25, 2.5, 1.0, 0.0, 10.0] {
        let text = format!("within {cutoff} of #2");
        let shared = select::parse(&text, host_options())
            .unwrap()
            .evaluate_structure(
                &structure,
                SelectEvaluateOptions {
                    resolver: Some(&resolver),
                    ..SelectEvaluateOptions::default()
                },
            )
            .unwrap()
            .indices()
            .iter()
            .map(|index| index.index())
            .collect::<Vec<_>>();
        let expected = within_points(
            structure.positions().values(),
            resolver.other.positions().values(),
            cutoff,
        );
        assert_eq!(shared, expected, "{text}");
    }
    assert_eq!(resolver.other.len(), 2);
}

#[test]
fn resolvers_without_reference_points_keep_todays_results() {
    let structure = structure("mmcif/1AKE.cif");
    let perception = perception(&structure);
    let terms_only = Resolver {
        other: ReferencePoints::default(),
    };
    for (name, expression, _) in cases() {
        if name != "1AKE" {
            continue;
        }
        let evaluate = |options| {
            parse(expression)
                .evaluate_structure(&structure, options)
                .unwrap()
        };
        assert_eq!(
            evaluate(SelectEvaluateOptions {
                perception: Some(&perception),
                resolver: Some(&terms_only),
                ..SelectEvaluateOptions::default()
            }),
            evaluate(SelectEvaluateOptions {
                perception: Some(&perception),
                ..SelectEvaluateOptions::default()
            }),
            "{expression}"
        );
    }
}

/// Records what evaluation asks of it.
#[derive(Default)]
struct Recorder {
    calls: RefCell<Vec<String>>,
}

impl SelectionResolver for Recorder {
    fn resolve(
        &self,
        term: &HostTerm<'_>,
        request: HostRequest<'_>,
    ) -> Result<HostValue, HostTermError> {
        self.calls
            .borrow_mut()
            .push(format!("resolve {} as {:?}", term.text(), request.role()));
        Ok(HostValue::Atoms(AtomSelection::empty(
            request.shared_topology(),
        )))
    }

    fn reference_points(
        &self,
        reference: &SelectionExpr,
        request: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        self.calls
            .borrow_mut()
            .push(format!("points of {reference} as {:?}", request.role()));
        Ok(ReferencePoints::default())
    }
}

#[test]
fn host_term_references_still_resolve_through_resolve() {
    let topology = smiles::read("C.C.C", &Default::default()).unwrap().topology;
    let points = (0..3)
        .map(|index| Point3::new(10.0 * f64::from(index), 0.0, 0.0))
        .collect::<Vec<_>>();
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let recorder = Recorder::default();
    let selected = parse("within 2 of #2 or within 3 of (#2) or within 4 of (not $site)")
        .evaluate_structure(
            &structure,
            SelectEvaluateOptions {
                resolver: Some(&recorder),
                ..SelectEvaluateOptions::default()
            },
        )
        .unwrap();
    assert_eq!(selected.len(), 3);
    assert_eq!(
        *recorder.calls.borrow(),
        [
            "resolve 2 as Reference",
            "resolve 2 as Reference",
            "resolve site as Atoms",
            "points of not $site as Reference",
        ]
    );
}

#[test]
fn reference_point_failures_name_the_reference_and_its_span() {
    // The same molecule twice, perceived only in the evaluated structure.
    let aniline = || {
        let topology = smiles::read("c1ccccc1N", &Default::default())
            .unwrap()
            .topology;
        let points = (0..7)
            .map(|index| Point3::new(1.4 * f64::from(index), 0.0, 0.0))
            .collect::<Vec<_>>();
        Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap()
    };
    let structures = [aniline(), aniline()];
    let perceptions = [Some(perception(&structures[0])), None];
    let scene = Scene {
        structures: &structures,
        perceptions: &perceptions,
        current: 0,
    };

    // The reference evaluates on the evaluated structure and fails where the
    // resolver evaluates it, on the unperceived one.
    let text = "element O or within 5 of (element N and aromatic)";
    let error = scene.select(text).unwrap_err();
    let AnalysisErrorKind::Host { span } = error.kind() else {
        panic!("{error:?}");
    };
    assert_eq!(
        error.to_string(),
        format!("Cannot resolve the term {:?}.", "element N and aromatic")
    );
    assert_eq!(&text[span.clone()], "(element N and aromatic)");
    let source = std::error::Error::source(&error)
        .and_then(|source| source.downcast_ref::<HostTermError>())
        .expect("the resolver's failure is the source");
    assert_eq!(source.message(), "evaluating on structure 1 failed");
    // The host's evaluation error locates its term in the same text.
    let cause = std::error::Error::source(source)
        .and_then(|cause| cause.downcast_ref::<AnalysisError>())
        .expect("the resolver attaches its evaluation error");
    assert!(matches!(
        cause.kind(),
        AnalysisErrorKind::MissingPerception { .. }
    ));
    assert_eq!(&text[cause.span().unwrap()], "aromatic");

    // A nested reference fails first, in the evaluated structure's own pass,
    // and names itself.
    let text = "within 5 of (element C and within 3 of aromatic)";
    let error = scene.select(text).unwrap_err();
    assert!(matches!(error.kind(), AnalysisErrorKind::Host { .. }));
    assert_eq!(
        error.to_string(),
        format!("Cannot resolve the term {:?}.", "aromatic")
    );
    assert_eq!(&text[error.span().unwrap()], "aromatic");
}

#[test]
#[ignore = "timing of a one-million-atom spatial query; run in release with --ignored"]
fn within_on_a_million_atoms_takes_under_fifty_milliseconds() {
    // A ligand of nine atoms, then waters up to a million atoms.
    let waters = (1_000_000 - 9) / 3;
    let text = std::iter::once("c1ccccc1C(=O)O")
        .chain(std::iter::repeat_n("[H]O[H]", waters))
        .collect::<Vec<_>>()
        .join(".");
    let source = smiles::read(&text, &Default::default()).unwrap().topology;
    let mut editor = source.edit();
    let chain = editor.add_chain("L", Some("L".into())).unwrap();
    let residue = editor
        .add_residue(chain, "LIG", None, Some("1".into()), None)
        .unwrap();
    let ligand = source.molecule(0).unwrap();
    for &atom in ligand.atoms() {
        editor.set_atom_residue(atom, Some(residue)).unwrap();
    }
    let solvent = editor.add_chain("W", Some("W".into())).unwrap();
    for water in source.molecules().skip(1) {
        let residue = editor
            .add_residue(
                solvent,
                "HOH",
                None,
                Some((water.index() - 1).to_string()),
                None,
            )
            .unwrap();
        for &atom in water.atoms() {
            editor.set_atom_residue(atom, Some(residue)).unwrap();
        }
    }
    let (topology, _) = editor.finish().unwrap();
    // A 21 nm cube at water density.
    let side = 100usize;
    let points = (0..topology.atom_count())
        .map(|index| {
            let cell = index / 3;
            let (x, y, z) = (cell % side, (cell / side) % side, cell / (side * side));
            let offset = (index % 3) as f64 * 0.1;
            Point3::new(x as f64 * 3.1 + offset, y as f64 * 3.1, z as f64 * 3.1)
        })
        .collect::<Vec<_>>();
    let structure = Structure::new(topology, Positions::from_angstrom(points).unwrap()).unwrap();
    let expression = parse("within 5 of resname LIG");
    let mut best = std::time::Duration::MAX;
    let mut count = 0;
    for _ in 0..5 {
        let start = std::time::Instant::now();
        count = expression
            .evaluate_structure(&structure, SelectEvaluateOptions::default())
            .unwrap()
            .len();
        best = best.min(start.elapsed());
    }
    eprintln!(
        "{} atoms: {count} selected in {best:?}",
        structure.atom_count()
    );
    assert!(count >= 9);
    if !cfg!(debug_assertions) {
        assert!(best < std::time::Duration::from_millis(50), "took {best:?}");
    }
}

#[test]
#[ignore = "timing of `within` over many structures; run in release with --ignored"]
fn within_over_many_structures_grows_with_atoms_plus_points() {
    // 27 copies of 1AKE without water, about 92k atoms, as a host holds them:
    // apart on a grid, and stacked in one place as an ensemble's samples are.
    let complex = structure("mmcif/1AKE.cif");
    let dry = complex
        .subset(
            &parse("not water")
                .evaluate_structure(&complex, SelectEvaluateOptions::default())
                .unwrap(),
        )
        .unwrap();
    let points: &[Point3] = dry.positions().values();
    let copies = |spacing: f64| {
        (0..27)
            .map(|copy| {
                let (x, y, z) = (copy % 3, (copy / 3) % 3, copy / 9);
                let shift = Point3::new(
                    f64::from(x) * spacing,
                    f64::from(y) * spacing,
                    f64::from(z) * spacing,
                );
                let moved = points
                    .iter()
                    .map(|p| Point3::new(p.x + shift.x, p.y + shift.y, p.z + shift.z))
                    .collect::<Vec<_>>();
                Structure::new(dry.shared_topology(), Positions::from_nm(moved).unwrap()).unwrap()
            })
            .collect::<Vec<_>>()
    };
    let time = |run: &dyn Fn() -> usize| {
        let mut best = std::time::Duration::MAX;
        let mut count = 0;
        for _ in 0..10 {
            let start = std::time::Instant::now();
            count = run();
            best = best.min(start.elapsed());
        }
        (best, count)
    };
    // 1AKE spans under 7 nm.
    for (layout, spacing) in [("apart", 10.0), ("stacked", 0.0)] {
        let structures = copies(spacing);
        let atoms = structures.len() * points.len();
        for expression in [
            "within 5 of protein",
            "byres (within 5 of ligand) and protein",
        ] {
            let shared = time(&|| {
                let built = RefCell::new(BTreeMap::new());
                (0..structures.len())
                    .map(|current| {
                        SharedScene {
                            structures: &structures,
                            current,
                            built: &built,
                        }
                        .select(expression)
                        .len()
                    })
                    .sum()
            });
            // Points gathered and gridded anew for each structure.
            let apart = time(&|| {
                (0..structures.len())
                    .map(|current| {
                        Scene {
                            structures: &structures,
                            perceptions: &[],
                            current,
                        }
                        .select(expression)
                        .unwrap()
                        .len()
                    })
                    .sum()
            });
            eprintln!(
                "{layout}, {atoms} atoms, `{expression}`: shared {:?}, per structure {:?}",
                shared.0, apart.0
            );
            assert_eq!(shared.1, apart.1, "{layout} {expression}");
            assert!(shared.1 > 0);
            if !cfg!(debug_assertions) {
                assert!(
                    shared.0 < std::time::Duration::from_millis(50),
                    "{layout} {expression}: {:?}",
                    shared.0
                );
                // Gridding every other copy's protein for each copy costs
                // copies times points; shared points cost atoms plus points.
                if expression == "within 5 of protein" {
                    assert!(shared.0 * 3 < apart.0, "{layout}: {shared:?} {apart:?}");
                }
            }
        }
    }
}

/// Copies of `structure` appended into one structure: apart on a cubic grid, or
/// stacked in one place as a host merges duplicated objects.
fn copies_in_one_structure(structure: &Structure, copies: usize, apart: bool) -> Structure {
    let points: &[Point3] = structure.positions().values();
    let (low, high) = points.iter().fold(
        (
            Point3::new(f64::MAX, f64::MAX, f64::MAX),
            Point3::new(f64::MIN, f64::MIN, f64::MIN),
        ),
        |(low, high), p| {
            (
                Point3::new(low.x.min(p.x), low.y.min(p.y), low.z.min(p.z)),
                Point3::new(high.x.max(p.x), high.y.max(p.y), high.z.max(p.z)),
            )
        },
    );
    let spacing = if apart {
        (high.x - low.x).max(high.y - low.y).max(high.z - low.z)
    } else {
        0.0
    };
    let side = (copies as f64).cbrt().ceil() as usize;
    let mut editor = TopologyEditor::new();
    let mut moved = Vec::with_capacity(points.len() * copies);
    for copy in 0..copies {
        let [x, y, z] =
            [copy % side, copy / side % side, copy / side / side].map(|step| step as f64 * spacing);
        editor.append(structure.topology()).unwrap();
        moved.extend(
            points
                .iter()
                .map(|p| Point3::new(p.x + x, p.y + y, p.z + z)),
        );
    }
    let (topology, _) = editor.finish().unwrap();
    Structure::new(topology, Positions::from_angstrom(moved).unwrap()).unwrap()
}

/// A host that names every atom of the evaluated structure.
struct Everything;

impl SelectionResolver for Everything {
    fn resolve(
        &self,
        term: &HostTerm<'_>,
        request: HostRequest<'_>,
    ) -> Result<HostValue, HostTermError> {
        match term.text() {
            "everything" => Ok(HostValue::Atoms(AtomSelection::all(
                request.shared_topology(),
            ))),
            _ => Err(HostTermError::new(format!("unknown {}", term.text()))),
        }
    }
}

/// Runs work items last first, on the calling thread.
struct Reversed(usize);

impl kekule::parallel::Executor for Reversed {
    fn parallelism(&self) -> std::num::NonZeroUsize {
        std::num::NonZeroUsize::new(self.0).unwrap()
    }

    fn run(&self, count: usize, body: &(dyn Fn(usize) + Sync)) {
        (0..count).rev().for_each(body);
    }
}

fn threads(count: usize) -> kekule::parallel::ScopedThreads {
    kekule::parallel::ScopedThreads::new(std::num::NonZeroUsize::new(count).unwrap())
}

#[test]
fn evaluation_stops_at_the_first_term_once_cancelled() {
    use kekule::diagnostics::{Cancellation, Cancelled};

    let structure = structure("mmcif/1AKE.cif");
    let expression =
        select::parse("protein and within 5 of resname GLY", Default::default()).unwrap();
    let cancellation = Cancellation::new(|| true);
    let run = Run::new().with_cancellation(&cancellation);
    for error in [
        expression
            .evaluate_with(structure.shared_topology(), Default::default(), run)
            .unwrap_err(),
        expression
            .evaluate_structure_with(&structure, Default::default(), run)
            .unwrap_err(),
    ] {
        assert!(
            matches!(error.kind(), AnalysisErrorKind::Cancelled),
            "{error:?}"
        );
        // The whole expression is the first term evaluated.
        assert_eq!(
            error.to_string(),
            format!(
                "Evaluation stopped at the term {:?}.",
                expression.to_string()
            )
        );
        assert!(std::error::Error::source(&error).is_some_and(|source| source.is::<Cancelled>()));
    }
    let never = Cancellation::new(|| false);
    assert_eq!(
        expression
            .evaluate_structure_with(
                &structure,
                Default::default(),
                Run::new().with_cancellation(&never)
            )
            .unwrap(),
        expression
            .evaluate_structure(&structure, Default::default())
            .unwrap()
    );
}

#[test]
fn within_and_smarts_stop_inside_the_term_once_cancelled() {
    use kekule::diagnostics::{Cancellation, Cancelled};
    use std::sync::atomic::{AtomicUsize, Ordering};

    // Requested from the third poll on. The polls before each term pass, so
    // only a poll inside the term can stop it.
    let third_poll = || {
        let polls = Arc::new(AtomicUsize::new(0));
        Cancellation::new(move || polls.fetch_add(1, Ordering::Relaxed) >= 2)
    };
    let assert_cancelled_at = |error: AnalysisError, expression: &SelectionExpr| {
        assert!(
            matches!(error.kind(), AnalysisErrorKind::Cancelled),
            "{error:?}"
        );
        assert_eq!(
            error.to_string(),
            format!(
                "Evaluation stopped at the term {:?}.",
                expression.to_string()
            )
        );
        assert!(std::error::Error::source(&error).is_some_and(|source| source.is::<Cancelled>()));
    };

    // `within` polls while it measures, on the calling thread and in every
    // work item of an executor: the term and its reference poll first.
    let base = structure("mmcif/1AKE.cif");
    let large = copies_in_one_structure(&base, 100_000 / base.atom_count() + 1, true);
    let pool = threads(4);
    let within = parse("within 5 of resname GLY");
    for (structure, run) in [
        (&base, Run::new()),
        (&large, Run::new().with_executor(&pool)),
    ] {
        let cancellation = third_poll();
        let error = within
            .evaluate_structure_with(
                structure,
                Default::default(),
                run.with_cancellation(&cancellation),
            )
            .unwrap_err();
        assert_cancelled_at(error, &within);
        let never = Cancellation::new(|| false);
        assert_eq!(
            within
                .evaluate_structure_with(
                    structure,
                    Default::default(),
                    run.with_cancellation(&never)
                )
                .unwrap(),
            within
                .evaluate_structure(structure, Default::default())
                .unwrap()
        );
    }

    // SMARTS matching polls once the target is prepared, and per match.
    let topology = Arc::new(
        smiles::read("c1ccccc1CC(=O)[OH].[Na+]", &Default::default())
            .unwrap()
            .topology,
    );
    let perception = Perception::of(&topology).unwrap();
    let smarts = parse("smarts \"[#6]\"");
    let cancellation = third_poll();
    let error = smarts
        .evaluate_with(
            topology.clone(),
            SelectEvaluateOptions {
                perception: Some(&perception),
                ..SelectEvaluateOptions::default()
            },
            Run::new().with_cancellation(&cancellation),
        )
        .unwrap_err();
    assert_cancelled_at(error, &smarts);
    let never = Cancellation::new(|| false);
    assert_eq!(
        smarts
            .evaluate_with(
                topology.clone(),
                SelectEvaluateOptions {
                    perception: Some(&perception),
                    ..SelectEvaluateOptions::default()
                },
                Run::new().with_cancellation(&never)
            )
            .unwrap()
            .len(),
        8
    );
}

#[test]
fn within_selects_the_same_atoms_on_any_executor() {
    // About 100k atoms, so `within` splits them into several work items.
    let base = structure("mmcif/1AKE.cif");
    let structure = copies_in_one_structure(&base, 100_000 / base.atom_count() + 1, true);
    let positions: &[Point3] = structure.positions().values();
    // Host points near the first and the last copies.
    let points = [positions[17], positions[positions.len() - 40]]
        .map(|point| Point3::new(point.x + 0.2, point.y, point.z));
    let resolver = Resolver {
        other: Positions::from_nm(points.to_vec()).unwrap().into(),
    };
    let executors: [&dyn kekule::parallel::Executor; 4] =
        [&threads(2), &threads(3), &threads(7), &Reversed(5)];
    for text in [
        "within 5 of resname GLY",
        "within 3 of ligand and not water",
        "within 0.4 nm of #2",
        "within 6 of (resname AP5 or #2)",
        "byres (within 4 of name CA and chain B)",
    ] {
        let expression = select::parse(text, host_options()).unwrap();
        let options = SelectEvaluateOptions {
            resolver: Some(&resolver),
            ..SelectEvaluateOptions::default()
        };
        let serial = expression.evaluate_structure(&structure, options).unwrap();
        assert!(!serial.is_empty(), "{text}");
        for executor in executors {
            let parallel = expression
                .evaluate_structure_with(&structure, options, Run::new().with_executor(executor))
                .unwrap();
            assert_eq!(parallel, serial, "{text}");
        }
    }
}

/// Copies of one structure in one place, each its own structure, answered as
/// a host evaluating one selection over all of them does: `#2` names the
/// second copy's points, and other references read every copy, built once.
struct StackedCopies<'a> {
    structures: &'a [Structure],
    built: RefCell<BTreeMap<String, ReferencePoints>>,
}

impl StackedCopies<'_> {
    fn points(&self, key: String, points: impl FnOnce() -> Vec<Point3>) -> ReferencePoints {
        self.built
            .borrow_mut()
            .entry(key)
            .or_insert_with(|| ReferencePoints::new(Positions::from_nm(points()).unwrap()))
            .clone()
    }
}

impl SelectionResolver for StackedCopies<'_> {
    fn resolve(&self, term: &HostTerm<'_>, _: HostRequest<'_>) -> Result<HostValue, HostTermError> {
        match term.text() {
            "2" => Ok(HostValue::Points(self.points("#2".into(), || {
                self.structures[1].positions().values().to_vec()
            }))),
            _ => Err(HostTermError::new(format!("unknown {}", term.text()))),
        }
    }

    fn reference_points(
        &self,
        reference: &SelectionExpr,
        _: HostRequest<'_>,
    ) -> Result<ReferencePoints, HostTermError> {
        Ok(self.points(reference.to_string(), || {
            let mut points = Vec::new();
            for structure in self.structures {
                let atoms = reference
                    .evaluate_structure(structure, SelectEvaluateOptions::default())
                    .unwrap();
                let positions: &[Point3] = structure.positions().values();
                points.extend(atoms.indices().iter().map(|atom| positions[atom.index()]));
            }
            points
        }))
    }
}

#[test]
#[ignore = "timing of `within` from shared references over 66 stacked copies; run in release with --ignored --nocapture"]
fn shared_references_over_stacked_copies_run_within_a_frame() {
    // 66 copies of KRas G12C in one place, each its own structure, as a host
    // holds duplicated objects; the reference points are built for each pass.
    let base = structure("mmcif/6OIM.cif");
    let structures = vec![base; 66];
    let atoms = structures
        .iter()
        .map(|structure| structure.atom_count())
        .sum::<usize>();
    let mut report = format!("66 stacked copies ({atoms} atoms), best and median of 15:");
    for text in ["within 5 of protein", "within 5 of #2"] {
        let expression = select::parse(text, host_options()).unwrap();
        let mut times = (0..15)
            .map(|_| {
                let host = StackedCopies {
                    structures: &structures,
                    built: RefCell::default(),
                };
                let options = SelectEvaluateOptions {
                    resolver: Some(&host),
                    ..SelectEvaluateOptions::default()
                };
                let start = std::time::Instant::now();
                let selected = structures
                    .iter()
                    .map(|structure| {
                        expression
                            .evaluate_structure(structure, options)
                            .unwrap()
                            .len()
                    })
                    .sum::<usize>();
                (start.elapsed(), selected)
            })
            .collect::<Vec<_>>();
        times.sort();
        let (best, count) = times[0];
        report += &format!(
            "\n  `{text}`: {count} atoms, {best:.1?} ({:.1?})",
            times[7].0
        );
    }
    eprintln!("{report}");
}

#[test]
#[ignore = "timing of selection terms on a million atoms; run in release with --ignored --nocapture"]
fn selection_terms_on_a_million_atoms_run_within_a_frame() {
    // A million atoms of 1AKE copies, apart as a tiled system and stacked in
    // one place as a host merges duplicated objects.
    let base = structure("mmcif/1AKE.cif");
    let copies = 1_000_000usize.div_ceil(base.atom_count());
    let parse_options = SelectParseOptions {
        host_keywords: ["everything"].map(String::from).into(),
        ..SelectParseOptions::default()
    };
    let available = std::thread::available_parallelism().map_or(1, std::num::NonZeroUsize::get);
    let pool = threads(available);
    for apart in [true, false] {
        let structure = copies_in_one_structure(&base, copies, apart);
        let serial = SelectEvaluateOptions {
            resolver: Some(&Everything),
            ..SelectEvaluateOptions::default()
        };
        let mut report = format!(
            "{} ({} atoms), best and median of 7, one thread and {available}:",
            if apart { "apart" } else { "stacked" },
            structure.atom_count()
        );
        for text in [
            "name CA",
            "chain A",
            "everything",
            "within 5 of resname GLY",
            "resname GLY",
            "protein",
            "backbone",
            "byres (within 3 of ligand)",
        ] {
            let expression = select::parse(text, parse_options.clone()).unwrap();
            let time = |run| {
                let mut times = (0..7)
                    .map(|_| {
                        let start = std::time::Instant::now();
                        let selected = expression
                            .evaluate_structure_with(&structure, serial, run)
                            .unwrap();
                        (start.elapsed(), selected.len())
                    })
                    .collect::<Vec<_>>();
                times.sort();
                (times[0], times[3].0)
            };
            let ((best, count), median) = time(Run::new());
            let ((pooled, _), pooled_median) = time(Run::new().with_executor(&pool));
            report += &format!(
                "\n  `{text}`: {count} atoms, {best:.1?} ({median:.1?}); {pooled:.1?} ({pooled_median:.1?})"
            );
        }
        eprintln!("{report}");
    }
}

#[test]
fn the_default_bounds_are_the_documented_ones() {
    let parse = SelectParseOptions::default();
    assert_eq!(parse.max_input_bytes, 64 * 1024);
    assert_eq!(parse.max_depth, 256);
    assert_eq!(
        SelectEvaluateOptions::default().smarts.max_matches,
        1_000_000
    );
}
