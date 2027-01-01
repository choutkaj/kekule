# Selection language

Kekule's selection language names atoms with short text expressions such as
`protein and name CA` or `not water and within 5 of resname LIG`. It follows
the conventions of VMD, PyMOL and MDAnalysis where they agree, so people and
language models can write it from what they already know. An expression is
parsed once into a `select::SelectionExpr` and evaluated against a topology or a
structure into a `topology::AtomSelection`.

The API lives in [`kekule::select`](../crates/kekule-analysis/src/select/mod.rs); the
implementation is in [`select`](../crates/kekule-analysis/src/select/mod.rs).

`select::atoms` does it in one call, and perceives the topology when a term
reads chemistry (`aromatic`, `ring`, `smarts`). It takes a topology, or a
structure, geometry, or frame when terms read coordinates:

```rust
use kekule::select;

let alpha_carbons = select::atoms(&topology, "protein and name CA")?;
let pocket = select::atoms(&structure, "protein and within 5 of ligand")?;
```

Parse once and evaluate with options to reuse an expression, supply a
perception or a host resolver:

```rust
use kekule::select::{self, SelectEvaluateOptions, SelectParseOptions};

let expr = select::parse("protein and name CA")?;
let atoms = expr.evaluate(topology.clone())?;
// Spatial terms need coordinates:
let near = select::parse("within 5 of resname LIG")?;
let pocket = near.evaluate_structure(&structure)?;
```

## Grammar

```text
expression := or
or         := and ("or" and)*
and        := unary ("and" unary)*
unary      := "not" unary
            | "within" number [unit] "of" unary
            | ("byres" | "bychain" | "bymolecule") unary
            | "same" ("residue" | "chain" | "molecule") "as" unary
            | "bonded" "to" unary
            | primary
primary    := "(" expression ")" | term
term       := flag | keyword values | keyword comparison value
            | "property" key [values | comparison value] | host
key        := word | quoted
values     := value+
value      := word | quoted | number | range
range      := number "-" number | number "to" number
comparison := "<" | "<=" | ">" | ">=" | "==" | "=" | "!="
```

- **Precedence.** `not` and the other prefix operators bind tightest, then
  `and`, then `or`: `not water and ion or protein` means
  `((not water) and ion) or protein`. A prefix operator (`within … of`,
  `byres`, `bychain`, `bymolecule`, `same … as`, `bonded to`) applies to the
  one term or parenthesized group after it. Other tools let some of these
  reach across a following `and` or `or`, so an operand that is not in
  parentheses and is followed by `and` or `or` is a parse error rather than
  one reading or the other: write `within 5 of (resname LIG) and not water`
  for atoms near the ligand that are not water, or
  `within 5 of (resname LIG and not water)` for the other reading. A prefix
  term last needs no parentheses: `not water and within 5 of resname LIG`.
  `not` binds tightest everywhere, so `not water and ion` needs none.
- **Lists.** Several values after a keyword match any of them:
  `resname ALA GLY` is `resname ALA or resname GLY`. A list ends at the next
  operator, keyword, parenthesis, or host term. Values are separated by
  spaces: a bare value with a comma, as in `resname ALA, GLY`, is a parse
  error, and a value that contains a comma is quoted. Juxtaposed terms
  without an operator are an error, never an implicit `and`.
- **Words and quotes.** A bare word is any run of characters other than
  whitespace, parentheses, quotes, and the comparison characters `<>=!`, and
  may contain `'` after its first character, as atom names such as `C1'` do.
  In a bare value of a text term (`name`, `label_name`, `resname`, `chain`,
  `label_chain`), `*` stands for any run of characters and `?` for any one:
  `name C*` matches every atom name that starts with `C`, and `resname GL?`
  matches `GLU`, `GLN` and `GLY`. Quoted, they are plain characters, so
  `name "C1*"` matches only the atom name `C1*`. Quote a value with `"..."` or `'...'` when it is a reserved word,
  contains other characters, or is empty; `\"`, `\'` and `\\` escape inside
  quotes. Keywords are lower case and case-sensitive, as in VMD, so upper-case
  values such as the residue names `ION` or `ALL` never read as keywords.
  Values are case-sensitive except element symbols.
- **Numbers and ranges.** Ranges are inclusive: `resid 10-50`, `resid 10 to 50`,
  `charge -2 to -1` (or `-2--1`). A range whose start lies above its end,
  such as `resid 30-10`, would match nothing and is a parse error. Residue
  numbers with insertion codes order by
  number, then code, with no code first: `resid 50-52` includes `51A` but not
  `52A`, and `resid 52` matches only residue 52 without an insertion code.
- **Units.** Distances are in ångströms unless a unit follows the number:
  `A` or `Å`, `nm`, `pm`, or `bohr`. B factors compare in Å². Property values
  have no unit: a number compares in the property's own unit, which its
  key's documentation states, and a unit after it (one of the units above or
  `Da`, `e`, `K`, `ps`, `fs`, `kJ/mol`, `kcal/mol`, `deg`, or `rad`) is a
  parse error: "Property values have no unit. Write the number in the
  property's own unit." Comparisons are exact; a distance converted between
  units may differ from a stored value in its last bits.
- **Property keys.** Any string is a key. A key that is not a bare word, such
  as one with a space, is quoted like a value: `property "partial charge" <
  0`.

## Terms

Identifier terms follow **author identifiers by default**, as PDB files,
viewers and papers do. An entity without an author identifier, such as a chain
of a MOL/SDF synthetic hierarchy, matches on its label identifier. The
`label_*` terms match mmCIF label identifiers only.

| Term | Matches | Example |
| --- | --- | --- |
| `all`, `none` | Every atom, no atom | `all` |
| `index` | Dense atom index | `index 0-99` |
| `element` (`elem`) | Element symbol | `element C N O` |
| `name` | Atom name: author atom ID, else label atom ID | `name CA "C1'"` |
| `label_name` | Label atom ID only | `label_name OXT` |
| `charge` | Formal charge | `charge < 0` |
| `isotope` | Mass number; atoms without one never match | `isotope 13` |
| `bfactor` | Isotropic B factor in Å² (structure) | `bfactor > 50` |
| `occupancy` | Occupancy (structure) | `occupancy < 1` |
| `property` | Atom property by key, quoted when it is no bare word; a value list, a comparison, or a bare key for `true` booleans | `property partial_charge < -0.5` |
| `resname` | Residue name | `resname ALA GLY` |
| `resid` | Author residue number with insertion code, else label number | `resid 10-50 52A` |
| `label_resid` | Label sequence number | `label_resid 1-20` |
| `resclass` | Residue class | `resclass amino_acid` |
| `chain` | Author chain ID, else label chain ID | `chain A B` |
| `label_chain` | Label chain ID | `label_chain C` |
| `molclass` | Molecule class | `molclass small_molecule` |
| `molecule` | Molecule position: molecules are the connected components, ordered by their first atom | `molecule 0 3` |
| `unique_molecule` | Unique-molecule class: molecules with equal atoms, bonds, and stereo in atom order, numbered in the order of their first molecules | `unique_molecule 1` |
| `aromatic` | Aromatic atoms (perception required) | `aromatic` |
| `ring` | Ring atoms (perception required) | `ring and element N` |
| `smarts` | Atoms of any match of a SMARTS query (perception required) | `smarts "[OX2H]"` |
| `hydrogen` | Hydrogen atoms of any isotope | `hydrogen` |
| `heavy` | Non-hydrogen atoms | `heavy` |
| `polar_hydrogen` | Hydrogens bonded to N, O, or S (`Topology::is_polar_hydrogen`) | `polar_hydrogen` |
| `protein` | Atoms of protein molecules | `protein` |
| `nucleic` | Atoms of DNA and RNA molecules | `nucleic` |
| `water`, `ion`, `ligand` | Atoms of water, ion, and small-molecule molecules | `ligand` |
| `backbone` | `N CA C O` of amino-acid residues in proteins, with a C terminus's `O` also as CHARMM's `OT1` and GROMACS's `OC1`; `P OP1 OP2 OP3 O5' C5' C4' C3' O3'` of nucleotides, also as `O1P O2P O3P` and with `*` for `'`. Names are the label atom ID, else the author atom ID, in any case | `backbone` |
| `sidechain` | Atoms of amino-acid residues in proteins that are neither backbone nor `OXT` (`OT2`, `OC2`), nor hydrogens bonded to those | `sidechain and heavy` |

Residue classes are `amino_acid`, `dna`, `rna`, `carbohydrate`, `water`,
`ion`, and `other`. Molecule classes are `protein`, `dna`, `rna`,
`carbohydrate`, `water`, `ion`, `small_molecule`, and `other`. After `resclass`
and `molclass`, class names are values even where they are also keywords, so
`molclass water ion` lists two classes. The macros use
Kekule's intrinsic classification, not contextual roles: `ligand` is every
small molecule, cofactors included, and never water or an ion. Implicit
hydrogens are counts, not atoms, so no term selects them.

`property` looks the key up in the structure's atom properties (when a
structure is evaluated) and the topology's atom properties, and fails when
the key is in both or in neither. Atoms without a value never match.

Terms marked *structure* and `within` need coordinates and fail with
`AnalysisErrorKind::RequiresStructure` when evaluated against a topology
alone. Chemistry terms read the perception the evaluation options supply and
fail with `AnalysisErrorKind::MissingPerception` when there is none or it
was computed for a topology of another layout; evaluation never perceives.

## Operators

| Operator | Selects |
| --- | --- |
| `a and b`, `a or b`, `not a` | Intersection, union, complement |
| `within d of a` | Atoms at Cartesian distance at most `d` from any atom of `a`, `a` included; no periodic imaging |
| `byres a` (`same residue as a`) | Every atom of a residue containing an atom of `a`, plus `a`'s atoms without a residue |
| `bychain a` (`same chain as a`) | The same for chains |
| `bymolecule a` (`same molecule as a`) | Every atom of a molecule (connected component) containing an atom of `a` |
| `bonded to a` | Atoms bonded to an atom of `a` |

`within` uses a uniform spatial grid with cells of the cutoff size, so its
cost grows with the atoms near the reference, not with the product of the
two sets. Points a host supplies come as `select::ReferencePoints`, which
keep their grid and the neighbor lists it gathers, so a host evaluating one
selection over many structures builds them once and grids them once for
each cutoff. Repeated reference
points, as of copies stacked in one place, are measured once.
With the `parallel` feature, `SelectionExpr::evaluate_structure` measures
ranges of the evaluated atoms on rayon threads; every thread count selects
the same atoms.

## Host extensions

Applications extend the language without forking it:

- `#...` (a reference such as `#3`, `#2-5`, or `#1.2`) and `$name` (a named
  selection) always parse, and evaluate through the
  `select::SelectionResolver` the caller supplies.
- Bare keywords listed in `SelectParseOptions::host_keywords`, such as
  `displayed` or `selected`, parse as host terms too. They are lower-case
  words of `a` to `z` and `_`, which canonical text quotes as values.

A resolver returns atoms of the evaluated topology, or points, for spatial
queries across objects: `within 4 of #2` evaluated on one object can measure
against another object's coordinates. Points are accepted only as the
reference of `within`. Evaluating a host term without a resolver fails with
`AnalysisErrorKind::NoResolver`.

A `within` reference that is not a host term, such as `ligand` in
`within 5 of ligand`, selects atoms of the evaluated structure, and a resolver
may add points to it through `SelectionResolver::reference_points`. A host
that keeps a receptor and its ligand as two structures evaluates the
reference, itself a `SelectionExpr`, on the ligand structure and returns the
positions of the atoms it selects there, so `within 5 of ligand` evaluated on
the receptor selects the pocket. References nested in it reach the resolver
again during that evaluation. The points may include the atoms the reference
selects in the evaluated structure itself, so a host evaluating one selection
over many structures answers each reference with one `ReferencePoints` of
every structure, shared by all of them. Evaluation still reads one structure: others
contribute only the points the host supplies, and without them a reference
reads the evaluated structure alone.

## Canonical form

`SelectionExpr` displays its canonical text: lower-case keywords with aliases
replaced (`same residue as` becomes `byres`, `elem` becomes `element`, `=`
becomes `==`), single spaces, flattened `and`/`or` chains, parentheses only
where precedence requires them or around a prefix operator's operand that
an `and` or `or` follows, values quoted where a bare word could
read differently: as a keyword, a number, a range such as `1-2`, a unit
after a number, or a wildcard pattern, and property keys quoted unless they are identifiers (a
letter or `_`, then letters, digits, `_`, `-`, or `.`). Parsing the canonical
text gives an equal expression, and printing that again gives the same text.

## Errors

Parse errors are `diagnostics::FormatError` values of format
`Format::Selection`, kind `Syntax`, `InvalidValue`, or `Limit`, carrying the
byte span of the offending text (`FormatError::span`) and its line and
column. `SelectParseOptions` bounds the text length and the nesting depth.
Evaluation errors are `diagnostics::AnalysisError` values, which name the
failing term; `AnalysisError::span` gives its span.

## Conformance

The conformance suite in
[`tests/fixtures/select/conformance.txt`](../crates/kekule/tests/fixtures/select/conformance.txt)
lists expressions with their expected dense atom indices on reference
structures. Its expectations come from an independent per-atom reference
implementation in the test, not from the evaluator.

Before 1.0 ([SPEC](../SPEC.md#stability)) a keyword, operator, or result may
change or go, and the corpus lines that pin it change with it. From 1.0 the
language is append-only: existing keywords, operators, and results never
change meaning, new ones may be added, and a keyword is never removed. The
corpus follows the language:

- Blessing (`KEKULE_BLESS=1`) rewrites it before 1.0. From 1.0 its lines
  never change or go, and blessing only appends.
- Every keyword and alias has a line where it acts as one, every length unit
  a line after `within`, every class name a line after `resclass` or
  `molclass`, and every comparison a line. Unit tests in `select::syntax`
  fail for one without.
