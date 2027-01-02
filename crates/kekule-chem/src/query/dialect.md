
## Molecular SMARTS dialect

`QueryGraph` is the reusable compiled query: parse once and match many targets.
`substructure::PreparedTarget` holds what matching reads of a topology, and
searches equal molecules once. A query with a disconnected pattern searches the
whole topology.

The practical reference is RDKit **2026.03.3**, with OpenFF Toolkit **0.18.0**
tag projection conventions. This is a declared molecular dialect, not a claim
to implement every Daylight, RDKit, or CXSMARTS extension.

| Feature | Meaning / prerequisite |
| --- | --- |
| `*`, symbols, `#n`, isotope, charge | Represented element/isotope/charge; element symbols impose aromatic or aliphatic state |
| `a`, `A`, aromatic symbols | Perceived aromaticity |
| `D` | Graph neighbors, default 1 |
| `X` | Graph neighbors plus nongraph hydrogens, default 1; valence required |
| `H` | Total attached graph, declared, and inferred hydrogens, default 1; valence required |
| `[H]`, `[2H+]`, `[H:1]` | Hydrogen element when the bracket content is a hydrogen atom declaration |
| `h`, `hN` | Declared plus inferred nongraph hydrogens; bare `h` means at least one |
| `v` | Localized bond-order sum plus nongraph hydrogens, default 1; valence required |
| `R`, `R0`, `r`, `r0`, `x` | True cyclic membership, independent of ring basis; ring perception required |
| `RN`, `rN` | Selected symmetrized ring count and smallest selected ring size; identified Figueras SSSR-like basis required |
| `xN` | Count of incident cyclic bonds |
| `z`, `zN` | Neighbors that are neither carbon nor hydrogen; bare `z` means at least one (RDKit extension) |
| Bonds `- = # $ : ~ @` | Nonaromatic single/double, triple, quadruple, aromatic, any, cyclic; appropriate perception required |
| Omitted bond | Single or aromatic |
| `!`, `&`, implicit AND, `,`, `;` | Atom and bond Boolean logic, in descending precedence |
| `$()` | Nested existential subquery, first atom anchored to the tested atom; independent of the outer embedding |
| Branches / ring closures | Non-induced injective graph matching |
| `.` | Query fragments may match in the same or different molecules |
| `:n` | Query label, never a test of target atom maps |
| `@`, `@@`, `@TH1`, `@TH2` | Local represented tetrahedral configuration, checked under atom mapping |
| `/`, `\` | Relative bond directions, jointly evaluated under a complete mapping; lone directions impose no stereo relationship |
| CX `a`, `oN`, `&N`, `r` | Enhanced tetrahedral groups, zero-based atom indices; shared inversion within each group |

### Explicit boundaries

- Reactions, component grouping such as `(C).(C)`, other CXSMARTS fields, `@?`, `/?`,
  non-tetrahedral classes, hybridization predicates, numeric ranges, and directed
  dative extensions are outside this dialect. Valid recognized unsupported
  syntax reports `Unsupported`; malformed syntax reports `Syntax`.
- Numeric hydrogen, valence, degree, and ring predicates use `u8`; isotopes use
  `u16`, charge uses `i8`, and tags use `u32`. Out-of-range values are errors,
  never wrapped. Recursive nesting has an absolute ceiling of 32.
- Molecular elements are 1 through 118. The core has no dummy target atoms.
- Numeric `R/r` reject fallback or unidentified ring bases. The default ring
  search records when it fell back to depth-first cycles
  (`RingBasisState::used_depth_first_fallback`); `R`, `r` and `x` without a
  count still match then.
- `v` follows represented localized valence. Kekule's existing zero/dative
  bonds contribute zero at both endpoints; directional dative chemistry is
  outside this compatibility claim.
- Boolean stereo is interpreted literally in its expression, rather than
  copying RDKit's incidental parser behavior. For example,
  `N[C@,C@@](F)(Cl)Br` accepts both specified configurations here, and
  `F/,\C=C/Cl` accepts either specified alkene configuration. RDKit 2026.03.3
  effectively retains only one configuration in these examples. Negation is
  logical complement, so negated atom stereo can accept unspecified targets.
  An unnegated stereo primitive requires specified target stereo.
- Stereo alternatives on one atom must share the same inline-hydrogen carrier
  convention. Conflicting frames and contradictory literal directions are
  rejected. CIP descriptors do not affect matching.
- Query enhanced groups enable group-aware matching. For plain SMARTS, set
  `use_enhanced_stereo: true` to interpret target groups; the default retains
  literal local configuration matching. Absolute queries may match a configuration
  in an OR or AND target; OR queries may match OR or AND, and AND queries require
  AND. Relative and quantitative racemic queries require the same group kind.
  Every matched member of a target group must agree on one shared inversion;
  independent query groups cannot collapse into one correlated target group.
  An incomplete carrier frame imposes no orientation relationship. Group members
  still require specified stereo and compatible group kinds, even in a Boolean
  expression that accepts both orientations. Separate molecules have
  independent groups. Recursive queries keep their own group scope.

### Enumeration and errors

`PreparedTarget::first` stops at the first match. `PreparedTarget::all`
enumerates every match under `SubstructureMatchOptions`: at most 1,000 by
default, deduplicated by target atom set. The match limit is a hard bound;
exceeding it discards the collected matches with an error, never a partial
list. Raise `max_matches` for larger enumerations, set `uniquify: false` to
retain automorphisms, and use `PreparedTarget::visit` to stream matches and
stop early. Streaming reports `Complete` or `Stopped`; callbacks delivered
before an error are provisional.

`TaggedQuery` validates positive unique outer tags and returns tuples in ascending
tag order. Tags on recursive subqueries are local metadata. Tagged search always
retains tag permutations; optional deduplication removes only identical ordered
tagged tuples. Its match bound counts full embeddings before tag projection.

Parsing bounds aggregate atoms, bonds, and expression nodes across recursive
queries. Matching shares its candidate and search bounds across recursion and
molecules. A failed recursive search is an error, including underneath
negation. Results are deterministic for one graph; traversal order is not a
canonical chemical ordering. A match records the layout of the topology it was
found in, so it cannot be applied to another.

### SMIRNOFF preparation

SMARTS support supplies tagged environments, not OFFXML parsing or force-field
assignment. SMIRNOFF uses MDL aromaticity and explicit hydrogen vertices:

```rust
use kekule::{smarts, smiles, substructure::*};
use kekule::perception::{aromaticity::{self, AromaticityModel, AromaticityOptions}, Perception};
let mut molecule = smiles::read("CO")?;
let perception = Perception::perceive(&molecule)?;
molecule = kekule::hydrogens::add_hydrogens(&molecule, &perception)?.topology;
let mut perception = Perception::perceive(&molecule)?;
let mdl = AromaticityOptions { model: AromaticityModel::Mdl, ..AromaticityOptions::default() };
aromaticity::perceive_aromaticity(&molecule, &mut perception, &mdl)?;
let target = PreparedTarget::new(&molecule, &perception)?;
let query = smarts::parse("[#6:1]-[#8:2]")?;
let tagged = TaggedQuery::new(&query)?;
let options = SubstructureMatchOptions {
    max_matches: 100_000,
    uniquify: false,
    ..SubstructureMatchOptions::default()
};
let matches = tagged.find_matches(&target, &options, TupleMode::Distinct)?;
assert_eq!(matches.len(), 1);
# Ok::<(), Box<dyn std::error::Error>>(())
```

The `Mdl` model follows the pinned RDKit MDL implementation: eligible C/N
one-electron donors, no exocyclic multiple bonds or triple bonds, and fused
Hückel evaluation with a minimum of six contributing ring atoms. It preserves
localized chemistry and refuses a fallback ring set.
`Perception::perceive` uses `RdkitLike`.

Parameter precedence, improper-torsion permutations, virtual-site orientation,
charges, and the rest of SMIRNOFF are `kekule::mm::openff`'s.

References: [Daylight SMARTS](https://www.daylight.com/dayhtml/doc/theory/theory.smarts.html),
[RDKit SMARTS](https://www.rdkit.org/docs/RDKit_Book.html#smarts-support-and-extensions),
[SMIRNOFF](https://openforcefield.github.io/standards/standards/smirnoff/), and
[OpenFF matching adapter](https://docs.openforcefield.org/projects/toolkit/en/0.18.0/_modules/openff/toolkit/utils/rdkit_wrapper.html).
