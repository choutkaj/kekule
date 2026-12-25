# SMIRNOFF parameterization and the Rosemary preset

`ForceField::rosemary()` compiles the packaged
`openff-3.0.0-rc1.offxml` (2026-11-02). This is the pinned Rosemary
release candidate, not a promise to track future releases. The supported SMIRNOFF
handlers are Bonds, Angles, ProperTorsions, ImproperTorsions, Constraints, vdW,
Electrostatics, LibraryCharges and NAGLCharges.

The file includes OPC3 water, Li⁺, Na⁺, K⁺, Rb⁺, Cs⁺, F⁻, Cl⁻, Br⁻ and I⁻ with
parameters for OPC3, and xenon, all with library charges. Water is rigid: three
constraints hold its O–H and H–H distances. Its bond and angle terms are the
generic hydroxyl ones, whose equilibrium geometry is not OPC3's, so a consumer
takes water's geometry from the constraints and leaves these terms out.

Rosemary has no divalent ions. `ForceField::divalent_ions_opc3()` compiles the
packaged `divalent-ions-opc3.offxml`: Lennard-Jones parameters and charges of
+2 for monatomic Mg, Ca, Mn, Fe, Co, Ni, Cu, Zn, Sr, Cd, Ba and Hg, to
`append` to Rosemary. They are the 12-6 compromise (CM) set for OPC3 of
[Li, Song, Li and Merz (2020)](https://doi.org/10.1021/acs.jctc.0c00194),
Table 4, chosen because Rosemary's water is OPC3 and because the set lies
between those fitted to hydration free energies alone and to ion-oxygen
distances alone; no 12-6 set reproduces both. The parameters describe ions in
water. A metal bound in a protein site has neither its charge transfer nor its
preferred geometry from them. The rules match only atoms without bonds.

`ForceField::from_file(path)` reads a user-supplied UTF-8 OFFXML file;
`ForceField::from_offxml(xml)` compiles a string. Paths are literal, without
force-field registry resolution or downloads. File-loading errors include the
path. Both entry points use the same compiler as the Rosemary preset.

```rust,no_run
let force_field = kekule_openff::ForceField::from_file("my-forcefield.offxml")?;
# Ok::<(), kekule_openff::Error>(())
```

## Custom OFFXML subset

The root must declare SMIRNOFF `0.3` and `OEAroModel_MDL`. `NAGLCharges`
version `0.3` declares a nonempty `model_file` and a 64-digit SHA-256
`model_file_hash`. `ForceField::charge_model()` exposes an optional identity.
`ChargeMethod::Nagl(&model)` (or plain `&model`) requires an exact model
identifier and checkpoint digest match with a declared handler, including for
library-only inputs; supplying a model to a force field without a NAGLCharges
handler is a `ModelMismatch` error. `ChargeMethod::LibraryOnly` needs no model
and requires complete, charge-conserving LibraryCharges for every molecule.
Missing coverage is an error, even if an unused NAGL handler is declared.
Hexadecimal digests are case-insensitive. Model identifiers are literal strings,
not paths to resolve or download. Other charge methods and implicit overrides
remain unsupported. The Rosemary preset continues to require Ash 1.0.0.

| Handler | Accepted versions | Presence |
| --- | --- | --- |
| Bonds, ProperTorsions | 0.3, 0.4 | Required |
| Angles | 0.3 | Required |
| vdW, Electrostatics | 0.3, 0.4 | Required |
| Constraints, ImproperTorsions, LibraryCharges | 0.3 | Optional |
| NAGLCharges | 0.3 | Optional; inference requires a matching supported bundle |

Absent optional handlers produce no corresponding rules. Missing required
handlers remain errors, including for partial force-field fragments.
`ForceField::append(&other)` appends compiled rules in order, so later matching
rules win within each handler. Both fields must have matching canonical
nonbonded settings; only length conversion roundoff within eight machine epsilons
relative is accepted, retaining the first values. Scales and methods must match
exactly; two NAGL declarations must agree. An absent NAGL declaration
does not erase an existing model. Incompatible composition fails before mutation.
Rule IDs and SMIRKS remain intact; callers should retain source-file provenance.
This supports composition of complete supported documents, not partial handler
fragments or arbitrary replacement of global physics.

Supported attributes may omit their specification defaults: harmonic bonds and
angles, periodic torsions with automatic division factors, Lennard–Jones 12-6
with Lorentz–Berthelot mixing, nonbonded scales, cutoffs, switch widths and
methods. Bonds also accept the equivalent `(k/2)*(r-length)^2` spelling.
The default electrostatic 1–4 scale is exactly `0.833333`; an explicit value is
preserved. Default cutoffs are 0.9 nm, vdW switch width 0.1 nm, and electrostatic
switch width zero. An explicit positive switch width is retained as settings;
this does not claim support for evaluating electrostatic switching.

Version 0.3 vdW accepts only `method="cutoff"` (also the default), mapped to
periodic cutoff and nonperiodic no-cutoff. Version 0.3 electrostatics accepts
`method="PME"` (default) or `"Coulomb"`; PME maps to
`Ewald3D-ConductingBoundary`. The version 0.4 method attributes remain separate;
mixing old and new attribute spellings is rejected. vdW supports cutoff and
no-cutoff settings; electrostatics supports Ewald/Coulomb periodic settings and
Coulomb nonperiodic/exception settings. These describe backend policy; the
validated benchmark energy consumer is still vacuum NoCutoff.

Parameter `id` is optional and represented as an empty source ID when absent.
SMIRKS and the physical parameter values remain required. Cosmetic `name`,
`parent_id`, and `description` attributes are accepted without affecting rule
precedence; unknown attributes are rejected.

Unit expressions support whitespace-independent multiplication/division,
parentheses, signed integer powers, scientific notation, and the existing
energy/length/angle/charge units plus common plural and `nm`, `kcal`, `kJ`, `mol`
aliases. For example, `2*kcal/(mol*angstrom**2)` is accepted. Expressions are
parsed without evaluation of code, limited to 4,096 ASCII bytes, 32 nesting
levels and exponents from −32 through +32. Unknown units, dimensional
mismatches, nonfinite results and unsupported operators fail explicitly.
Fractional-bond-order indexed parameters remain unsupported; valid but unused
`none`/`AM1-Wiberg` and linear-interpolation headers do not trigger QM work.

Six independently generated Toolkit fixtures check every loaded parameter and
nonbonded setting, including legacy headers, defaults, anonymous rules, and
omitted optional sections. See the retired [OFFXML validation](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/VALIDATION.md).

## API and ownership

```rust
use kekule::smiles;
use kekule_nagl::NaglModel;
use kekule_openff::{ChargeMethod, ForceField};

let mut molecule = smiles::to_molecules("CCO")?.remove(0);
molecule.perceive()?;
molecule.add_hydrogens(Default::default())?;
let model = NaglModel::ash()?;
let rosemary = ForceField::rosemary()?;
let parameters = rosemary.parameterize_molecule(molecule, &model)?;
assert_eq!(parameters.charge_sources().len(), 1);

// Library-charged systems need no model.
let sodium = smiles::to_molecules("[Na+]")?.remove(0);
let ion = rosemary.parameterize_molecule(sodium, ChargeMethod::LibraryOnly)?;
assert_eq!(ion.charges().value(), &[1.0]);

// The charges as Kekule partial charges, checked by its charge contract.
let charges = parameters.to_partial_charges()?;
assert_eq!(charges.origins()[0].model().as_str(), "openff.nagl");
# Ok::<(), Box<dyn std::error::Error>>(())
```

NAGL models come from the `kekule-nagl` crate, which this crate depends on
and does not re-export: add `kekule-nagl` to use `NaglModel`. Custom charges
from any other `kekule::charges::ChargeModel` reach a simulation through
`to_mm_system()?.with_charges(..)`; SMIRNOFF itself declares the charge
handlers a force field accepts.

For systems, call `parameterize(topology, charges)` with an `Arc<Topology>`.
Results retain that exact snapshot; reusable definitions are assigned once and
expanded to qualified instance atoms. Dense charge and vdW arrays follow
`topology.atom_ids()` order. Input molecules must already contain all hydrogen
atoms. The engine neither adds atoms nor changes the input topology or its
properties. `ForceField`, `NaglModel`, and results are `Send + Sync`, so one
compiled force field and model can serve concurrent parameterizations.
`ParameterizedTopology::to_partial_charges()` returns the charges as
`kekule::charges::PartialCharges`, with one origin per instance: named
`openff.library` with the instance's `ChargeSource` as its detail and no model
ID, or `openff.nagl` with the model ID and `kekule_nagl::NaglOrigin` that
`kekule-nagl` gives its own charges. `charge_sources()` still gives every instance's `ChargeSource`.

## Errors

Every failure is a `kekule_openff::Error`. `Error::kind()` returns a stable
`ErrorKind` for programmatic handling. The display text is one or two
sentences: the file or molecule definition that failed, such as `Cannot
parameterize molecule definition 2.`, then the detail, such as `Atoms 3 and 5
have no vdW parameter.` Failures inside one molecule of a system name its definition through
`Error::definition()`, and file failures name the file through `Error::path()`.
Failures caused by particular atoms name every such atom through
`Error::atoms()`, as IDs of that definition's molecule or of the molecule passed
in: all atoms with implicit hydrogens or radicals, all atoms of elements outside
the charge model's domain, all atoms a forbidden domain pattern matches, every
atom of the interactions a handler leaves unassigned, and the atoms whose
element, connectivity, or delocalized bonds NAGL features cannot encode. Other
failures name no atom. A `kekule_nagl::NaglError` converts into an `Error`
with the same kind, detail, atoms, path, exceeded bound, and source.
`NaglModel::elements()` and `NaglModel::supports_element()` give the charge
model's element domain, so a host can refuse a molecule before
parameterizing it; a force field's rules can still leave atoms of those
elements unparameterized.
A wrapped lower-level error (I/O, XML, JSON, or a Kekule perception error) is
the source and is available through `Error::get_ref()` for downcasting. The
wrapper's own sentence says what failed at its level, such as `Cannot parse the
SMIRKS pattern of bond parameter "b1".`, and does not repeat the source;
`kekule::diagnostics::ErrorChain` writes the whole chain.

| Kind | Meaning |
| --- | --- |
| `Io` | Reading an OFFXML file or bundle file failed |
| `ForceField` | OFFXML is malformed or outside the supported subset, or a rule matches invalid connectivity |
| `Composition` | `ForceField::append` received incompatible settings or models |
| `Model` | A model bundle is malformed, corrupt, unsupported, or has inconsistent lookup data |
| `ModelMismatch` | The supplied model is not the force field's declared model, or the force field declares none |
| `UnsupportedMolecule` | Implicit hydrogens, radicals, delocalized bonds, or elements, connectivities, or patterns outside the model domain |
| `Unparameterized` | The rules leave an atom or interaction without parameters |
| `Charges` | Library charges are incomplete or do not conserve the formal charge, or a model produced invalid values |
| `Identity` | A lookup hit cannot be mapped onto its entry |
| `ResourceLimit` | A bounded combinatorial search exceeded its limit |
| `Chemistry` | An underlying Kekule perception, matching, or editing operation failed |

Private copies come from `kekule_nagl::prepare_molecule`, the copy NAGL
charges: RDKit-compatible neutral valence-five nitrogen and phosphorus
cleanup, preserving total charge. Parameterization then perceives MDL
aromaticity for SMIRKS assignment, and `kekule-nagl` applies its own pinned
normalization, resonance averaging, and selected SSSR ring features. This is
not a general RDKit sanitization port.

Complete parameters live in a typed `ParameterizedTopology`, with units and
rule IDs/SMIRKS. This avoids encoding angle/torsion identities and multi-term
parameters into unrelated property columns. A future property projection or
potential adapter can consume this result without changing its ownership.

## Assignment semantics

Rules apply in file order; the last matching rule wins. Matching enumerates
tagged tuples, including automorphisms, and canonicalizes handler-specific
symmetry. Every atom, bond, angle and proper torsion must receive parameters.
Improper assignments are optional. `ForceField::label_molecule` does not fail
on what no rule matches: `MoleculeLabels::unassigned()` lists it by handler.
`ForceField::parameterize` does, and `ForceField::parameterize_partially`
returns the parameters without those bonds, angles and proper torsions, beside
an `UnassignedInteractions` that lists them. Automatic torsion divisors still
count the torsions left out, a constraint that takes its distance from a
left-out bond is left out with it, and an atom without vdW parameters or a
charge remains an error. Exhausted SMARTS searches fail explicitly.

Lengths, energies, angles and charges use nm, kJ/mol, radians and e. Bond and
angle energies include the harmonic one-half factor. A Fourier term means
`k / idivf * (1 + cos(periodicity * theta - phase))`. Proper `auto` divisors use
the number of proper paths about the central bond. Each improper produces
three cyclic terms with `auto` divisor 3; **emitted dihedral tuples put the
central atom first**, matching Interchange. Label keys and SMIRKS instead put
it second. Supported improper phases are integer multiples of pi.

Constraints without a distance require a bonded pair and use its assigned
equilibrium bond length. Explicit positive distances may constrain nonbonded
atoms within a molecule, such as the hydrogen pair in water. They neither create
chemical bonds nor change nonbonded exception connectivity.
Constrained bond/angle terms remain available; a future evaluation backend must
choose how to treat constrained degrees of freedom. Explicit pair exceptions
cover shortest graph distances 1, 2 and 3, with independent vdW/electrostatic
scales. All other pairs have scale 1, including pairs between instances.
Nonbonded cutoffs, switching widths, methods and combining rules are retained.

Charge precedence is complete LibraryCharges coverage, then the model's optional lookup
table, then neural inference. A partial library assignment falls back for the
whole molecule. The model receives the prepared private copy; see
`kekule-nagl`'s `CONTRACT.md` for lookup selection and mapping. Library
charges must sum to the formal charge within 1e-6 e. NAGL results receive
the toolkit's uniform total-charge correction. Both lookup and inference
provenance retain the model identifier and original checkpoint SHA-256.
Library provenance retains the matched parameter IDs.

## Model data and native dependencies

Parameterization is Rust CPU code. NAGL bundle loading, features, inference,
and the bundled Ash model live in `kekule-nagl`; see its `CONTRACT.md` for
the supported model configurations and bundle export. The default `ash`
feature enables `kekule-nagl`'s `ash` feature, which `NaglModel::ash()` needs;
disable it to load models only from files. No Python, PyTorch, RDKit, network
access or pickle loading occurs in the Rust runtime, and no InChI
implementation is linked.

## Boundaries and validation

The subsequent two-model end-to-end suite checks Ash 1.0.0 (22 features,
13,944 lookup entries) and OpenFF `0.1.0-rc.2` (21 features, no lookup table).
All **132 cases** pass: 33 externally sourced molecules in both atom orders for
each model. It checks complete parameterization, every valence/vdW value and
multiplicity, system charges, model provenance, input immutability and
rejection of mismatched models; `kekule-nagl` runs the same cases for all
feature columns, direct and assigned charges, and malformed bundles.
Forced-inference tolerance is `1e-6 e`; final-charge tolerance remains `5e-5 e`.
Measured maxima and commands are recorded in the retired [validation report](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/VALIDATION.md).

This implements the Rosemary functional forms, not every SMIRNOFF extension or
NAGL architecture. Unsupported handlers, section versions, parameter attributes,
unit expressions, fractional-bond-order interpolation and virtual sites fail.
The OFFXML's unused AM1-Wiberg defaults do not require AM1 calculations.
Custom OFFXML must satisfy the supported subset above and declare the supplied
model identity. New charge methods and new network architectures require their
own implementations and reference validation.
The runtime supplies parameter assignments. An optional benchmark consumer uses
`potentials` to compare vacuum energies against OpenMM; it is not a dynamics
backend or a public force-evaluation API.
That consumer also validates Cartesian energy gradients, numerical derivatives
and rigid transformations. The 110-molecule panel retains one near-linear
geometry with a documented OpenMM force-regularization discrepancy and a strict
native torsion rotation failure; see the validation report before interpreting
energy parity as evidence of general force-evaluation robustness.

Native regression tests use an unchanged, externally sourced 23-molecule audit
fixture: all rule labels, fixed-H identifiers and all 22 NAGL feature columns.
It was recorded with Rosemary 3.0.0-alpha2b, whose rules for water, sodium and
chloride differ; `tests/fixtures/solvent.json` holds OpenFF's labels, charges and
parameters of the bundled release's water, ions and xenon.
Focused tests cover precedence, constraints, library charge fallback, repeated
instances, topology identity and improper expansion. An optional model test
also checks charges against the archived official observations:

This test runs by default against the bundled Ash model:

```text
cargo test -p kekule-openff --test contracts
```

The two-model suite still needs both exported bundles:

```powershell
$env:KEKULE_OPENFF_MODELS = (Resolve-Path target/openff-models).Path
cargo test --release -p kekule-openff --lib models -- --include-ignored
cargo test --release -p kekule-nagl --lib models -- --include-ignored
```

The original Ash live comparison contains those 23 molecules plus ten independently
retrieved PubChem cases, each in forward and reversed atom order: **66/66 pass**.
It checks fixed-H identifiers, all feature columns, forced neural inference,
lookup/library/inference system charges, every bonded/vdW parameter, torsion
multiplicity and improper energies on three deterministic coordinate sets.
The largest forced-inference error was `2.54e-7 e`; the largest system charge
error was `3.00e-5 e`. The user-approved absolute charge cutoff is `5e-5 e`.
Parameter labels remain exact; numerical parameters use `atol=1e-10, rtol=1e-12`.

The lookup-identity record of the former native InChI adapter is in
`kekule-nagl`'s `CONTRACT.md`.

The retired [validation report](https://github.com/choutkaj/kekule/blob/ead90ca94f66e6b4f3082e5db49d6ddc042cc32c/benchmarks/openff/VALIDATION.md) presents parameter
and energy parity figures, numerical differences, and measured CPU timings.
The panel contains
100 independently selected PubChem molecules and ten prepared PDB protein chains
(up to 2,940 atoms). All 220 atom-order parameterization cases and 660 geometry
energy comparisons pass. Charge error is at most `2.23e-7 e`; total energy error
with identical charges is at most `6.18e-9 kJ/mol`. The recorded strict reports
flag six standalone identifier failures on three proteins above the former InChI
adapter's 1,023-atom limit; that diagnostic no longer exists, and charge
assignment never looked those proteins up.
Charge lookup ignores isotopic masses on a private copy, matching the reference
toolkit while preserving the input graph. The panel does not establish protein
force-field accuracy, periodic electrostatics, forces, or trajectory stability.

There is no molecule size limit. SMIRKS assignment, normalization, resonance
averaging, features, and inference all scale linearly with the molecule, so
large protein chains parameterize like small molecules. The remaining bounds
stop only pathological combinatorial searches, and fail rather than silently
truncate:

- SMIRKS matching per rule: at least 1,000,000 matches, 10,000,000 search
  states, and 16,000,000 candidate pairs, growing by 64 matches, 1,000 states,
  and 64 pairs per atom.
- NAGL lookup mapping, normalization, and resonance averaging: the bounds in
  `kekule-nagl`'s `CONTRACT.md`.

Broader chemical support still needs explicit validation.

See the report for reference execution commands and the historical prerequisite
audit, and [THIRD_PARTY.md](THIRD_PARTY.md) for attribution.
