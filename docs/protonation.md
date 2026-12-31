# Protonation of macromolecular residues

mmCIF and PDB interpretation gives each residue read with a component
template the protonation state that the model and the source support. It
never changes chemistry without a report issue (`diagnostics::Issue`). The code is in
[residue bonds](../crates/kekule-io/src/formats/residue_bonds.rs),
[protonation](../crates/kekule-io/src/formats/residue_bonds/protonation.rs), and the
readers' [bond resolution](../crates/kekule-io/src/formats/macromolecular/connectivity.rs).

## Candidates

A residue's candidates are its template and the template's protonation
variants. The bundled library derives the neutral histidine tautomers
(`NE2-protonated`, `ND1-protonated`) and the carboxylic acids protonated on
their other oxygen (`ASP` on `OD1` with `HD1`, `GLU` on `OE1` with `HE1`).
The chosen variant's bond orders replace the template's, except where the
source states a bond as aromatic: localization orders those bonds from the
chosen state's charges and hydrogens.

Bonds to other residues take the place of hydrogens: a peptide bond replaces
the amine's leaving `H2`, a disulfide cysteine's `HG`. A bond first fills a
valence that the template leaves open, and replaces a hydrogen only when none
is left. The amide cap `NH2` is the amino group, a nitrogen with two hydrogens
and one bond still to make: bonded to the last residue's carbon it keeps both
hydrogens and no charge, with the hydrogens in the model or without. A methyl
group given as a residue of its own (`74C`, the methyl radical) keeps three.
The caps whose template is a whole molecule give up a hydrogen: `ACE` and
`FOR` the one on the carbonyl carbon, `NME` one of the amine's. Metal coordination to
another residue takes the place of one hydrogen on an acid, a thiol, an
aromatic ring nitrogen, or a cationic nitrogen: zinc-bound cysteine is a
thiolate, and histidine bound through `NE2` carries its ring hydrogen on
`ND1`. A carboxylate bound through either oxygen keeps its template.
Amines and amides with a neutral template, alcohols, and water keep their
hydrogens: adenine's `N6` bound to magnesium stays `NH2`. Each atom that
gives a hydrogen is reported (`HydrogenReplacedByCoordination`).

A bond to another residue can also come to an atom whose template leaves no
hydrogen to give. The residue is then the product of the bond's formation, and
is reported (`LinksExceedTemplate`):

- A carbon opens a double or triple bond by one order, first one to oxygen or
  sulfur, then one to nitrogen, then another. A ketone or aldehyde that a
  serine added to is the hemiketal, a nitrile the imidate.
- Any other atom takes the charge, +1 or -1 from its template's, that its
  bonds allow. The boron of a boronic acid bound to a serine takes -1.

## The companion dictionary's variants

The wwPDB Protonation Variants Companion Dictionary lists the states of the
20 standard amino acids as components of their own, such as `HIS_LFOH_DHD1`.
A [component dictionary file](component-dictionary.md) gives them as variants
of their amino acid, `HIS` with the variant `LFOH_DHD1`:

| Code | State |
| --- | --- |
| `LL` | Within a chain |
| `LSN3`, `LEO2`, `LEO2H` | At the N terminus (ammonium), at the C terminus (carboxylate, carboxylic acid) |
| `LFOH`, `LFZW` | Free, as the uncharged acid and amine, or as the zwitterion |
| `D` and an atom | Without that hydrogen: `DHD1` is the histidine with its hydrogen on `NE2` |
| `RNH1` | Arginine's other resonance form |

They are for programs that need a stated form. Readers do not choose among
them, with or without the file: they derive the same states from the
residue's hydrogens and bonds, starting from its template and the bundled
library's variants, which take precedence. `LFOH_DHD1` is that library's
`NE2-protonated` and `LFOH_DHE2` its `ND1-protonated`. Read back from their
own atoms and hydrogens without charges, 160 of the 198 variants of the
release of 2026-12-18 get the companion's charges and bonds. Of the others,

- 30 are anions of alcohols, thiols, phenol, and indole. A model without
  such a hydrogen usually leaves it out rather than states an anion, so
  readers need a stated charge or a coordinated metal;
- 6 are arginine's `RNH1`, which reads as the equivalent form with +1 on
  `NH2`;
- 2 are proline fragments cut out of a chain, `LL` and `LEO2`, whose nitrogen
  has no neighbour before it and reads as a chain's first.

Three things differ from the companion's own entries. It states linking atoms
that lost their leaving group with -1 for the open valence; the variants have
0. It draws the histidine with its hydrogen on `ND1` with separated charges;
the variant has none. It marks no leaving atoms; the variants have those of
their amino acid.

Writers make the same choice for each residue they leave to its template,
with the component library readers use (`components` of the write
options). The mmCIF writer states the bonds of a residue that readers would
protonate otherwise. PDB states coordination only as `LINK` records from the
source's provenance, so a residue whose variant depends on unstated
coordination fails to write (`DictionaryBondConflict`) unless omitted.

## Residues with hydrogens

Hydrogens decide when the model has them on heteroatoms, or has hydrogens
and the template places none on its heteroatoms. The candidate that fits
best lacks the fewest hydrogens, then changes the fewest charges, then
gives the most stated charges by its own hydrogens or a resonance form;
ties go to the template, then the variants in order.

- A hydrogen beyond the template's first fills the place of a template heavy
  atom the residue lacks: `HO5'` of a 5' end without phosphate replaces `P`.
  Any further hydrogen adds +1 on an atom with single bonds, or on a ring,
  imine, or amidine nitrogen.
- A hydrogen the model lacks deprotonates a strong acid: a carboxylic,
  phosphoric, phosphonic, or sulfonic acid, or a sulfate.
- A cationic nitrogen with at least its neutral count of hydrogens is the
  neutral base: lysine's `NZ` with two hydrogens, or arginine lacking one
  guanidinium hydrogen, whose double bond moves to that nitrogen. One whose
  neutral form has no hydrogen there is the neutral base without any, as an
  imidazolium's `ND1` without `HD1`.
- Any other hydrogen the model lacks is missing from the model: on a phenol,
  a thiol, an alcohol, water, or a nitrogen without any of its hydrogens.
  The atom keeps its template charge and takes hydrogens by valence
  (`HydrogensMissing`). A stated charge or metal coordination deprotonates a
  phenol or a thiol.
- A template charge the atom's bonds and hydrogens cannot hold, as heme's
  `O2A` -1 with `H2A`, takes the nearest allowed charge towards zero.
- Changed charges and a chosen variant are reported
  (`ProtonationFromHydrogens`), with the atoms left charged.

A residue whose hydrogens fit no candidate, as with one on a carbonyl
oxygen, fails to read. A template of the caller's component dictionary does
not apply to it instead, nor to a residue with more hydrogens on a carbon than
the template leaves room for: it reads as it does without the dictionary, and
is reported (`DictionaryHydrogensUnmatched`).

Hydrogens with zero occupancy, in a residue whose heavy atoms have
occupancy, are not read (`ZeroOccupancyHydrogens`). A source whose
occupancies are all zero states none and keeps its hydrogens. A hydrogen and
a deuterium within 0.6 Å of each other are alternates of one site, as in
neutron structures, when their alternate locations differ or their
occupancies sum to at most one. At different alternate locations, the
selected location holds the site. Otherwise the one with the larger
occupancy stays, the deuterium on a tie. The other is reported as an
omitted alternate location (`AlternateLocationOmitted`).

Hydrogens no template names bond by name where convention places them, with
`BondEvidence::HydrogenName`: `H1`-`H3`, `HT1`-`HT3`, and `HN1`-`HN3` on a
peptide's `N`; `HO5'` and `H5T` on a nucleotide's `O5'`, `H3T` and `HO3*` on
its `O3'`. A hydrogen a variant names bonds as the variant does. Other
hydrogens bond to the nearest heavy atom (`HydrogenAttachedByDistance`).
A template bond to a hydrogen beyond bonding distance of its other atom, and
within bonding distance of another heavy atom of its residue, is left out and
reported (`HydrogenBeyondTemplateBond`); without another bond, the hydrogen
bonds to the nearest heavy atom. A hydrogen that ends with more
than one bond, as when its name places it on one atom and a record bonds it
to another, is reported (`HydrogenWithSeveralBonds`). Hydrogens that
placement adds take these names only where they bond as named.

## Residues without hydrogens

Residues without hydrogens on their heteroatoms, read with a dictionary
template, take an assumed state:

| Group | State |
| --- | --- |
| Carboxylic, phosphoric, phosphonic, or sulfonic acid, sulfate | One -1 per acidic hydroxyl, not below the template's charge on it |
| Free amine of a true N terminus, as a free amino acid's | Ammonium, +1 |
| Lysine, arginine, and other bases | As the dictionary |
| Histidine | Neutral, hydrogen on `NE2` |
| Thiol, phenol, hydroxyl | Neutral |

Acid groups take their pH 7 state in every residue, ligands included. An
acid oxygen the template already charges keeps that charge, as heme's
`O2A` and `O2D`. Residues of polymer templates, in a chain or alone, also
take the ammonium of a true N terminus and the variant that charges the
fewest atoms. So a C-terminal histidine stays neutral, and a free amino acid
is the zwitterion. A variant that gives the stated charges by its own
hydrogens or a resonance form comes first: a histidine stated with `NE2` +1
is the imidazolium. Other ligands take nothing else. One issue per structure counts
the residues with an assumed state by component.
Force-field residues, whose names state their protonation, take their
template's state. Coordination then takes the place of a hydrogen the state
leaves.

## Chain ends and gaps

A polymer residue's linking atoms are a peptide's `N` and `C` and a
nucleotide's `P` and `O3'`. A linking atom without a bond to the next
residue is at a gap when the polymer's sequence has residues past it. The
mmCIF `_entity_poly_seq` and the PDB `SEQRES` records give the sequence.
Without one, a modelled residue next to it is one: at the next label
sequence number of an mmCIF asym, or the next residue of a PDB run, which
`TER` records and changes of chain or segment end. A polymer residue
numbered lower than the one before it, or of another linkage, also ends a
run unless a link joins the two. At such a break, a true
end on either side, as `OXT` before it or `H1`-`H3` after it, ends both
residues.

The model's terminal atoms end a chain whatever the sequence says: an extra
hydrogen on `N` (`H1`-`H3`, `HT1`-`HT3`, `HN1`-`HN3`), `OXT` or `HXT`, and
`H5T`, `H3T`, or `HO5'`. Without them, an atom at a gap without hydrogens
keeps the hydrogens it has when bonded: an `N` after a gap is an amide with
one fixed hydrogen, not an ammonium. With hydrogens, its charge follows
them. Each gap is reported, and a `C` at a gap lacks no `OXT`. A neighbour
the sequence lists but the model lacks, as an expression tag or a disordered
loop, is `PolymerNeighbourUnmodelled`; one the model places beyond bonding
distance is `PolymerLinkMissing`.

PDB readers match each chain's modelled residues to its `SEQRES` names,
keyed by the chain letter. `TER` records and jumps in residue numbers split
them into segments, and each segment matches a run of the sequence: by one
residue-number offset where one fits every segment, else at its earliest
run, with a lone first residue at its last place before the next segment
and the last segment at its last run. Where no runs fit every name, as in a
mutant, places where at most a tenth of the residues differ still match:
by one offset where every segment has a number, else in order. A cap at
either end of the chain that the sequence does not list, as `ACE` or
`NME`, takes the place next to the residue it caps. Each polymer residue
takes its place in the sequence as its label sequence number, and each such
chain is a polymer entity of the provenance, whose monomers are the `SEQRES`
names. A sequence that places no residues is reported
(`SequenceNotPlaced`), and its chain's residues keep their record order.

The PDB writer writes `SEQRES` for a chain whose sequence has residues the
model lacks or that a chain break opens inside, with the residues' names
where the provenance's entity gives them and `UNK` elsewhere. A letter that
several chains share gets none, since readers would join their sequences. It writes
sequenced residues as `ATOM` records, also one a chain break leaves a
molecule of its own. Each hierarchy chain holding amino acids or
nucleotides ends with `TER` after its last polymer residue, so ligands
bonded to the chain, such as retinal, are no part of it. A sequenced
`HETATM` residue without a polymer template or a linking atom also follows
the `TER`, since readers cannot place it. The mmCIF writer writes `_entity_poly_seq`, and numbers a chain without
sequence numbers from 2 when its first linking atom is at a gap. It names a
chain without a label, as a PDB chain with a blank chain column, by the
first of `A`, `B`, and so on that no other chain uses.

## Atoms the residue lacks

Template heavy atoms a residue lacks are reported (`AtomsMissing`), and
their bonded atoms take hydrogens by valence. A nucleotide without its
whole 5' phosphate is a 5'-hydroxyl terminus and is not reported. A leaving
atom that nothing replaces at a chain end, such as the `OXT` of a C terminus
or the `OP3` of a 5' phosphate, is reported (`TerminalAtomMissing`). Its
bonded atom takes no hydrogen for it: its implicit hydrogens are fixed, so a
carboxyl terminus without `OXT` stays an open carbonyl rather than becoming
an aldehyde. The mmCIF and PDB writers write these fixed counts as they are,
since readers fix them again.

## Charges

A charge the source states (`_atom_site.pdbx_formal_charge`, PDB columns
79-80) that differs from the derived one applies after the state is chosen.
It is kept only where the atom holds it at a valence its element allows
with that charge:

- When another resonance form of the atom's conjugated or aromatic group
  gives it, the double bond moves to that form before any hydrogen is added,
  and the charges are kept (`StatedChargeResonance`). Examples are -1 on an
  aspartate's `OD1`, +1 on an arginine's `NH1` or `NE`, +1 on a histidine's
  `NE2`, and -1 on a phosphate's `P=O` oxygen.
- A double bond between a stated cation and a stated anion becomes single,
  as in charge-separated DMSO, phosphate, and sulfate
  (`StatedChargeResonance`).
- Otherwise, in a residue without hydrogens, the charge sets the atom's
  hydrogen count within its valence (`StatedChargeKept`): +1 on a
  carboxylate oxygen is kept as `-OH2+`. A gap is no bond here, so `N` +1
  after a gap is an ammonium with three hydrogens. In a residue with hydrogens, the
  charge is kept only with the hydrogens the model has, and no hydrogen is
  added for it: a stated phenolate lacks no hydrogen.
- Any other charge, such as -2 on a hydroxyl oxygen or +1 on a serine's
  `OG` with its one hydrogen, is replaced by the derived one
  (`StatedChargeRejected`).

A stated 0 in a residue without hydrogens is no evidence, since files
without charges write 0 for every atom. Nonzero stated charges stay
evidence. The PDB writer leaves the charge columns of neutral atoms blank, as
wwPDB files do. It writes `0` only for the neutral atoms of a residue that
readers would charge, or report as unstated, without it: a residue whose
hydrogens leave its state open, a lone atom or metal without a template, or an
atom that its bonds or the dictionary would charge.

Both writers compare each charge with the one their reader derives. A
charge the reader would change, such as that of a neutral lysine `NZ`
without hydrogens, fails to write under strict chemistry
(`ChargeNotReadBack`). Otherwise it is written and reported
(`WriteOmission::FormalCharges`).

A template charge the dictionary states as unknown, such as the iron of
heme or of iron-sulfur clusters, is read as zero and reported
(`TemplateChargeUnknown`).

A residue without a template takes stated charges, then the charges of the
block's own `_chem_comp_atom` table, then those of the complete Chemical
Component Dictionary, then the charges its bonds imply
(`ChargesFromBonds`). An atom with more bonds than its neutral valence takes
the charge that makes its valence valid, +1 before -1, and an onium centre
takes +1 rather than a hydrogen. One singly bonded terminal chalcogen or
boron neighbour of either takes -1 with it, as the oxygen of DMSO drawn with
a single bond and one oxygen of a nitro group. A residue of one
atom, or one holding a metal, that nothing gives charges is reported
(`TemplateMissing`).

The dictionary's charges (`components::DictionaryCharges`, from the
dictionary's entries modified up to 2026-11-13) cover every component with
a charged atom or one whose charge it states as unknown. They apply to a
residue whose component has no template in the caller's library, the bundle,
or the caller's [component dictionary file](component-dictionary.md), whose
template states the same charges with the bonds:

- Atoms match by name and element. A residue with a heavy atom the entry
  does not name takes none of its charges, and is reported
  (`DictionaryAtomsUnmatched`). Atoms the residue lacks need no match.
- An atom takes its dictionary charge when neither the source nor the
  block's `_chem_comp_atom` table states a charge for it and no model
  hydrogen bonds it, whatever the other atoms state. So tris without
  hydrogens is the ammonium, and with two hydrogens on its nitrogen it is
  the amine. A stated 0 counts, unlike in a templated residue without hydrogens, so a
  written neutral amine reads back as one: writers check the charges
  readers derive only for templated residues.
- A charge the atom's bonds cannot hold does not apply, as -1 on a chloride
  that distances bond to gold. The atom's charge follows from its bonds.
- An unknown charge, such as that of many metals, is read as 0
  (`TemplateChargeUnknown`).
- The charges applied, and those that do not fit, are reported
  (`ChargesFromDictionary`).

The table holds charges only: bonds still come from the file or from
distances. A component the dictionary states as neutral has no entry, and
reads as before.

The dictionary states each component's state, so its charges are stated
states. As in a templated residue, only the acid hydroxyls it leaves neutral
take their pH 7 state: in a residue without hydrogens whose bonds state
their orders, a carboxylic, phosphoric, phosphonic, or sulfonic acid
hydroxyl at 0 takes -1, and the residue counts in `ProtonationAssumed`.
Betaine, a cation with a carboxylic acid in the dictionary, reads as the
zwitterion. Without stated orders, as when distances give the bonds, a
hydroxyl and a carbonyl oxygen look alike, and acids keep the dictionary's
state.
