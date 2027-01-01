# mmCIF alternate locations

`MmcifDocument` preserves atom-site rows, labels, occupancies, coordinate-model
numbers and other source categories. Interpretation selects coordinates without
changing this document. Alternate-location choices and source lines belong to the
interpretation report; canonical `Structure` and `StructureSet` keep their existing roles.

## Representative models

The default `AltLocPolicy::HighestOccupancy` chooses a complete alternative
for each residue that has one. Unlabelled atoms are shared. It does not independently choose
each atom's highest-occupancy row.

The score is the arithmetic mean of labelled-atom occupancies. Shared atoms do not
contribute. Missing occupancies contribute zero and produce a report issue; the
stored occupancy remains missing. Explicitly linked residue groups use the mean
of their residue scores. Without declared combinations, neighbouring polymer
residues whose link atoms (`C` and `N`, or `O3'` and `P`) both have
alternatives of the same labels are linked the same way, so one label is chosen
along the run and the chain stays bonded; in 7LPM, residues chosen apart took
B, A and C and broke the chain. A residue an override or a group names is not
linked. Equal scores choose the lexically smallest alternative
identifier. This avoids favouring alternatives merely
because they have more atoms.

Completeness is relative to the source atom names for the same chemical component,
not a promise that all chemically expected atoms were experimentally observed.
An alternative missing sites present in another alternative of that component is
excluded and reported while the residue has a complete one. Where every
alternative is incomplete, as in 2VB1 where each lacks hydrogens the other has,
the one that lacks the fewest heavy atoms is read, then the best by score. It
gives its own atoms and the unlabelled ones; atoms that exist only under another
label are not read, and a report issue names them.
Exact selection of an incomplete alternative reads it the same way. This is the
default because the choice is still one alternative the source models and the
report says what it lacks, while the alternative is a file that cannot be read.
Atoms are never borrowed from a different label to complete it. Alternative component
identities at a numbered residue position are mutually exclusive; they can produce
separate structures but may be incompatible with a shared-topology structure set.

Source occupancies are site fractions, not probabilities of whole structures.
Independent residue choices do not establish global physical compatibility or a
thermodynamic distribution. Labels shared across distant residues do not by
themselves establish correlation. See the [wwPDB occupancy definition](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Items/_atom_site.occupancy.html)
and [alternate-conformation relationships](https://mmcif.wwpdb.org/docs/tutorials/intro/atom.htm).

## Residues that are alternatives as a whole

Some alternatives are whole residues: 4BD0 models an inhibitor with label `A`
(occupancy 0.67) and a sulfate with label `B` (0.33) at one place, and many
entries put a water with one label where a side chain's other conformation
lies. Such a residue has a single label, so within the residue there is
nothing to choose. Reading both gives atoms that overlap.

A ligand, ion or water whose atoms all carry one label is therefore left out
when atoms of another label that are kept lie at its place: within 2.2 Å of
one of its atoms other than hydrogens, in the same coordinate model. Atoms
that are not bonded do not come this close, and the oxygens of a hydrogen
bond stay 2.4 Å apart. Where several such residues overlap each other, those
of one label stay: the label the policy prefers, then the label whose
residues are most occupied on average, then the first by label, with the tie
reported as for alternatives within a residue. Each residue left out is
reported as `ResidueAlternativeOmitted`, with the residue kept at its place,
and has an entry in the report's alternate locations with the reason
`ResidueOmitted`, which names the residue kept at its place, that residue's
component, and the kept label; the entry has the omitted residue's component,
no selected label, and its source lines as omitted.

The rule does not apply to residues of polymers and oligosaccharides, whose
bonded neighbours lie at bonding distance whatever their labels, nor where the
source declares its combinations (`_atom_sites_alt_gen`). Residues without a
label are never left out: two partly occupied waters that the source does not
label as alternatives are both read, however near they lie. A labelled residue
with a place of its own is read whatever its label, as before.

An override or a group of an `AltLocSelection` that names the residue reads
it as the selection says, and the residues of another label at its place give
way to it. Setting `overlapping_residues_kept` reads every such residue. The label each kept atom had is in the provenance
(`AtomProvenance::selected_alternate_location`); atoms without a label have
none.

## Explicit choices

`SelectLabel("A".into())` requires A at every residue with alternatives, while
retaining shared atoms. `PreferLabel("A".into())` falls back to occupancy ranking
where A cannot be used. `ErrorOnAlternateLocations` rejects even a single labelled
site. For more control, set the other fields of `AltLocSelection`:

- `policy` applies to residues without an override.
- `overrides` maps source residue identities to exact labels.
- `groups` links residues that must use one common label. Overlapping groups are
  united; contradictory exact choices fail.
- `source_conformation` selects a supplied `_atom_sites_alt_gen.ens_id` combination.

`block.alternate_locations()` inventories available labels and residue identities
before selection. Identities include the coordinate model, asymmetry identifier,
sequence namespace and insertion code. Without sequence identifiers, the source
occurrence and component identify the residue. Label identifiers take precedence;
author identifiers are the fallback. A misspelled identity or a group spanning
coordinate models fails instead of silently selecting something else.

When `_atom_sites_alt_gen` supplies combinations, interpretation considers those
combinations across each coordinate model, subject to user overrides and groups.
It does not synthesize additional combinations. A declared combination must cover
every disordered residue in the model to be usable. Its labels may cover several
non-overlapping parts of a residue. Without such metadata or explicit groups,
selection uses residue-sized groups and makes no claim about unknown correlations.

`report.alternate_locations` records the selected labels, available labels,
selection reason and selected/omitted source lines for the selected coordinate
model. `report.issues` records missing occupancies and incomplete
alternatives, and one issue counts the rows of other alternate locations that
are not read. `AltLocDecision::missing_atoms` lists what a chosen alternative
lacks. All source rows remain validated, even in unselected models.

## Structure sets

`interpret_structure_set` creates one geometry per deposited coordinate model, applying
the altloc policy within each. A file with one coordinate model produces one
geometry, whether or not it has alternate locations. No A/B expansion occurs.

`StructureSetInterpretOptions::conformations`, set to
`Some(vec![policy_a, policy_b])`, makes `interpret_structure_set` read every selected coordinate model once per
alternate-location policy, one geometry per model and policy, models first and
policies in the order given. It permits repeated policies and selecting several
alternatives of the same source model. Each geometry must produce the same atom identities, chemistry, connectivity and
compatible topology layout. Changed chemistry or atom sets produce an error;
atoms are never padded or discarded to force compatibility. Occupancy is retained
on selected atoms and never converted into weights.

Dense atom and hierarchy order follow the first source occurrence of each site,
so selecting another alternative does not itself reorder identities. True source
model ordering differences remain subject to the existing structure set checks.

The API contract lives beside [alternate-location types](../crates/kekule-io/src/formats/macromolecular/altloc.rs)
and [structure set interpretation](../crates/kekule-io/src/formats/macromolecular/structure_set.rs).
