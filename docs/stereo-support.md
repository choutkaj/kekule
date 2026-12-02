# Stereo support contract

`Molecule` stores explicit stereochemical assertions. Source notation belongs to
format documents; CIP descriptors are derived perception; spatial coordinates
belong to `Structure`. Candidate detection does not prove that a center is
stereogenic. CIP assignment does not invent an unasserted configuration.

| Operation | Supported contract |
| --- | --- |
| Represented geometry | Tetrahedral centers, single double bonds, and atropisomeric axes on a single bond |
| Molfile wedge input | Wedge, hash, and wavy marks on single and aromatic bonds; a mark on an aromatic bond means the same whichever Kekulé structure localization picks |
| CIP assignment | Complete supported assertions using ordered sequence rules and local rooted-digraph auxiliary descriptors; R/S, r/s, E/Z, sequential cis/trans, M/P, and m/p as appropriate |
| CIP in mancude rings | A duplicate atom in a fully conjugated ring takes the mean atomic number of its possible double-bond partners (IUPAC P-92.1.4.4), so a label does not depend on the drawn Kekulé structure or on where a delocalized ring charge is drawn (pyridinium, pyrylium and its S/Se/Te analogues, tropylium, cyclopentadienide); an exocyclic double bond, such as a ring C=O, is outside the ring's conjugation and its duplicate is the real atom |
| Unknown configuration | Preserved as unknown; no specified CIP descriptor is inferred from it |
| Enhanced groups | Molecule-local Absolute, OR, AND, Relative, and Racemic membership; relative membership does not become an absolute configuration |
| Isomeric and canonical SMILES | Tetrahedral and ordinary double-bond stereo, isotope labels, disconnected component projections, and supported tetrahedral groups through CXSMILES |
| SMARTS stereo | Tetrahedral and directional double-bond predicates, Boolean stereo expressions, and enhanced tetrahedral group matching; see the [current dialect](../crates/kekule/src/query/dialect.md) |
| V2000/V3000 Structure output | Coordinate-consistent tetrahedral, double-bond, and atropisomer stereo; validation uses coordinates rounded to the emitted precision; with 3D coordinates, a wedge or hash also gives the configuration in the xy projection, as a reader that drops z sees it, wherever some marked bond can |
| SMILES and Molfile E/Z input | Directional marks and coordinates, flat or 3D, specify E/Z only at a double bond eligible before symmetry analysis; an aromatic bond, or one whose endpoint bears two identical terminal ligands (`C/C(C)=C/C`), has none, and the SMILES interpretation report names a marked one; directional marks at both ends of a cumulene with an odd number of double bonds (`C/C=C=C=C/C`) fail the input, since its cis/trans is not represented, unless an end bears two identical terminal ligands |
| Stray source marks | A wedge that marks no stereocenter or axis, and a directional mark without a partner across a double bond that can have E/Z, are dropped and named in the interpretation report, as RDKit ignores them; conflicting wedge marks are reported and give no configuration; conflicting SMILES directional marks fail |
| Unrepresentable wedge stereo | A wedge at an atom with a zero-order or dative bond or more than four neighbors, or next to several candidate axes, is dropped, and the interpretation report names the lost stereo |
| Molfile chiral flag | An unset flag leaves a flat drawing's configurations absolute, and the interpretation report names the ungrouped specified elements the flag would make relative; 3D coordinates specify absolute configurations whatever the flag |
| Specified E/Z Structure output | Supplied coordinates must encode the assertion; conflicting or degenerate drawings fail explicitly |
| Molfile output of an unasserted alkene | Crossed/either syntax at a bond that can have E/Z prevents a nondegenerate drawing from inventing specified E/Z; rereading may introduce an explicit unknown element |
| Geometry-free Molfile output | Specified E/Z requires a Structure; the writer does not synthesize a layout |
| V3000 atom CFG input | Tetrahedral parity 1/2 and unknown 3; CTfile carrier order puts hydrogen last, including explicit hydrogen rows |
| V3000 enhanced atropisomer groups | Axis endpoint `ATOMS` convention, with unambiguous membership; tetrahedral and axial members may share a group |
| Hydrogen collapse | Carrier remapping preserves valid stereo assertions, IDs, and groups |
| Chemistry edits | Once the edits are complete, stored stereo that the local candidate rules or the full symmetry analysis admitted before them and refuse after them is pruned and reported, however far away the edit was: a carbonyl carbon, an alkene end made cumulated, the center of `[2H]C[C@H](C)O` with its deuterium gone; the edit itself stands. A focus the edits leave in no valence state its element and charge allow loses its stereo too, as a carbinol carbon whose C–O bond was made double keeping its hydrogen; the edits between two checks are not judged one by one, so a sulfoxide made a sulfonium oxide in one draft keeps it. Stereo the rules refused before stays (an acyclic amine nitrogen), as does stereo while the valence cannot be perceived; a new bond at a lone pair takes its place, attached by placement too, a deleted substituent hands its place to the implicit hydrogen it leaves (`F[C@](C)(Cl)CC` without its methyl is `F[C@H](Cl)CC`), and a center that gains or loses its implicit hydrogen trades it with a lone pair |
| Symmetry cleanup | `cleanup_stereo` removes and reports tetrahedral and double-bond assertions the full symmetry analysis proves non-stereogenic, such as a redundant assertion read from a source; a relative group is compared as one relationship, and a group keeps its other members |
| Stereo restated from coordinates | `state_coordinate_stereo` keeps every assertion and group: an ungrouped or absolute element the coordinates contradict is inverted; a relative group's members invert together when the coordinates contradict all its configured members, and the group is reported, unchanged, when they contradict some and agree with others; each focus left unasserted that the coordinates define gains an ungrouped element; unknown configurations and flat geometry change nothing |
| Placement at a stored center | Adding hydrogens, attaching in a hydrogen's place, fusing rings, and settling realize the stored configuration where the placement decides it, as at a center drawn flat; coordinates that already contradict it stay as found |

V2000 cannot preserve enhanced groups and rejects them. Automatic Molfile version
selection promotes group-bearing structures to V3000. V3000 collections cannot
encode double-bond group members or ambiguous endpoint membership. Absolute groups
may be partitioned across connected components. Cross-component OR/AND relations
are rejected because molecule-local ownership cannot represent their relationship.

Isomeric and canonical writers preserve tetrahedral Absolute, AND, OR, and
Relative groups using CXSMILES `a`, `&`, `o`, and `r` fields. They reject axial
stereo, explicit unknown configurations, unsupported group-member geometries,
quantitative Racemic groups, and multiple independent Relative groups. A global
`r` flag shields unrelated specified centers with explicit absolute membership.
Canonical output preserves supported stereo and isotopes, is invariant under
atom numbering, and normalizes simultaneous inversion within a non-absolute
group. It does not remove chemically redundant source stereo assertions;
`cleanup_stereo` does.
Ordinary SMILES writing rejects stereo assertions.
Directional bonds must reconstruct exactly the asserted alkene configurations;
unrepresentable partial assignments fail rather than inventing stereo.

Molfile output preserves unknown tetrahedral and double-bond configurations, but
rejects unknown axes. Molfile input can retain an axis declared unknown by a wavy
member. Source support and export support are distinct contracts.

Allene and longer cumulene axes, extended cumulene E/Z, helical and planar
chirality, and square-planar/trigonal-bipyramidal/octahedral coordination stereo
need additional represented geometry types. Unsupported source assertions reject
the whole input when they cannot be preserved, including other supported centers
in the same input. Wildcard/query atoms are a separate syntax/model boundary.

Assignment limits are explicit. The default expansion depth is 64 and the node
bound is 100,000 per ligand or auxiliary graph. Depth and node exhaustion are
errors, never ties or evidence of nonstereogenicity. Failed assignment leaves the
previous installed perception intact. Callers requiring different bounds must
select them explicitly and handle failure.

These contracts are enforced by focused regressions and format round trips; the
optional [scientific benchmark](../benchmarks/README.md) compares complete outputs
with RDKit. Finite testing does not establish universal chemical completeness.
