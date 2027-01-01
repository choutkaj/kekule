# Stereo support contract

`Molecule` stores explicit stereochemical assertions. Source notation belongs to
format documents; CIP descriptors are derived perception; spatial coordinates
belong to `Structure`. Candidate detection does not prove that a center is
stereogenic. CIP assignment does not invent an unasserted configuration.

| Operation | Supported contract |
| --- | --- |
| Represented geometry | Tetrahedral centers, double bonds, cumulenes, and atropisomeric axes on a single bond. A cumulene with an odd number of double bonds (`C/C=C=C=C/C`) has cis/trans (E/Z), stored on its middle bond with the chain's ends as focus atoms; an allene or longer even cumulene has an axis (M/P), stored at its middle atom with one reference carrier per end. Each end needs two distinct substituents, and no chain bond may be aromatic. An allene needs no ring smaller than eight atoms, so cycloocta-1,2-diene has an axis and cyclohexa-1,2-diene none. An odd cumulene needs no ring smaller than its chain's atoms plus ten: 14 for a butatriene, 16 for a hexapentaene. Its E form must bridge opposite sides of the straight chain, and the medium-ring cyclic butatrienes made so far, 1,2,3-cyclononatriene (Angus and Johnson, J. Org. Chem. 1984) and 1,2,3-cyclodecatriene (Moore and Ozretich, Tetrahedron Lett. 1967), are Z (Johnson, Chem. Rev. 1989, 89, 1111). No smaller E ring is reported, and the limit errs on the large side. Marks at a cumulene in a smaller ring are dropped and reported, as at a small-ring alkene |
| Cumulene input | SMILES `@`/`@@` and `@AL1`/`@AL2` at an allene's middle atom, read as OpenSMILES orders the ends' neighbors; directional marks at both ends of an odd cumulene; Molfile wedges and hashes from an allene end to its substituents, the drawing lifted out of the page as the mark says; 3D coordinates. An odd cumulene reads as a double bond does: the dihedral between the ends' substituents must be at least 5° from 90°. An allene reads as an axis does: the dihedral must be at least 5° from 0° and from 180°. Every pair of substituents across the chain must agree. `@AL` at an atom that is no allene's middle, `@` or `@@` at another atom inside a cumulated chain, and `@TH` at an allene's middle fail the input. A mark at a chain that has no stereo (`C=[C@]=CC`, an end with two methyls) is dropped and reported as an issue |
| SMILES ring-bond marks | The two ends of a ring bond state one direction. A mark at one end is read from its own atom. Two equal marks (`C\C=C/1OC(=C(O)C/1=O)C`) are the bond's one symbol, from the opening atom to the closing one, as OpenSMILES 3.4 asks of a symbol given twice and as the wwPDB Chemical Component Dictionary writes them; `/1` with `\1` is the form of OpenSMILES 6.3, each mark relative to its own atom. In both, the opening mark decides. RDKit 2026.03.3 reads the closing mark from the closing atom in both, so it gives the opposite configuration for equal marks |
| Molfile wedge input | Wedge, hash, and wavy marks on single and aromatic bonds; a mark on an aromatic bond means the same whichever Kekulé structure localization picks |
| Stereogenic centers | Terminal O, S, Se and Te ligands of a P, As, Sb, S, Se or Te center that differ only by bond order, charge 0/−1 or one hydrogen or metal are one ligand, so phosphates, phosphonates, phosphinic and sulfinic acids and their anions have no stereocenter there; phosphorothioates, isotope labels, sulfoxides and sulfinate esters keep theirs. A nitrogen is a stereocenter only where it cannot invert: at the bridgehead of a small cage whatever its neighbors (Tröger's base, 2-quinuclidone), at another bridgehead or in a three-membered ring without a conjugated neighbor (a lactam nitrogen of a ring fused into a macrocycle flattens and inverts), or with four non-hydrogen ligands (quaternary ammonium, N-oxide); a protonated amine (`R3NH+`) exchanges its hydrogen and follows its neutral amine. Bridgeheads of a small cage invert only together, so achiral cages (quinuclidine, DABCO, norbornane, adamantane) have no stereocenters there |
| Stereo from coordinates | Read from unit bond directions, so bond lengths and scale do not matter. An explicit protium counts as a hydrogen, not a neighbor, wherever three other neighbors place the center, so a center reads alike with and without explicit hydrogens and hydrogens added to a flat drawing decide nothing; deuterium and tritium are neighbors. A center with four atom neighbors takes the configuration of their arrangement, the sign of the volume their directions span, which must be at least a quarter of a regular tetrahedron's and closer to tetrahedral than to square planar (τ4 ≥ 0.5); so does a bicyclo[1.1.0]butane bridgehead, which lies outside its ligands' tetrahedron. A center with three atom neighbors must lie at least 5° out of their plane; a double bond's dihedral must be that far from 90° and an axis's from 0° and 180°, with every pair of substituents across the bond agreeing, in Molfile drawings too. Otherwise the coordinates give none and an asserted configuration stands. Coordinates give no configuration the others fix, as interpretation drops such marks (Stray source marks), so a molecule has one canonical SMILES whether read from coordinates or from SMILES. Opt-in axis inference needs two distinct substituents at each end, so biphenyl has no axis |
| CIP assignment | Complete supported assertions using ordered sequence rules and local rooted-digraph auxiliary descriptors; R/S, r/s, E/Z, sequential cis/trans, M/P, and m/p as appropriate. An allene is M or P as IUPAC 2013 P-93.5.1.1 sets out: seen along the chain, the turn from the higher-ranked substituent at the near end to the one at the far end; (R)-penta-2,3-diene is (M). An odd cumulene is E or Z by the ranks at its ends; both rank auxiliary branches. `assign_cip_descriptors` installs all descriptors or none; `assign_rankable_cip_descriptors` installs those it can rank and reports the other elements with the reason, including any whose ranking rests on one of them |
| CIP in mancude rings | A duplicate atom in a fully conjugated ring takes the mean atomic number of its possible double-bond partners (IUPAC P-92.1.4.4), so a label does not depend on the drawn Kekulé structure or on where a delocalized ring charge is drawn (pyridinium, pyrylium and its S/Se/Te analogues, tropylium, cyclopentadienide); an exocyclic double bond, such as a ring C=O, is outside the ring's conjugation and its duplicate is the real atom |
| Unknown configuration | Preserved as unknown; no specified CIP descriptor is inferred from it |
| Enhanced groups | Absolute, OR, AND, Relative, and Racemic membership, which may span molecules; relative membership does not become an absolute configuration |
| Isomeric and canonical SMILES | Tetrahedral, double-bond and cumulene stereo (allenes as `@`/`@@` at the middle atom, odd cumulenes as directional marks at the ends), isotope labels, disconnected component projections, and tetrahedral and allene groups through CXSMILES |
| SMARTS stereo | Tetrahedral and directional double-bond predicates, Boolean stereo expressions, and enhanced tetrahedral group matching; see the [current dialect](../crates/kekule-chem/src/query/dialect.md) |
| V2000/V3000 Structure output | Coordinate-consistent tetrahedral, double-bond, cumulene, and atropisomer stereo, an allene as a wedge or hash from one end; validation uses coordinates rounded to the emitted precision; with 3D coordinates, a wedge or hash also gives the configuration in the xy projection, as a reader that drops z sees it, wherever some marked bond can |
| SMILES and Molfile E/Z input | Directional marks and coordinates, flat or 3D, specify E/Z only at a stereogenic double bond; an aromatic bond, or one whose endpoint bears two equivalent substituents (`C/C(C)=C/C`, `C/C=C1/CCCCC1`), has none, and the SMILES interpretation report names a marked one; at a cumulene they specify the E/Z of an odd one and nothing at an even one, whose marks are dropped and reported |
| Stray source marks | A configuration a SMILES `@` or `@@`, a Molfile wedge or a V3000 `CFG` parity asserts at an atom that is no stereocenter by the rules above (a phosphate phosphorus, an inverting or protonated amine nitrogen, a norbornane or adamantane bridgehead, an atom with two equivalent ligands) is dropped and named in the interpretation report, so one molecule has one canonical SMILES; so is a directional mark without a partner across a double bond that can have E/Z. Unknown configurations, axes and centers outside the stereo model stay. Conflicting wedge marks are reported and give no configuration; conflicting SMILES directional marks at a double bond fail, except where one of its atoms has no other neighbor, as a carbonyl oxygen, since such a bond has no configuration and the marks belong to the double bonds next to it. A SMILES `@` or `@@` at an atom that a multiple bond leaves with fewer than four neighbors (`CC=[C@@]1CCCCC1`) is dropped and named too: seen from the other side of the plane it is its own opposite. At both atoms of the bond it is the cis/trans notation OpenSMILES 6.3 proposes and fails, and it fails at any other atom with fewer than four neighbors, where a hydrogen may be missing |
| Unrepresentable wedge stereo | A wedge at an atom with a zero-order or dative bond or more than four neighbors, or next to several candidate axes, is dropped, and the interpretation report names the lost stereo |
| Molfile chiral flag | An unset flag leaves a flat drawing's configurations absolute, and the interpretation report names the ungrouped specified elements the flag would make relative; 3D coordinates specify absolute configurations whatever the flag |
| Specified E/Z Structure output | Supplied coordinates must encode the assertion; conflicting or degenerate drawings fail explicitly |
| Molfile output of an unasserted alkene | Crossed/either syntax at a bond that can have E/Z prevents a nondegenerate drawing from inventing specified E/Z; rereading may introduce an explicit unknown element |
| Geometry-free Molfile output | Specified E/Z requires a Structure; the writer does not synthesize a layout |
| V3000 atom CFG input | Tetrahedral parity 1/2 and unknown 3; CTfile carrier order puts hydrogen last, including explicit hydrogen rows |
| V3000 enhanced atropisomer groups | Axis endpoint `ATOMS` convention, with unambiguous membership; tetrahedral and axial members may share a group. An allene is a member through its middle atom |
| Hydrogen collapse | Carrier remapping preserves valid stereo assertions, IDs, and groups |
| Chemistry edits | Once the edits are complete, stored stereo that the local candidate rules or the full symmetry analysis admitted before them and refuse after them is pruned and reported, however far away the edit was: a carbonyl carbon, an alkene end made cumulated, a cumulene whose chain a bond order or a deleted atom breaks or lengthens, an allene end given a second methyl, an atropisomer axis whose ring an element edit makes symmetric or whose bond stops being a trigonal single bond, the center of `[2H]C[C@H](C)O` with its deuterium gone; the edit itself stands. A focus the edits leave in no valence state its element and charge allow loses its stereo too, as a carbinol carbon whose C–O bond was made double keeping its hydrogen; the edits between two checks are not judged one by one, so a sulfoxide made a sulfonium oxide in one draft keeps it, in either order of its edits. Stereo the rules refused before stays (an acyclic amine nitrogen), as does stereo while the valence cannot be perceived; a new bond at a lone pair takes its place, attached by placement too, a deleted substituent hands its place to the implicit hydrogen it leaves (`F[C@](C)(Cl)CC` without its methyl is `F[C@H](Cl)CC`), and a center that gains or loses its implicit hydrogen trades it with a lone pair |
| Symmetry cleanup | `cleanup_stereo` removes and reports tetrahedral and double-bond assertions the full symmetry analysis proves non-stereogenic, such as a redundant assertion stated through an editor; a relative group is compared as one relationship, and a group keeps its other members |
| Stereo restated from coordinates | `state_coordinate_stereo` keeps every assertion and group: an ungrouped or absolute element the coordinates contradict is inverted; a relative group's members invert together when the coordinates contradict all its configured members, and the group is reported, unchanged, when they contradict some and agree with others; each focus left unasserted that the coordinates define gains an ungrouped element; unknown configurations and flat geometry change nothing |
| Placement at a stored center | Adding hydrogens, attaching in a hydrogen's or lone pair's place, fusing rings, and settling realize the stored configuration where the placement decides it, as at a center drawn flat; coordinates that already contradict it stay as found. An allene or cumulene end is trigonal: its existing substituents fix the one free direction, and the result is checked as a double bond's is |

V2000 cannot preserve enhanced groups and rejects them. Automatic Molfile version
selection promotes group-bearing structures to V3000. V3000 collections cannot
encode double-bond group members or ambiguous endpoint membership. A group that
spans molecules is read and written as one group.

Isomeric and canonical writers preserve tetrahedral Absolute, AND, OR, and
Relative groups using CXSMILES `a`, `&`, `o`, and `r` fields. They reject axial
stereo, explicit unknown configurations, unsupported group-member geometries,
quantitative Racemic groups, and multiple independent Relative groups. A global
`r` flag shields unrelated specified centers with explicit absolute membership.
Canonical output preserves supported stereo and isotopes, is invariant under
atom numbering, and normalizes simultaneous inversion within a non-absolute
group. It rejects an AND, OR, or relative group that spans molecules: each
molecule's share would be inverted on its own, and equal molecules could be
numbered in input order. Interpretation drops configurations at atoms and double bonds that
are not stereogenic (see Stray source marks above); isomeric writers emit the
stereo the molecule holds. `cleanup_stereo` removes redundant assertions stated
otherwise, as through an editor or a subset that cuts a substituent.
Canonical SMILES and canonical tautomers read stereo without what
`cleanup_stereo` removes, so a topology and its cleaned copy identify alike.
CIP descriptors label each stated configuration, the ones cleanup removes
included; the elements cleanup keeps have the same descriptors either way.
Ordinary SMILES writing rejects stereo assertions.
Directional bonds must reconstruct exactly the asserted alkene configurations;
unrepresentable partial assignments fail rather than inventing stereo.

Molfile output preserves unknown tetrahedral and double-bond configurations, but
rejects unknown axes. Molfile input can retain an axis declared unknown by a wavy
member. Source support and export support are distinct contracts.

Alkylidenecycloalkane axes (`CC=C1CCC(C)CC1`), helicenes, planar chirality,
and square-planar/trigonal-bipyramidal/octahedral coordination stereo need
additional represented geometry types. Atropisomeric axes are read where a
source states them; no rule decides whether a biaryl's barrier makes it a
stereo axis. Unsupported source assertions reject
the whole input when they cannot be preserved, including other supported centers
in the same input. Wildcard/query atoms are a separate syntax/model boundary.

Assignment limits are explicit. The default expansion depth is 64 and the node
bound is 100,000 per ligand or auxiliary graph. Depth and node exhaustion are
errors, never ties or evidence of nonstereogenicity. Failed assignment leaves the
caller's perception unchanged. Callers requiring different bounds must
select them explicitly and handle failure.

These contracts are enforced by focused regressions and format round trips; the
optional [scientific benchmark](../benchmarks/README.md) compares complete outputs
with RDKit. Finite testing does not establish universal chemical completeness.
