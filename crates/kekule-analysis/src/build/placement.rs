//! Builder geometry: coordinates for the atoms an edit adds.
//!
//! Geometry is never invented implicitly: a host asks for it on a
//! [`Placement`], a [`TopologyEditor`] draft with the positions of its atoms
//! by draft index. [`start`] takes both from a structure, and [`finish`]
//! publishes the draft with every atom at its placed position:
//!
//! - [`Placement::add_hydrogens`] makes the implicit hydrogens of chosen
//!   atoms explicit at ideal positions, and [`Placement::remove_hydrogens`]
//!   collapses explicit hydrogens back into implicit counts, reporting as
//!   [`hydrogens::add_hydrogens`](kekule_chem::hydrogens::add_hydrogens)
//!   and [`hydrogens::remove_hydrogens`](kekule_chem::hydrogens::remove_hydrogens)
//!   do, by draft index
//!   ([`AddHydrogensReport`](kekule_chem::hydrogens::AddHydrogensReport),
//!   [`RemoveHydrogensReport`](kekule_core::hydrogens::RemoveHydrogensReport)).
//! - After an edit, [`Placement::settle_atoms`] gives each changed atom
//!   its builder hydrogen count ([`builder_hydrogen_count`]) at ideal
//!   positions and its shape's angles between its neighbors, and
//!   [`Placement::settle_bonds`] gives each changed bond its ideal
//!   length, each moving the smaller side ([`SettledAtomsReport`],
//!   [`SettledBondsReport`]). [`Placement::settle_atoms_in_place`]
//!   settles only the hydrogens, every other neighbor held where it stands.
//! - [`Placement::atom_domains`] perceives an atom's [`AtomDomains`] and
//!   [`Placement::free_directions`] gives where a new substituent bonded
//!   with a given order goes; [`atom_domains`] perceives the domains of a
//!   published topology's atom without a draft.
//! - [`Placement::attach_atom`] bonds a new atom to an existing one, in place
//!   of an explicit hydrogen or at the free position nearest a direction
//!   ([`AttachmentSite`]); [`Placement::place_atom`] starts a new molecule
//!   at a point.
//! - [`Placement::attach_fragment`] attaches a [`Fragment`] of the library
//!   ([`build::fragments`](crate::build::fragments)) the same ways, at the
//!   clearest of a few staggered torsions, and [`Placement::place_fragment`]
//!   places one as a new capped molecule at a point.
//! - [`Placement::fuse_fragment`] fuses a ring fragment onto a bond
//!   through its [fusion bond](Fragment::fusion_bond), pairing the double
//!   bonds again ([`FusedFragment`]).
//! - [`ideal_bond_length`] gives the length placement uses for an element
//!   pair and bond order.
//!
//! # Builder valences
//!
//! Reading a file infers hydrogens with the valence model, which counts the
//! hydrogens an atom has. A builder instead gives each atom the hydrogens its
//! element and charge take beside its other bonds, from this table
//! ([`builder_charges`], [`builder_valences`]):
//!
//! | Element | Charge: valences |
//! | --- | --- |
//! | H | 0: 1 |
//! | B | −1: 4; 0: 3 |
//! | C | −1: 3; 0: 4; +1: 3 |
//! | N | −1: 2; 0: 3; +1: 4 |
//! | O | −1: 1; 0: 2; +1: 3 |
//! | F, Cl, Br, I | −1: 0; 0: 1 |
//! | Si | 0: 4 |
//! | P | 0: 3, 5; +1: 4 |
//! | S, Se | −1: 1; 0: 2, 4, 6; +1: 3; +2: 4 |
//!
//! An atom takes the lowest valence at or above the bond orders to its other
//! neighbors plus its radical electrons, and the difference in hydrogens, so
//! a sulfide's sulfur takes none, a sulfonium's one, and a sulfoxide's none.
//! Every state is one the valence model accepts, so a settled structure
//! publishes. Elements outside the table follow the valence model.
//!
//! # Ideal geometry
//!
//! An atom's shape is its number of electron domains: its neighbors, its
//! implicit hydrogens, and the lone pairs that its element's valence
//! electrons, formal charge, radical electrons, and bond orders leave
//! ([`AtomShape`]). Two radical electrons take one domain, so a carbene or
//! nitrene is bent; a single one takes none, so a methyl radical is planar.
//! A neutral three-coordinate nitrogen with single bonds to a
//! boron, carbon, nitrogen, or oxygen that has a multiple bond (an amide,
//! aniline, or pyrrole nitrogen) is conjugated and planar. Elements outside
//! the s and p blocks have no lone pairs here, so their shape follows their
//! neighbors. Up to six domains are supported.
//!
//! New sites keep the ideal angles of the shape toward the atom's existing
//! neighbors. With one neighbor, the first new site is anti to that
//! neighbor's main substituent, a heavy atom preferring the one with the most
//! heavy neighbors, so chains grow anti and substituents stay staggered;
//! trigonal atoms stay in the plane of that substituent, as across a double
//! bond. Lone pairs of a trigonal bipyramid are equatorial; those of an
//! octahedron are trans to each other or to a neighbor. Two opposite
//! neighbors of a trigonal or tetrahedral atom leave the plane of its new
//! sites to a deterministic perpendicular.
//!
//! Placement moves an existing atom only where an operation says so and
//! reports it. Settling moves an atom's hydrogens, the smaller side of a
//! bond, and the sides of an atom's neighbors other than its largest, never
//! a side that lies in a ring with them. An atom with three or more other
//! neighbors, or a hypervalent one with two, fits its whole shape to them,
//! so a sulfur or phosphorus that takes a fifth or sixth domain moves its
//! neighbors onto the trigonal bipyramid or octahedron before its hydrogens
//! take the free sites. Where a ring holds neighbors off the shape, the
//! other neighbors and the hydrogens take the directions clearest of them
//! and of each other instead. Relaxing the result is a separate step.
//!
//! # Names
//!
//! An atom a placement adds joins the residue of the atom it bonds to, named
//! by its element's uppercase symbol and the next free number in that
//! residue, as chemical components name theirs (`C21`, `H31`): one more than
//! the largest number following that symbol in a name of the residue. Names
//! that the template of the residue's component places elsewhere are
//! skipped, as are the terminal hydrogen names readers bond by convention
//! (`H1` to `H3` of a peptide's `N`), so that a reader does not bond the atom
//! where its name says. A hydrogen takes the first free name the template
//! gives a hydrogen on its heavy neighbor instead (`HA` on a `CA`, `HB2` and
//! `HB3` on a `CB`), or a free terminal name that readers bond to that atom.
//! The template is the one of [`Placement::with_components`], else the
//! bundled one. An atom without a residue gives its new neighbors none. A
//! new molecule gets a chain and a residue `UNL` of its own; a fragment
//! placed alone is named as [`Fragment`] describes (pyridine `N1`, `C2`, …;
//! hydrogens `H2`; `H21`, `H22`). [`Placement::next_atom_name`] and
//! [`Placement::rename_atom`] apply the same rule to existing atoms. Names
//! are label and author atom names alike, and the host may rename.
//!
//! ```
//! use kekule::{smiles, structure::{Structure, Positions}};
//! use kekule::build::placement::{self, Placement};
//! use kekule::hydrogens::AddHydrogensOptions;
//! use kekule::math::Point3;
//!
//! // Ethanol's heavy atoms, then its hydrogens placed in one draft.
//! let topology = smiles::read("CCO")?;
//! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.153, 0.0, 0.0), Point3::new(0.2, 0.135, 0.0)])?;
//! let structure = Structure::new(topology, positions)?;
//! let (mut draft, mut points) = placement::start(&structure);
//! let atoms = draft.atom_indices().collect::<Vec<_>>();
//! let report = Placement::new(&mut draft, &mut points)?
//!     .add_hydrogens(atoms)?;
//! assert_eq!(report.added.len(), 6);
//! let (ethanol, _) = placement::finish(&structure, draft, &points)?;
//! assert_eq!(ethanol.atom_count(), 9);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # Settling atoms
//!
//! [`Placement::settle_atoms`] treats each atom as follows:
//!
//! - It takes its builder hydrogen count from its element, charge, and the bond
//!   orders to its other neighbors ([`builder_hydrogen_count`]), not from the
//!   hydrogens it has: methane charged +1 loses one. Hydrogens are added or
//!   deleted to reach it, those that stay keep their identity, and none stays
//!   implicit. Outside the builder's states the valence model gives the count
//!   from the same bonds.
//! - When it has two other neighbors whose angle is more than 5° off the
//!   one of its shape (180° linear, 120° trigonal, 109.47° tetrahedral),
//!   the smaller side of the two, by atoms, turns about it to that angle:
//!   a carbon made sp is straight, and a straight one made sp² or sp³
//!   bends in a deterministic plane. When both sides lie in a ring with
//!   it, nothing turns, and the entry reports it.
//! - When an s- or p-block atom has three or more other neighbors, or
//!   two on a trigonal bipyramid or an octahedron, its whole shape fits
//!   them, its lone pairs on their own sites (equatorial on a trigonal
//!   bipyramid, trans on an octahedron). The neighbor of the largest
//!   side, by atoms, stays, and each other neighbor more than 5° off its
//!   site turns onto it with its side. Neighbors whose sides lie in a
//!   ring with it stay, and when one is off its site the entry reports
//!   it; the other neighbors then turn to within 1° of the directions
//!   clearest of the held ones, of each other, and of the hydrogens and
//!   lone pairs.
//! - All its hydrogens move to the free sites of its shape
//!   ([`placement`](crate::build::placement)), at the element pair's
//!   bond length, from its other neighbors and lone pairs alone.
//!   No hydrogen comes nearer another neighbor or hydrogen than the
//!   shape's smallest angle (90° on a trigonal bipyramid or an
//!   octahedron) less 5°. When its sites would, as beside neighbors a
//!   ring holds off them, the hydrogens move with the lone pairs to the
//!   directions clearest of the neighbors and of each other, and past
//!   what the lone pairs leave, of the neighbors alone; a ring may hold
//!   the neighbors where no direction keeps that angle, and the
//!   hydrogens then take the clearest there are. Three neighbors a ring
//!   holds in a plane leave a hydrogen normal to it, and two leave two
//!   hydrogens mirrored about it.
//! - At a stored stereocenter, neighbors drawn flat turn, and its
//!   hydrogen goes, the way the stored configuration requires; a
//!   configuration the atoms already contradict is left as it is.
//!
//! The hydrogens of an atom are explicit hydrogens singly bonded to it alone; a
//! hydrogen that is another atom's is left to it. New hydrogens join their
//! atom's residue under the next free names. No other atom moves, and bond
//! lengths stay; [`Placement::settle_bonds`] sets them.
//!
//! # Fusing a ring
//!
//! [`Placement::fuse_fragment`] decides three things:
//!
//! Bond orders: the double bonds of the fragment's Kekulé structure pair
//! its π atoms again over the fused ring, together with each bond atom
//! whose fragment atom is π and that has no other multiple bond. The
//! pairing that includes the most bond atoms wins, then the one that
//! keeps the bond's order, then the one that keeps the most fragment
//! double bonds. So a fused benzene ring is aromatic on an aromatic bond
//! whatever its Kekulé order, and turns a cyclohexane bond into the
//! aromatic bond of tetralin when both its atoms have two hydrogens to
//! give up. No other existing bond changes. The represented stereo of a
//! shared double bond is dropped and listed in
//! [`TopologyEditor::pruned_stereo`]; stereo that puts the ring's two
//! bonds trans is refused.
//!
//! Hydrogens: each bond atom gives up one for each unit of bond valence
//! it gains. The explicit hydrogen nearest its new ring bond, when nearer
//! than a free site, takes the bond's place in represented stereo and is
//! deleted; otherwise an implicit hydrogen is taken. Further hydrogens
//! come from the implicit count first, then from the explicit hydrogens
//! nearest the new bond. Fixed counts follow as in
//! [`TopologyEditor::add_bond`], even at atoms this draft added. The new
//! atoms keep the fragment's hydrogens.
//!
//! Geometry: the fragment keeps its coordinates, with the midpoint of its
//! fusion bond on the bond's midpoint and the two bonds aligned. Its turn
//! about the bond lays each bond atom's new ring bond along one of that
//! atom's hydrogens or free sites, or halfway between the two atoms' best
//! ones, so a ring fused onto an aromatic bond lies in the plane, away
//! from the existing ring. Of the turns that align within 10° of the best
//! and keep the new atoms 2 Å from the atoms around them, the one that
//! crowds them least within 3 Å wins; when none keeps clear, 15° steps
//! are tried too and the clearest is taken. Both ways round the fusion
//! bond are tried, and for a fragment without represented stereo also its
//! mirror image through the plane of the fusion bond and the ring's
//! center, so cyclohexane on cyclohexane gives trans-decalin. At a stored
//! stereocenter only turns that realize its configuration count, even at
//! a center drawn flat. With the same bond orders, the library's
//! coordinates and the fusion bond's first fragment atom merging into
//! the bond's first atom win ties. Every new atom joins the residue of
//! the bond's first atom, or else of its second, under the next free
//! names.

mod domains;
mod draft;
mod fragments;
mod fusion;
mod lengths;
mod names;
mod reports;
mod sites;
mod valences;

pub use domains::{atom_domains, ideal_bond_length, AtomDomains, AtomShape};
pub(crate) use domains::{
    domain_input, implicit_hydrogen_count, models_lone_pairs, perceive_domains, DomainCounts,
};
pub use draft::{finish, start, Placement};
pub use fragments::{Fragment, FragmentKind};
pub(crate) use fusion::{
    default_fusion_bond, fusion_dropped, fusion_orders, single_heavy_neighbor, FusionEnd,
    FusionOrders,
};
pub(crate) use names::{fragment_names, residue_names, NameAllocator};
pub(crate) use reports::{
    degenerate_neighbors, fragment_atom_without_hydrogen, fusion_at_hydrogen,
    fusion_atom_without_hydrogen, fusion_bond_order, hydrogen_count_overflow, hydrogen_limit,
    invalid_direction, invalid_valence, no_free_position, no_movable_branches, not_double_bond,
    not_replaceable_hydrogen, not_ring_fragment, ring_bond, shared_fusion_bond, stereo_hydrogen,
    stereo_placement, trans_fusion_bond, unknown_bond_length, unknown_fragment,
    unsupported_geometry,
};
pub use reports::{
    AttachedAtom, AttachedFragment, AttachmentSite, FusedFragment, PlacedFragment, SettledAtom,
    SettledAtomsReport, SettledBond, SettledBondsReport,
};
pub(crate) use sites::{
    clearance, clearest_sites, fit_shape, free_sites, perpendicular, smallest_angle, unit,
    Rotation, SiteQuery,
};
pub(crate) use valences::builder_max_valence;
pub use valences::{builder_charges, builder_hydrogen_count, builder_valences};

#[cfg(doc)]
use kekule_core::topology::TopologyEditor;
