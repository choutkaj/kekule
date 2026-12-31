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
//!   [`hydrogens::add_hydrogens`](crate::topology::hydrogens::add_hydrogens)
//!   and [`hydrogens::remove_hydrogens`](crate::topology::hydrogens::remove_hydrogens)
//!   do, by draft index
//!   ([`AddHydrogensReport`](crate::hydrogens::AddHydrogensReport),
//!   [`RemoveHydrogensReport`](crate::hydrogens::RemoveHydrogensReport)).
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
//! let topology = smiles::read("CCO", &Default::default())?.topology;
//! let positions = Positions::from_nm([Point3::origin(), Point3::new(0.153, 0.0, 0.0), Point3::new(0.2, 0.135, 0.0)])?;
//! let structure = Structure::new(topology, positions)?;
//! let (mut draft, mut points) = placement::start(&structure);
//! let atoms = draft.atom_ids().collect::<Vec<_>>();
//! let report = Placement::new(&mut draft, &mut points)?
//!     .add_hydrogens(atoms, AddHydrogensOptions::default())?;
//! assert_eq!(report.added.len(), 6);
//! let (ethanol, _) = placement::finish(&structure, draft, &points)?;
//! assert_eq!(ethanol.atom_count(), 9);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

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
pub(crate) use names::{fragment_names, residue_names, NameAllocator, ResidueNames};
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
use crate::topology::TopologyEditor;
