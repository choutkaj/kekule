//! Bond orders, formal charges and hydrogen counts perceived from 3D
//! coordinates.
//!
//! A format such as XYZ, or a ligand of a PDB entry that has no component
//! template, states atoms and positions but no bond orders or charges.
//! [`infer_bond_orders`] reads the most plausible ones from the geometry
//! without changing the molecule, [`assign_bond_orders`] returns a new
//! topology with them, and [`assign_listed_bond_orders`] one with them on
//! listed atoms. Each is an explicit operation: nothing in Kekule runs
//! it unasked. XYZ and mmCIF or PDB interpretation offer it as an option that
//! is off by default.
//!
//! ```
//! use kekule::bond_orders::{assign_bond_orders, BondOrderOptions};
//! use kekule::math::Point3;
//! use kekule::molecule::{Atom, BondOrder, Element};
//! use kekule::topology::{Rewrite, TopologyEditor};
//! use kekule::structure::Positions;
//!
//! // Formaldehyde with its hydrogens, every bond drawn single.
//! let mut editor = TopologyEditor::new();
//! let carbon = editor.add_atom(Atom::new(Element::C))?;
//! let oxygen = editor.add_atom(Atom::new(Element::O))?;
//! let carbonyl = editor.add_bond(carbon, oxygen, BondOrder::Single)?;
//! for _ in 0..2 {
//!     let hydrogen = editor.add_atom(Atom::new(Element::H))?;
//!     editor.add_bond(carbon, hydrogen, BondOrder::Single)?;
//! }
//! let positions = Positions::from_angstrom(vec![
//!         Point3::new(0.0, 0.0, 0.0),
//!         Point3::new(1.21, 0.0, 0.0),
//!         Point3::new(-0.55, 0.94, 0.0),
//!         Point3::new(-0.55, -0.94, 0.0),
//!     ])?;
//!
//! let (molecule, _) = editor.finish()?;
//! let Rewrite { topology: assigned, report: assignment, .. } =
//!     assign_bond_orders(&molecule, &positions)?;
//! assert_eq!(assigned.bond(carbonyl).unwrap().order(), BondOrder::Double);
//! assert!(assignment.issues.is_empty());
//! assert!(assignment.alternatives.is_empty());
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! # What is assigned
//!
//! The molecule supplies elements and connectivity. Every single, double and
//! triple bond between two non-metal atoms is assigned an order of one to
//! three, and each of those atoms a formal charge of −1, 0 or +1 (−2 for an
//! oxide or sulfide that only metals hold) and a count of implicit
//! hydrogens. Hydrogen atoms count as they are; whether the model has all,
//! some or none of its hydrogens is a [`HydrogenCompleteness`], detected by
//! default.
//!
//! Metals take no part. A bond to a metal keeps its order, so coordination
//! stays coordination, and a donor atom whose bonds to metals are dative
//! takes the charge of its anion where its valence asks for one: a
//! carboxylate oxygen, a thiolate, a halide, an oxide. No radical is ever
//! assigned. An atom that fits no valence of the valence model is reported as
//! [`BondOrderIssue::AtomUnresolved`] and left neutral.
//!
//! Protonation in solution is not perceived. Where hydrogens are missing,
//! each group takes the neutral form its geometry fits, an amine rather than
//! an ammonium and an acid rather than its anion, unless only a charge gives
//! every atom a valence, as in a quaternary ammonium, a nitro group or a
//! pyridinium. [`BondOrderOptions::total_charge`] constrains the sum.
//!
//! # Method
//!
//! Assignment minimizes a penalty that is a sum over atoms and bonds.
//!
//! A bond's penalty depends on its order and its length. Each pair of
//! elements has a range of double-bond lengths and a longest triple bond,
//! from the tables of Allen et al. and the ideal coordinates of the wwPDB
//! Chemical Component Dictionary, with the covalent radii of Pyykkö and
//! co-workers for pairs without one. A length outside the range of an order
//! costs the square of its distance in standard errors of 0.04 Å. A double
//! bond also pays for torsions about it that are far from planar.
//!
//! An atom's penalty depends on the sum of its bond orders, and is the
//! lowest over its formal charge and hydrogen count. It adds the
//! plausibility of the charge (an ammonium is cheap, a carbocation dear, an
//! anion cheap on an acid's oxygen or at a metal), the cost of hydrogens the
//! model lacks, and the fit of its geometry: an atom with a multiple bond is
//! planar, an atom with four neighbors is not, a saturated atom's bonds are
//! no shorter than single bonds are, and a saturated carbon has neither wide
//! angles nor a flat ring of six about it. A nitrogen may hold five bonds
//! while searching where it has a terminal oxygen, sulfur or nitrogen, and
//! the result is then written with separated charges, as the valence model
//! requires: a nitro group is `[N+](=O)[O-]`.
//!
//! The minimum is exact. Bonds that can only be single divide the atoms into
//! groups, and each group is solved by a dynamic programme over its bonds in
//! breadth-first order, whose state is the valence that each atom with
//! undecided bonds still receives. The states held at once are bounded by
//! [`BondOrderOptions::max_search_states`], so a result is the optimum or the
//! call fails with a [`ChemistryError`](crate::diagnostics::ChemistryError)
//! of kind [`Limit`](crate::diagnostics::ChemistryErrorKind::Limit); a fused aromatic system
//! of a hundred atoms holds some thousands. Ties resolve by atom and bond
//! order, so the result is deterministic.
//!
//! The alternatives and a stated total charge need assignments other than
//! the cheapest, and those are searched no wider than they can matter. The
//! search knows from each state the lowest penalty still to come, so it
//! drops what cannot end within the margin, and a total charge is sought
//! within a slack of the cheapest assignment that grows until the cheapest
//! assignment found is provably the cheapest there is. A total charge far
//! from every plausible one therefore costs the most, up to the limit.
//!
//! Where hydrogens are atoms, they and the valence model nearly decide the
//! result, and geometry chooses among the assignments that fit them; its
//! weight is then a tenth. Where they are missing, geometry decides alone,
//! and the result is as good as the coordinates.
//!
//! Where hydrogens are atoms but some may be missing
//! ([`HydrogenCompleteness::Incomplete`]), an oxygen without one whose only
//! neighbor is a carbon is a hydroxyl group if that carbon stands as a
//! saturated one, and an anion's if it is flat. Where every other hydrogen
//! is an atom, such an oxygen is read as an alkoxide unless
//! [`BondOrderOptions::hydroxyl_hydrogens_added`] says that the model
//! lacks the hydrogens of hydroxyl groups.
//!
//! # Ambiguity
//!
//! Resonance forms are one result: among assignments with the same hydrogens
//! on every atom and the same total charge, the one that fits the lengths
//! best is returned and the others are not listed. Assignments that differ in
//! some atom's hydrogens or in the total charge, such as a tautomer, are
//! listed as [`BondOrderAssignment::alternatives`] when their penalty is
//! within [`BondOrderOptions::ambiguity_margin`] of the best.
//!
//! A multiple bond between two carbons is disputed where its length and the
//! shape of its atoms disagree: it is short while the other bonds of both
//! carbons stand as a saturated carbon's do, it is triple while the bonds
//! of neither carbon are in line, or it is 1.48 Å or longer between carbons
//! that lie flat. Deposited models have all three, and the coordinates
//! cannot tell such a model from the molecule it shows. Where hydrogens are
//! missing, the assignment with every disputed bond single is listed
//! whatever its penalty
//! ([`BondOrderAlternative::without_disputed_bonds`]).
//!
//! Three rules weigh what errors of deposited coordinates most often turn
//! into another molecule, and only where atoms take implicit hydrogens. A
//! bond of 1.48 Å or more between two carbons outside a ring of up to eight
//! atoms is single unless both carbons need a multiple bond. A double bond
//! from a carbon to a nitrogen without another neighbour costs a penalty of
//! 1, and one to a carbon without another neighbour a penalty of 3: an
//! amine and a methyl group are far more common than an imine and a
//! methylidene group. A carbon and an oxygen bonded to nothing else are
//! carbon monoxide where their distance allows a triple bond, up to 1.20 Å.
//!
//! # Accuracy
//!
//! `docs/bond-order-perception.md` reports the comparison with every
//! component of the Chemical Component Dictionary. With hydrogens, 99.9 %
//! of the components without a metal have the dictionary's bond orders and
//! charges up to resonance from ideal coordinates and 99.8 % from deposited
//! model coordinates. Without hydrogens, 97 % have them from ideal
//! coordinates; from model coordinates as many as their bond lengths are
//! accurate, 96 % where those are within 0.02 Å of the ideal ones and 79 %
//! overall.
//!
//! # References
//!
//! - F. H. Allen, O. Kennard, D. G. Watson, L. Brammer, A. G. Orpen and
//!   R. Taylor, *J. Chem. Soc., Perkin Trans. 2* 1987, S1–S19: bond lengths.
//! - P. Pyykkö and M. Atsumi, *Chem. Eur. J.* 2009, 15, 186–197 and
//!   12770–12779; P. Pyykkö, S. Riedel and M. Patzschke, *Chem. Eur. J.*
//!   2005, 11, 3511–3520: covalent radii.
//! - J. Wang, W. Wang, P. A. Kollman and D. A. Case, *J. Mol. Graph. Model.*
//!   2006, 25, 247–260: bond types by minimizing valence penalties, the idea
//!   of the atom penalties here.
//! - P. Labute, *J. Chem. Inf. Model.* 2005, 45, 215–221, and M. Hendlich,
//!   F. Rippmann and G. Barnickel, *J. Chem. Inf. Comput. Sci.* 1997, 37,
//!   774–778: bond orders of ligands from lengths and planarity.
//! - Y. Kim and W. Y. Kim, *Bull. Korean Chem. Soc.* 2015, 36, 1769–1777,
//!   implemented as xyz2mol by J. H. Jensen and in RDKit as
//!   `rdDetermineBonds`: bond orders from connectivity, hydrogens and the
//!   total charge. It is the comparison column of the benchmark; no code of
//!   it is used here.

mod assignment;
mod bonding_distance;
mod geometry;

pub use assignment::{
    assign_bond_orders, assign_bond_orders_with, assign_listed_bond_orders,
    assign_listed_bond_orders_with, infer_bond_orders, infer_bond_orders_with, AssignedAtom,
    AssignedBond, BondOrderAlternative, BondOrderAssignment, BondOrderIssue, BondOrderOptions,
    HydrogenCompleteness, DEFAULT_BOND_ORDER_AMBIGUITY_MARGIN,
    DEFAULT_BOND_ORDER_MAX_SEARCH_STATES,
};
#[doc(hidden)]
pub use assignment::{assign_sites, hydrogen_declaration, kept_valence, SiteAtom, SiteBond};
#[doc(hidden)]
pub use bonding_distance::{
    beyond_bonding_distance, covalent_bonding_radius, within_bonding_distance,
    COVALENT_BOND_TOLERANCE_ANGSTROM, FALLBACK_COVALENT_RADIUS_ANGSTROM,
    MIN_COVALENT_BOND_DISTANCE_ANGSTROM,
};
pub(crate) use geometry::{
    assign_orders_from_geometry, GeometryAlternative, GeometryAssignment, GeometryAtom,
    GeometryBond, GeometrySettings,
};
