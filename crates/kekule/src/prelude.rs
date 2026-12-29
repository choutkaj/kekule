//! Common foundational types for small examples and interactive use.
//!
//! The prelude is intentionally small: the topology, its editor, molecules
//! and parts, and the structure that holds a topology with coordinates. It
//! is the only module that repeats items exported elsewhere. Format APIs,
//! identifiers, and algorithms remain available through their focused
//! modules.
//!
//! ```
//! use kekule::prelude::*;
//! use kekule::math::Point3;
//!
//! let mut editor = TopologyEditor::new();
//! let carbon = editor.add_atom(Atom::new(Element::from_symbol("C").unwrap()))?;
//! let oxygen = Atom::new(Element::O).with_hydrogens(ImplicitHydrogens::Fixed(1));
//! let oxygen = editor.add_atom(oxygen)?;
//! editor.add_bond(carbon, oxygen, BondOrder::Single)?;
//! let (topology, _): (Topology, _) = editor.finish()?;
//! let (_, bond): (_, &Bond) = topology.bonds().next().unwrap();
//! assert_eq!(bond.order(), BondOrder::Single);
//! let molecule: Molecule<'_> = topology.molecule(0).unwrap();
//! assert_eq!(molecule.atom_count(), 2);
//!
//! let positions = Positions::from_angstrom(vec![Point3::new(0.0, 0.0, 0.0), Point3::new(1.43, 0.0, 0.0)])?;
//! let structure = Structure::new(topology, positions)?;
//! assert_eq!(structure.atom_count(), 2);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```

pub use crate::molecule::{Atom, Bond, BondOrder, Element, ImplicitHydrogens};
pub use crate::structure::{Positions, Structure};
pub use crate::topology::{Molecule, Topology, TopologyEditor};
