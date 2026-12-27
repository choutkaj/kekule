//! SMIRNOFF parameter assignment for Kekule.
//!
//! [`ForceField::rosemary`] compiles the bundled Rosemary force field. Its
//! partial charges come from LibraryCharges and from any
//! [`ChargeModel`](kekule::charges::ChargeModel): Rosemary declares the Ash
//! NAGL model, which `kekule_nagl::NaglModel::ash` loads, so a complete
//! OpenFF parameterization needs no external files.
//!
//! ```
//! use kekule::smiles;
//! use kekule_nagl::NaglModel;
//! use kekule_mm::openff::ForceField;
//!
//! let mut molecule = smiles::to_molecules("CCO")?.remove(0);
//! molecule.perceive()?;
//! molecule.add_hydrogens(Default::default())?;
//! let atoms = molecule.atom_count();
//! let model = NaglModel::ash()?;
//! let parameters = ForceField::rosemary()?.parameterize_molecule(molecule, &model)?;
//! assert_eq!(parameters.charges().value().len(), atoms);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! For systems, [`ForceField::parameterize`] takes a shared topology and
//! parameterizes each reusable definition once. Charges come from complete
//! LibraryCharges, then the [`ChargeMethod`]: a charge model, charges the
//! caller supplies, or none, for library-charged systems. There is no
//! molecule size limit: work grows linearly with the molecule, and bounded
//! searches only stop pathological patterns.
//!
//! Parameterization consumes explicit-hydrogen molecules. It prepares private
//! copies with [`kekule::perception::prepare`] as OpenFF NAGL reads a
//! molecule that RDKit sanitized, perceives them with MDL aromaticity, and
//! never changes the input topology. Results retain the exact topology
//! snapshot and use Kekule's canonical units: nm, kJ/mol, radians, and
//! elementary charges. [`ParameterizedTopology::to_mm_system`] lowers a
//! result to an [`MmSystem`](crate::MmSystem), whose
//! [`MmPotential`](crate::MmPotential) evaluates energies and gradients for
//! minimization with `kekule-potentials`.
//!
//! [`ForceField::from_file`] and [`ForceField::from_offxml`] compile custom
//! rules within the supported SMIRNOFF subset, and [`ForceField::append`]
//! composes compatible rule sets. [`ParameterizedTopology::to_partial_charges`]
//! checks the assigned charges against Kekule's charge contract. Every
//! failure is an [`OpenffError`] with a stable [`OpenffErrorKind`]. See the
//! crate's `OPENFF.md` for the supported subset, assignment semantics, and
//! validation record.

mod assignment;
mod charges;
mod error;
mod mm;
mod offxml;
mod parameters;

pub use assignment::ChargeMethod;
pub use charges::{DeclaredChargeModel, LibraryCharges};
pub use error::{OpenffError, OpenffErrorKind};
pub use mm::OpenffConversionError;
pub use offxml::ForceField;
pub use parameters::{
    AngleParameter, BondParameter, ConstraintParameter, ElectrostaticsMethod, MoleculeLabels,
    NonbondedSettings, PairException, ParameterAssignment, ParameterIdentity,
    ParameterizedTopology, TorsionParameter, TorsionTerm, UnassignedInteractions, VdwMethod,
    VdwParameter,
};

pub(crate) use charges::{ChargeAssignment, NAGL};
pub(crate) use error::Result;

// Compile and run the contract's examples so they cannot drift from the API.
#[cfg(doctest)]
#[doc = include_str!("../OPENFF.md")]
struct ContractExamples;
