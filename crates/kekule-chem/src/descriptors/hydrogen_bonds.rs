//! Hydrogen-bond donor and acceptor counts.

use std::sync::OnceLock;

use kekule_core::molecule::Element;

use super::input::{DescriptorInput, Scope};
use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::query::QueryGraph;
use crate::substructure::{PreparedTarget, SubstructureMatchOptions};

/// A nitrogen, oxygen, sulfur or aromatic nitrogen carrying a hydrogen, as
/// RDKit's `NumHDonors` defines a donor.
const DONOR: &str = "[N&!H0&v3,N&!H0&+1&v4,O&H1&+0,S&H1&+0,n&H1&+0]";

/// The acceptor branches of RDKit's `NumHAcceptors`, matched separately
/// because each names one atom.
const ACCEPTORS: &[&str] = &[
    "[O,S;H1;v2]-[!$(*=[O,N,P,S])]",
    "[O,S;H0;v2]",
    "[O,S;-]",
    "[N;v3;!$(N-*=!@[O,N,P,S])]",
    "[nH0X2,o,s;+0]",
];

/// How many hydrogen-bond donors a topology or one of its molecules
/// ([`DescriptorInput`]) has, by the Lipinski-style definition RDKit's
/// `NumHDonors` uses: a nitrogen or aromatic nitrogen with a hydrogen and
/// three bonds (or four when singly charged), or a hydroxyl or thiol.
///
/// This is not Lipinski's own count, which is
/// [`nitrogen_oxygen_hydrogens`]: the rule of five counts every N-H and O-H.
///
/// Hydrogen counts must be known, so the input is perceived; implicit and
/// explicit hydrogens count alike.
///
/// ```
/// use kekule::descriptors::hydrogen_bond_donors;
///
/// let aspirin = kekule::smiles::read("CC(=O)Oc1ccccc1C(=O)O")?;
/// assert_eq!(hydrogen_bond_donors(&aspirin)?, 1);
/// let caffeine = kekule::smiles::read("Cn1cnc2c1c(=O)n(C)c(=O)n2C")?;
/// assert_eq!(hydrogen_bond_donors(&caffeine)?, 0);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of [`Perception::perceive`] and of matching the patterns.
pub fn hydrogen_bond_donors<'a>(input: impl DescriptorInput<'a>) -> Result<usize, ChemistryError> {
    count(input, donor_patterns())
}

/// How many hydrogen-bond acceptors a topology or one of its molecules
/// ([`DescriptorInput`]) has, by the definition RDKit's `NumHAcceptors`
/// uses: a two-coordinate oxygen or sulfur, whether as an ether, a hydroxyl
/// away from a carbonyl, or an anion; a three-bonded nitrogen that is not
/// an amide; and a two-coordinate aromatic nitrogen, oxygen or sulfur.
///
/// A carbonyl oxygen, an N-substituted aromatic nitrogen, and an amide
/// nitrogen are not acceptors, so caffeine has three, not six. Lipinski's
/// own count is [`nitrogen_oxygen_count`], which counts every N and O.
///
/// ```
/// use kekule::descriptors::hydrogen_bond_acceptors;
///
/// let caffeine = kekule::smiles::read("Cn1cnc2c1c(=O)n(C)c(=O)n2C")?;
/// assert_eq!(hydrogen_bond_acceptors(&caffeine)?, 3);
/// let thiophene = kekule::smiles::read("c1ccsc1")?;
/// assert_eq!(hydrogen_bond_acceptors(&thiophene)?, 1);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`hydrogen_bond_donors`].
pub fn hydrogen_bond_acceptors<'a>(
    input: impl DescriptorInput<'a>,
) -> Result<usize, ChemistryError> {
    count(input, acceptor_patterns())
}

/// How many nitrogen and oxygen atoms a topology or one of its molecules
/// ([`DescriptorInput`]) has: the hydrogen-bond acceptor count of Lipinski's
/// rule of five, which counts them whatever their environment. RDKit calls
/// it `NOCount`.
///
/// ```
/// use kekule::descriptors::nitrogen_oxygen_count;
///
/// let caffeine = kekule::smiles::read("Cn1cnc2c1c(=O)n(C)c(=O)n2C")?;
/// assert_eq!(nitrogen_oxygen_count(caffeine.molecules().next().unwrap()), 6);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn nitrogen_oxygen_count<'a>(input: impl DescriptorInput<'a>) -> usize {
    let scope = Scope::of(input);
    scope
        .topology
        .atoms()
        .filter(|&(index, atom)| {
            scope.contains_atom(index) && matches!(atom.element(), Element::N | Element::O)
        })
        .count()
}

/// How many hydrogens sit on the nitrogen and oxygen atoms of a topology or
/// one of its molecules ([`DescriptorInput`]): the hydrogen-bond donor count
/// of Lipinski's rule of five, counting every N-H and O-H. RDKit calls it
/// `NHOHCount`.
///
/// Implicit and explicit hydrogens count alike, so the hydrogen counts must
/// be known.
///
/// ```
/// use kekule::descriptors::nitrogen_oxygen_hydrogens;
/// use kekule::perception::Perception;
///
/// let glycine = kekule::smiles::read("NCC(=O)O")?;
/// let perception = Perception::perceive(&glycine)?;
/// // Two on the amine, one on the acid.
/// assert_eq!(nitrogen_oxygen_hydrogens(&glycine, &perception)?, 3);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// [`TopologyMismatch`](crate::diagnostics::ChemistryErrorKind::TopologyMismatch)
/// when `perception` was computed for another topology than the input's, and
/// [`UnknownHydrogenCount`](crate::diagnostics::ChemistryErrorKind::UnknownHydrogenCount)
/// for an inferred count whose valence the perception lacks.
pub fn nitrogen_oxygen_hydrogens<'a>(
    input: impl DescriptorInput<'a>,
    perception: &Perception,
) -> Result<usize, ChemistryError> {
    let scope = Scope::of(input);
    let molecule = crate::perception::Perceived::paired(scope.topology, perception)?;
    let mut hydrogens = 0;
    for (index, atom) in scope.topology.atoms() {
        if !scope.contains_atom(index) || !matches!(atom.element(), Element::N | Element::O) {
            continue;
        }
        hydrogens += molecule.total_hydrogens(index).ok_or_else(|| {
            ChemistryError::unknown_hydrogen_count(
                kekule_core::diagnostics::UnknownHydrogenCount::new(index),
            )
        })?;
    }
    Ok(hydrogens)
}

/// The atoms of the input's scope that any of `patterns` names.
fn count<'a>(
    input: impl DescriptorInput<'a>,
    patterns: &[QueryGraph],
) -> Result<usize, ChemistryError> {
    let scope = Scope::of(input);
    let perception = Perception::perceive(scope.topology)?;
    let target = PreparedTarget::new(scope.topology, &perception)
        .map_err(ChemistryError::topology_mismatch)?;
    let options = SubstructureMatchOptions {
        max_matches: usize::MAX,
        // Every embedding, because the count is of atoms matched first, and
        // two embeddings over one set of atoms can name different ones: both
        // oxygens of hydrogen peroxide are acceptors.
        uniquify: false,
        ..SubstructureMatchOptions::default()
    };
    let mut named = vec![false; scope.topology.atom_count()];
    for pattern in patterns {
        target.visit(pattern, &options, |matched| {
            let atom = matched.atoms()[0];
            if scope.contains_atom(atom) {
                named[atom.index()] = true;
            }
            std::ops::ControlFlow::Continue(())
        })?;
    }
    Ok(named.iter().filter(|&&named| named).count())
}

fn donor_patterns() -> &'static [QueryGraph] {
    static PATTERNS: OnceLock<Vec<QueryGraph>> = OnceLock::new();
    PATTERNS.get_or_init(|| vec![compiled(DONOR)])
}

fn acceptor_patterns() -> &'static [QueryGraph] {
    static PATTERNS: OnceLock<Vec<QueryGraph>> = OnceLock::new();
    PATTERNS.get_or_init(|| ACCEPTORS.iter().copied().map(compiled).collect())
}

fn compiled(smarts: &str) -> QueryGraph {
    crate::smarts::parse(smarts)
        .unwrap_or_else(|error| panic!("the pattern {smarts:?} parses: {error}"))
}
