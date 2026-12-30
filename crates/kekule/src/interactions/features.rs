//! Interaction features perceived once per topology.

use crate::diagnostics::TopologyMismatch;
use crate::fixed_u32_id::FixedId;
use crate::molecule::Perceived;
use crate::molecule::Perception;
use std::fmt;
use std::ops::Range;
use std::sync::Arc;

use crate::algorithms::{complete_ring_set, is_metal, perceive_molecule};
use crate::math::{self, Point3, Vector3};
use crate::molecule::{BondOrder, Element};
use crate::structure::AsStructureView;
use crate::topology::{AtomIndex, Topology};

use super::InteractionError;

/// The sign of a charged group's charge. Closed: a charge is positive or
/// negative.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum ChargeSign {
    /// A cation.
    Positive,
    /// An anion.
    Negative,
}

/// How a charged group was recognized.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum ChargedGroupKind {
    /// A carboxylic acid or carboxylate: a carbon bonded to two terminal
    /// oxygens, one of them by a double bond or negatively charged, and at
    /// most one other heavy atom, a carbon. Negative.
    Carboxylate,
    /// A phosphate, phosphonate, or phosphoric ester with at least two
    /// terminal oxygens on one phosphorus, one of them by a double bond or
    /// negatively charged. Negative.
    Phosphate,
    /// A sulfate or sulfonate: at least three terminal oxygens on one
    /// sulfur, one of them by a double bond or negatively charged. Negative.
    Sulfonate,
    /// An aliphatic amine or ammonium: a nitrogen outside aromatic rings
    /// whose bonds are all single and whose heavy neighbors are all carbons
    /// without multiple bonds or aromaticity. Positive.
    Amine,
    /// An amidine: a non-aromatic carbon bonded to exactly two non-aromatic
    /// nitrogens, one of them by a double bond, and otherwise only to carbon
    /// or hydrogen. Positive.
    Amidine,
    /// A guanidine: a non-aromatic carbon bonded to three non-aromatic
    /// nitrogens, one of them by a double bond. Positive.
    Guanidine,
    /// Any other atom with a formal charge, unless it is a metal or bonded
    /// to an atom of opposite charge (as in a nitro group).
    FormalCharge,
}

/// Indices into the shared atom pool of [`InteractionFeatures`].
type Span = Range<u32>;

#[derive(Debug, Clone)]
pub(super) struct DonorRecord {
    pub(super) atom: AtomIndex,
    /// Explicit hydrogens in the pool.
    pub(super) hydrogens: Span,
    pub(super) implicit: u8,
}

#[derive(Debug, Clone)]
pub(super) struct GroupRecord {
    pub(super) sign: ChargeSign,
    pub(super) kind: ChargedGroupKind,
    /// All of the group's atoms; the charged atoms come first.
    pub(super) atoms: Span,
    pub(super) charged: u32,
}

#[derive(Debug, Clone, Copy)]
pub(super) struct HalogenRecord {
    pub(super) halogen: AtomIndex,
    pub(super) carbon: AtomIndex,
}

/// The interaction features of one topology: hydrogen-bond donors and
/// acceptors, charged groups, aromatic rings, halogen-bond donors, metals
/// and the atoms that can coordinate them, and hydrophobic atoms.
///
/// Features depend only on the topology, so a host perceives them once for
/// every structure view sharing its layout: a structure, each geometry of a
/// structure set, each trajectory frame.
///
/// Classification reads elements, formal charges, bonds, hydrogen counts,
/// and aromaticity, from the perception [`Self::with_perception`] is given.
/// Otherwise it perceives a private copy of each unique molecule
/// ([`Topology::unique_molecules`]) with the default
/// [`PerceptionOptions`](crate::perception::PerceptionOptions) and maps the
/// result onto every member; the topology is unchanged. A
/// molecule whose perception fails is classified as represented, with no
/// aromatic rings and hydrogen counts inferred from standard valences;
/// [`Self::unperceived_molecules`] lists it.
///
/// - **Donors**: nitrogen and oxygen atoms bearing hydrogens, with their
///   explicit hydrogen atoms and their implicit hydrogen count, except the
///   oxygens of carboxylates, phosphates, and sulfonates, which are
///   deprotonated at pH 7 however represented.
/// - **Acceptors**: oxygen atoms without positive charge; nitrogen atoms
///   without hydrogens or positive charge that are not amide, sulfonamide,
///   or aromatic nitrogens with three connections (pyrrole-type), and have
///   fewer than four connections.
/// - **Charged groups**: carboxylates, phosphates, sulfonates (charged at
///   pH 7 whether or not they are represented protonated), aliphatic amines,
///   amidines, guanidines, and other formal charges; see
///   [`ChargedGroupKind`]. Each atom belongs to at most one group. Templates
///   such as the PDB's represent histidine protonated, so its ring nitrogen
///   is a [`ChargedGroupKind::FormalCharge`] cation.
/// - **Aromatic rings**: the perceived ring set's rings whose atoms are all
///   aromatic; fused rings are separate rings.
/// - **Halogen-bond donors**: chlorine, bromine, and iodine bonded to one
///   carbon.
/// - **Metals**: alkali, alkaline-earth, transition, and post-transition
///   metals, lanthanides, and actinides.
/// - **Metal ligands**: nitrogen, oxygen, sulfur, and selenium atoms, except
///   nitrogens with four connections, and halide ions.
/// - **Hydrophobic atoms**: uncharged carbons whose heavy neighbors are all
///   carbons.
#[derive(Clone)]
pub struct InteractionFeatures {
    topology: Arc<Topology>,
    pub(super) pool: Vec<AtomIndex>,
    pub(super) donors: Vec<DonorRecord>,
    pub(super) acceptors: Vec<AtomIndex>,
    pub(super) groups: Vec<GroupRecord>,
    pub(super) rings: Vec<Span>,
    pub(super) halogens: Vec<HalogenRecord>,
    pub(super) metals: Vec<AtomIndex>,
    pub(super) ligands: Vec<AtomIndex>,
    pub(super) hydrophobic: Vec<AtomIndex>,
    unperceived: Vec<usize>,
}

impl fmt::Debug for InteractionFeatures {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter
            .debug_struct("InteractionFeatures")
            .field("atom_count", &self.topology.atom_count())
            .field("donors", &self.donors.len())
            .field("acceptors", &self.acceptors.len())
            .field("charged_groups", &self.groups.len())
            .field("aromatic_rings", &self.rings.len())
            .field("halogen_donors", &self.halogens.len())
            .field("metals", &self.metals.len())
            .field("metal_ligands", &self.ligands.len())
            .field("hydrophobic_atoms", &self.hydrophobic.len())
            .field("unperceived_molecules", &self.unperceived)
            .finish()
    }
}

impl InteractionFeatures {
    /// Perceives the features of `topology`.
    ///
    /// ```
    /// use kekule::interactions::InteractionFeatures;
    ///
    /// // Acetic acid and methylamine: a carboxylate and an amine. The
    /// // acid's oxygens accept but, deprotonated at pH 7, do not donate.
    /// let topology = kekule::smiles::to_topology("CC(=O)O.CN")?;
    /// let features = InteractionFeatures::new(topology);
    /// assert_eq!(features.charged_groups().len(), 2);
    /// assert_eq!(features.donors().len(), 1);
    /// assert_eq!(features.acceptors().len(), 2);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn new(topology: impl Into<Arc<Topology>>) -> Self {
        Self::build(topology.into(), None)
    }

    /// Classifies the features of `topology` from `perception`, which a
    /// caller that already perceived the topology passes to skip perceiving
    /// it again. It is read as given, so its models decide aromaticity. One
    /// without valence, aromaticity or a complete ring set is not read: the
    /// features are perceived as by [`Self::new`].
    ///
    /// ```
    /// use kekule::interactions::InteractionFeatures;
    /// use kekule::perception::Perception;
    ///
    /// let topology = kekule::smiles::to_topology("c1ccccc1O")?;
    /// let perception = Perception::of(&topology)?;
    /// let features = InteractionFeatures::with_perception(topology, &perception)?;
    /// assert_eq!(features.aromatic_rings().len(), 1);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`TopologyMismatch::Perception`] when `perception` was computed for
    /// another topology layout.
    pub fn with_perception(
        topology: impl Into<Arc<Topology>>,
        perception: &Perception,
    ) -> Result<Self, TopologyMismatch> {
        let topology = topology.into();
        Perceived::new(&topology, perception)?;
        Ok(Self::build(topology, Some(perception)))
    }

    fn build(topology: Arc<Topology>, perception: Option<&Perception>) -> Self {
        let mut features = Self {
            topology: Arc::clone(&topology),
            pool: Vec::new(),
            donors: Vec::new(),
            acceptors: Vec::new(),
            groups: Vec::new(),
            rings: Vec::new(),
            halogens: Vec::new(),
            metals: Vec::new(),
            ligands: Vec::new(),
            hydrophobic: Vec::new(),
            unperceived: Vec::new(),
        };
        let complete = perception.filter(|perception| {
            perception.valence().is_some()
                && perception.aromaticity().is_some()
                && complete_ring_set(perception).is_some()
        });
        if let Some(perception) = complete {
            let local = Local::classify(Perceived::unchecked(&topology, perception), true);
            features.extend(&local, |atom| atom);
        } else {
            for class in topology.unique_molecules().classes() {
                let (copy, _) = topology
                    .molecule(class.representative())
                    .expect("a class names a molecule")
                    .to_topology();
                let perception = perceive_molecule(&copy);
                let perceived = perception.is_ok();
                let perception = perception.unwrap_or_else(|_| Perception::empty(&copy));
                let local = Local::classify(Perceived::unchecked(&copy, &perception), perceived);
                for member in class.members() {
                    if !perceived {
                        features.unperceived.push(member.molecule());
                    }
                    // Atom `k` of the copy is the representative's atom `k`.
                    features.extend(&local, |atom| member.atoms()[atom.index()]);
                }
            }
            features.unperceived.sort_unstable();
        }
        // Single-atom features sort by atom, so a search finds an atom's
        // features by bisection.
        let by_atom = |a: &AtomIndex, b: &AtomIndex| a.cmp(b);
        features.donors.sort_unstable_by_key(|donor| donor.atom);
        features
            .halogens
            .sort_unstable_by_key(|record| record.halogen);
        features.acceptors.sort_unstable_by(by_atom);
        features.metals.sort_unstable_by(by_atom);
        features.ligands.sort_unstable_by(by_atom);
        features.hydrophobic.sort_unstable_by(by_atom);
        // Groups and rings sort by their atoms, whichever way they were
        // classified.
        let pool = &features.pool;
        let atoms = |span: &Span| &pool[span.start as usize..span.end as usize];
        features
            .groups
            .sort_unstable_by(|a, b| atoms(&a.atoms).cmp(atoms(&b.atoms)));
        features
            .rings
            .sort_unstable_by(|a, b| atoms(a).cmp(atoms(b)));
        features
    }

    fn extend(&mut self, local: &Local, dense: impl Fn(AtomIndex) -> AtomIndex) {
        let span = |pool: &mut Vec<AtomIndex>, atoms: &[AtomIndex]| {
            let start = pool.len() as u32;
            pool.extend(atoms.iter().map(|&atom| dense(atom)));
            start..pool.len() as u32
        };
        for (atom, hydrogens, implicit) in &local.donors {
            let hydrogens = span(&mut self.pool, hydrogens);
            self.donors.push(DonorRecord {
                atom: dense(*atom),
                hydrogens,
                implicit: *implicit,
            });
        }
        for (sign, kind, atoms, charged) in &local.groups {
            let atoms = span(&mut self.pool, atoms);
            self.groups.push(GroupRecord {
                sign: *sign,
                kind: *kind,
                atoms,
                charged: *charged,
            });
        }
        for ring in &local.rings {
            let ring = span(&mut self.pool, ring);
            self.rings.push(ring);
        }
        self.halogens.extend(
            local
                .halogens
                .iter()
                .map(|&(halogen, carbon)| HalogenRecord {
                    halogen: dense(halogen),
                    carbon: dense(carbon),
                }),
        );
        self.acceptors
            .extend(local.acceptors.iter().map(|&atom| dense(atom)));
        self.metals
            .extend(local.metals.iter().map(|&atom| dense(atom)));
        self.ligands
            .extend(local.ligands.iter().map(|&atom| dense(atom)));
        self.hydrophobic
            .extend(local.hydrophobic.iter().map(|&atom| dense(atom)));
    }

    /// The topology the features belong to.
    pub fn topology(&self) -> &Topology {
        &self.topology
    }

    /// The topology the features belong to, shared.
    pub fn shared_topology(&self) -> Arc<Topology> {
        Arc::clone(&self.topology)
    }

    pub(super) fn span(&self, span: &Span) -> &[AtomIndex] {
        &self.pool[span.start as usize..span.end as usize]
    }

    /// Hydrogen-bond donors in dense order.
    pub fn donors(&self) -> impl ExactSizeIterator<Item = HydrogenBondDonor<'_>> + '_ {
        self.donors.iter().map(|donor| HydrogenBondDonor {
            atom: donor.atom,
            hydrogens: self.span(&donor.hydrogens),
            implicit: donor.implicit,
        })
    }

    /// Hydrogen-bond acceptors in dense order.
    pub fn acceptors(&self) -> &[AtomIndex] {
        &self.acceptors
    }

    /// Charged groups, ordered by their atoms: charged atoms first, then
    /// the rest of the group.
    pub fn charged_groups(&self) -> impl ExactSizeIterator<Item = ChargedGroup<'_>> + '_ {
        self.groups.iter().map(|group| ChargedGroup {
            sign: group.sign,
            kind: group.kind,
            atoms: self.span(&group.atoms),
            charged: group.charged as usize,
        })
    }

    /// Aromatic rings, ordered by their atoms in ring order.
    pub fn aromatic_rings(&self) -> impl ExactSizeIterator<Item = AromaticRing<'_>> + '_ {
        self.rings.iter().map(|ring| AromaticRing {
            atoms: self.span(ring),
            topology: &self.topology,
        })
    }

    /// Halogen-bond donors in dense order of their halogens.
    pub fn halogen_donors(&self) -> impl ExactSizeIterator<Item = HalogenBondDonor> + '_ {
        self.halogens.iter().map(|record| HalogenBondDonor {
            halogen: record.halogen,
            carbon: record.carbon,
        })
    }

    /// Metal atoms in dense order.
    pub fn metals(&self) -> &[AtomIndex] {
        &self.metals
    }

    /// Atoms that can coordinate metals, in dense order.
    pub fn metal_ligands(&self) -> &[AtomIndex] {
        &self.ligands
    }

    /// Hydrophobic atoms in dense order.
    pub fn hydrophobic_atoms(&self) -> &[AtomIndex] {
        &self.hydrophobic
    }

    /// The molecules, by position in [`Topology::molecules`], whose
    /// perception failed and that were classified from their represented
    /// state alone, in order.
    pub fn unperceived_molecules(&self) -> &[usize] {
        &self.unperceived
    }
}

/// A hydrogen-bond donor of [`InteractionFeatures`].
#[derive(Debug, Clone, Copy)]
pub struct HydrogenBondDonor<'a> {
    atom: AtomIndex,
    hydrogens: &'a [AtomIndex],
    implicit: u8,
}

impl<'a> HydrogenBondDonor<'a> {
    /// The donor atom.
    pub const fn atom(&self) -> AtomIndex {
        self.atom
    }

    /// Its explicit hydrogen atoms.
    pub const fn hydrogens(&self) -> &'a [AtomIndex] {
        self.hydrogens
    }

    /// Its implicit hydrogens, whose positions are unknown.
    pub const fn implicit_hydrogen_count(&self) -> usize {
        self.implicit as usize
    }
}

/// A charged group of [`InteractionFeatures`].
#[derive(Debug, Clone, Copy)]
pub struct ChargedGroup<'a> {
    sign: ChargeSign,
    kind: ChargedGroupKind,
    atoms: &'a [AtomIndex],
    charged: usize,
}

impl<'a> ChargedGroup<'a> {
    /// The sign of the group's charge.
    pub const fn sign(&self) -> ChargeSign {
        self.sign
    }

    /// How the group was recognized.
    pub const fn kind(&self) -> ChargedGroupKind {
        self.kind
    }

    /// The group's atoms: its charged atoms, then the others, such as a
    /// carboxylate's carbon.
    pub const fn atoms(&self) -> &'a [AtomIndex] {
        self.atoms
    }

    /// The atoms whose centroid is the group's charge center: a
    /// carboxylate's, phosphate's, or sulfonate's terminal oxygens, an
    /// amidine's or guanidine's nitrogens, or the charged atom.
    pub fn charged_atoms(&self) -> &'a [AtomIndex] {
        &self.atoms[..self.charged]
    }
}

/// An aromatic ring of [`InteractionFeatures`].
#[derive(Debug, Clone, Copy)]
pub struct AromaticRing<'a> {
    atoms: &'a [AtomIndex],
    topology: &'a Topology,
}

impl<'a> AromaticRing<'a> {
    /// The ring's atoms, in order around the ring.
    pub const fn atoms(&self) -> &'a [AtomIndex] {
        self.atoms
    }

    /// The ring's center in nm, the centroid of its atoms, and its unit
    /// normal in `structure`.
    ///
    /// # Errors
    ///
    /// [`InteractionError::TopologyMismatch`] when `structure` does not
    /// share the features' topology layout, and
    /// [`InteractionError::DegenerateRing`] when the ring's atoms are
    /// collinear or coincident, so it has no plane.
    pub fn center_and_normal(
        &self,
        structure: &(impl AsStructureView + ?Sized),
    ) -> Result<(Point3, Vector3), InteractionError> {
        let structure = structure.as_structure_view();
        if !structure.topology().shares_layout(self.topology) {
            return Err(InteractionError::TopologyMismatch(
                TopologyMismatch::Structure,
            ));
        }
        let positions = structure.positions().values();
        let (center, normal) =
            ring_geometry(self.atoms, positions).ok_or(InteractionError::DegenerateRing)?;
        Ok((center, normal))
    }
}

/// The centroid of a ring's atoms and its unit normal by Newell's method,
/// or `None` for a ring without a plane.
pub(super) fn ring_geometry(
    atoms: &[AtomIndex],
    positions: &[Point3],
) -> Option<(Point3, Vector3)> {
    let points = atoms.iter().map(|atom| positions[atom.index()]);
    let center = math::centroid(points)?;
    let mut normal = Vector3::zero();
    let count = atoms.len();
    for (index, atom) in atoms.iter().enumerate() {
        let a = positions[atom.index()] - center;
        let b = positions[atoms[(index + 1) % count].index()] - center;
        normal += a.cross(b);
    }
    let length = normal.norm();
    (length.is_normal()).then(|| (center, normal / length))
}

/// A halogen-bond donor of [`InteractionFeatures`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HalogenBondDonor {
    halogen: AtomIndex,
    carbon: AtomIndex,
}

impl HalogenBondDonor {
    /// The halogen atom.
    pub const fn halogen(&self) -> AtomIndex {
        self.halogen
    }

    /// The carbon it is bonded to.
    pub const fn carbon(&self) -> AtomIndex {
        self.carbon
    }
}

/// The features of one topology or molecule copy, by its atoms.
#[derive(Debug, Default)]
struct Local {
    donors: Vec<(AtomIndex, Vec<AtomIndex>, u8)>,
    acceptors: Vec<AtomIndex>,
    groups: Vec<(ChargeSign, ChargedGroupKind, Vec<AtomIndex>, u32)>,
    rings: Vec<Vec<AtomIndex>>,
    halogens: Vec<(AtomIndex, AtomIndex)>,
    metals: Vec<AtomIndex>,
    ligands: Vec<AtomIndex>,
    hydrophobic: Vec<AtomIndex>,
}

/// One atom's chemistry as classification reads it.
#[derive(Debug, Clone)]
struct Site {
    element: Element,
    charge: i8,
    aromatic: bool,
    /// Heavy neighbors with their bond orders.
    heavy: Vec<(AtomIndex, BondOrder)>,
    explicit: Vec<AtomIndex>,
    hydrogens: usize,
}

impl Site {
    fn connections(&self) -> usize {
        self.heavy.len() + self.hydrogens
    }

    fn all_single(&self) -> bool {
        self.heavy
            .iter()
            .all(|(_, order)| *order == BondOrder::Single)
    }

    fn has_multiple(&self) -> bool {
        self.heavy
            .iter()
            .any(|(_, order)| matches!(order, BondOrder::Double | BondOrder::Triple))
    }
}

impl Local {
    fn classify(molecule: Perceived<'_>, perceived: bool) -> Self {
        let aromaticity = molecule.perception().aromaticity();
        let sites = molecule
            .atom_ids()
            .map(|id| {
                let atom = molecule.atom(id).expect("listed atoms are live");
                let mut heavy = Vec::new();
                let mut explicit = Vec::new();
                for (_, bond) in molecule.incident_bonds(id).expect("listed atoms are live") {
                    let other = bond.other_atom(id);
                    let element = molecule
                        .atom(other)
                        .expect("bonds join live atoms")
                        .element();
                    // Coordination bonds to metals are interactions in their
                    // own right, not part of a group's covalent structure.
                    if element == Element::H {
                        explicit.push(other);
                    } else if !is_metal(element) || is_metal(atom.element()) {
                        heavy.push((other, bond.order));
                    }
                }
                let hydrogens = molecule.total_hydrogens(id).unwrap_or_else(|| {
                    explicit.len()
                        + standard_implicit(
                            atom.element(),
                            atom.formal_charge(),
                            &heavy,
                            explicit.len(),
                        )
                });
                Site {
                    element: atom.element(),
                    charge: atom.formal_charge(),
                    aromatic: aromaticity
                        .is_some_and(|aromaticity| aromaticity.atom_is_aromatic(id)),
                    heavy,
                    explicit,
                    hydrogens,
                }
            })
            .collect::<Vec<_>>();
        let site = |id: AtomIndex| &sites[id.index()];
        let mut local = Self {
            groups: charged_groups(&sites),
            ..Self::default()
        };
        // An acid's oxygens are deprotonated at pH 7, however represented.
        let mut anionic = vec![false; sites.len()];
        for (sign, _, atoms, charged) in &local.groups {
            if *sign == ChargeSign::Negative {
                for atom in &atoms[..*charged as usize] {
                    anionic[atom.index()] = true;
                }
            }
        }

        for (index, atom) in sites.iter().enumerate() {
            let id = AtomIndex::from_index(index);
            let element = atom.element;
            if element == Element::H {
                continue;
            }
            if matches!(element, Element::N | Element::O) && atom.hydrogens > 0 && !anionic[index] {
                let implicit = atom.hydrogens.saturating_sub(atom.explicit.len());
                local.donors.push((
                    id,
                    atom.explicit.clone(),
                    implicit.min(u8::MAX as usize) as u8,
                ));
            }
            if element == Element::O && atom.charge <= 0 {
                local.acceptors.push(id);
            }
            if element == Element::N && is_nitrogen_acceptor(atom, &sites) {
                local.acceptors.push(id);
            }
            if is_metal(element) {
                local.metals.push(id);
            } else if matches!(element, Element::O | Element::S | Element::SE)
                || (element == Element::N && atom.connections() < 4)
                || (is_halogen(element) && atom.heavy.is_empty())
            {
                local.ligands.push(id);
            }
            if matches!(element, Element::CL | Element::BR | Element::I)
                && atom.heavy.len() == 1
                && site(atom.heavy[0].0).element == Element::C
            {
                local.halogens.push((id, atom.heavy[0].0));
            }
            if element == Element::C
                && atom.charge == 0
                && atom
                    .heavy
                    .iter()
                    .all(|(other, _)| site(*other).element == Element::C)
            {
                local.hydrophobic.push(id);
            }
        }

        if perceived {
            if let Some(rings) = molecule
                .perception()
                .rings()
                .and_then(|rings| rings.ring_set())
            {
                for ring in rings.rings() {
                    if ring.atoms.iter().all(|&atom| site(atom).aromatic) {
                        local.rings.push(ring.atoms.clone());
                    }
                }
            }
        }
        local
    }
}

fn is_halogen(element: Element) -> bool {
    matches!(element, Element::F | Element::CL | Element::BR | Element::I)
}

/// The implicit hydrogens of an atom whose count is unknown, from the
/// standard valence of its element and charge.
fn standard_implicit(
    element: Element,
    charge: i8,
    heavy: &[(AtomIndex, BondOrder)],
    explicit: usize,
) -> usize {
    let valence: i32 = match element {
        Element::C => 4 - i32::from(charge).abs(),
        Element::N | Element::P => 3 + i32::from(charge),
        Element::O | Element::S | Element::SE => 2 + i32::from(charge),
        _ => return 0,
    };
    let used: i32 = heavy
        .iter()
        .map(|(_, order)| match order {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            BondOrder::Triple => 3,
            BondOrder::Quadruple => 4,
            _ => 0,
        })
        .sum::<i32>()
        + explicit as i32;
    (valence - used).max(0) as usize
}

fn is_nitrogen_acceptor(atom: &Site, sites: &[Site]) -> bool {
    let site = |id: AtomIndex| &sites[id.index()];
    if atom.charge > 0 || atom.hydrogens > 0 || atom.connections() >= 4 {
        return false;
    }
    // A pyrrole-type nitrogen gives its lone pair to the ring.
    if atom.aromatic && atom.connections() == 3 {
        return false;
    }
    // An amide or sulfonamide nitrogen's lone pair is delocalized.
    let delocalized = atom.all_single()
        && atom.heavy.iter().any(|(other, _)| {
            let other = site(*other);
            matches!(other.element, Element::C | Element::S | Element::P)
                && !other.aromatic
                && other.heavy.iter().any(|(next, order)| {
                    *order == BondOrder::Double
                        && matches!(site(*next).element, Element::O | Element::S)
                })
        });
    !delocalized
}

/// Recognizes charged groups, each atom in at most one.
fn charged_groups(sites: &[Site]) -> Vec<(ChargeSign, ChargedGroupKind, Vec<AtomIndex>, u32)> {
    let site = |id: AtomIndex| &sites[id.index()];
    let mut claimed = vec![false; sites.len()];
    let mut groups = Vec::new();
    let terminal_oxygens = |atom: &Site| {
        atom.heavy
            .iter()
            .filter(|(other, _)| {
                let other = site(*other);
                other.element == Element::O && other.heavy.len() == 1
            })
            .map(|(other, _)| *other)
            .collect::<Vec<_>>()
    };
    let claim = |groups: &mut Vec<_>,
                 claimed: &mut Vec<bool>,
                 sign: ChargeSign,
                 kind: ChargedGroupKind,
                 charged: Vec<AtomIndex>,
                 others: &[AtomIndex]| {
        let atoms = charged.iter().chain(others).copied().collect::<Vec<_>>();
        if atoms.iter().any(|atom| claimed[atom.index()]) {
            return;
        }
        for atom in &atoms {
            claimed[atom.index()] = true;
        }
        groups.push((sign, kind, atoms, charged.len() as u32));
    };
    // Acids first, then bases, then the remaining formal charges.
    for (index, atom) in sites.iter().enumerate() {
        let id = AtomIndex::from_index(index);
        let oxygens = terminal_oxygens(atom);
        // An acid has an oxo or deprotonated oxygen, unlike a geminal diol.
        let acid = atom.heavy.iter().any(|(other, order)| {
            oxygens.contains(other) && (*order == BondOrder::Double || site(*other).charge < 0)
        });
        let kind = match atom.element {
            _ if !acid => None,
            Element::C
                if oxygens.len() == 2
                    && atom.heavy.len() <= 3
                    && atom.heavy.iter().all(|(other, _)| {
                        oxygens.contains(other) || site(*other).element == Element::C
                    }) =>
            {
                Some(ChargedGroupKind::Carboxylate)
            }
            Element::P if oxygens.len() >= 2 => Some(ChargedGroupKind::Phosphate),
            Element::S if oxygens.len() >= 3 => Some(ChargedGroupKind::Sulfonate),
            _ => None,
        };
        if let Some(kind) = kind {
            claim(
                &mut groups,
                &mut claimed,
                ChargeSign::Negative,
                kind,
                oxygens,
                &[id],
            );
        }
    }
    for (index, atom) in sites.iter().enumerate() {
        let id = AtomIndex::from_index(index);
        if atom.element != Element::C || atom.aromatic {
            continue;
        }
        let nitrogens = atom
            .heavy
            .iter()
            .filter(|(other, _)| site(*other).element == Element::N && !site(*other).aromatic)
            .collect::<Vec<_>>();
        let double = nitrogens
            .iter()
            .any(|(_, order)| *order == BondOrder::Double);
        let others_plain = atom
            .heavy
            .iter()
            .filter(|(other, _)| site(*other).element != Element::N)
            .all(|(other, order)| {
                *order == BondOrder::Single && site(*other).element == Element::C
            });
        let kind = match nitrogens.len() {
            3 if double && atom.heavy.len() == 3 => Some(ChargedGroupKind::Guanidine),
            2 if double && others_plain => Some(ChargedGroupKind::Amidine),
            _ => None,
        };
        if let Some(kind) = kind {
            let charged = nitrogens.iter().map(|(other, _)| *other).collect();
            claim(
                &mut groups,
                &mut claimed,
                ChargeSign::Positive,
                kind,
                charged,
                &[id],
            );
        }
    }
    for (index, atom) in sites.iter().enumerate() {
        let id = AtomIndex::from_index(index);
        let amine = atom.element == Element::N
            && !atom.aromatic
            && atom.charge >= 0
            && atom.all_single()
            && atom.heavy.iter().all(|(other, _)| {
                let other = site(*other);
                other.element == Element::C && !other.aromatic && !other.has_multiple()
            });
        if amine {
            claim(
                &mut groups,
                &mut claimed,
                ChargeSign::Positive,
                ChargedGroupKind::Amine,
                vec![id],
                &[],
            );
        }
    }
    for (index, atom) in sites.iter().enumerate() {
        let id = AtomIndex::from_index(index);
        if atom.charge == 0 || atom.element == Element::H || is_metal(atom.element) {
            continue;
        }
        let paired = atom
            .heavy
            .iter()
            .any(|(other, _)| site(*other).charge.signum() == -atom.charge.signum());
        if paired {
            continue;
        }
        let sign = if atom.charge > 0 {
            ChargeSign::Positive
        } else {
            ChargeSign::Negative
        };
        claim(
            &mut groups,
            &mut claimed,
            sign,
            ChargedGroupKind::FormalCharge,
            vec![id],
            &[],
        );
    }
    groups
}
