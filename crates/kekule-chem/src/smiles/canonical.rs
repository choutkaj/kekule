//! Canonical SMILES of one connected molecule: hydrogen and aromaticity
//! projection, canonical labeling, and traversal in label order.

use crate::perception::Perceived;
use crate::perception::Perception;
use crate::perception::RingMembership;
use kekule_core::stereo::StereoCarrier;
use kekule_core::stereo::StereoElementKind;
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use super::SMILES_WRITE;
use crate::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_core::diagnostics::{FormatError, LimitExceeded, Resource};
use kekule_core::hydrogens::RemoveHydrogensReport;
use kekule_core::molecule::valence_model::{allowed_valences, rdkit_default_valence};
use kekule_core::molecule::Atom;
use kekule_core::molecule::BondOrder;
use kekule_core::molecule::ImplicitHydrogens;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::BondIndex;
use kekule_core::topology::{EditMap, Rewrite, Topology};

use super::write::{
    continuation_key, plan_smiles_component, smiles_atom, smiles_atom_is_organic_subset,
    smiles_incident_bonds_for_style, validate_smiles_bracket_radical, validate_smiles_writeable,
    without_unknown_stereo, write_smiles_component, CanonicalAtomStyle, SmilesBondOrder,
    SmilesStereoWriteContext, StereoWriteMode,
};

mod labeling;
use super::emit::Emission;
use crate::stereo::cleanup::chemical_stereo;
use labeling::CanonicalOrder;

/// Maximum admission score `2*n*(n+2*m)` of canonical SMILES output, for `n`
/// live atoms and `m` live bonds.
const MAX_CANONICAL_INPUT_COMPLEXITY: usize = 50_000_000;
/// Maximum combined atom and bond storage slots of canonical SMILES output.
const MAX_CANONICAL_GRAPH_SLOTS: usize = 2_000_000;

#[cfg(test)]
fn write_canonical_smiles_with_limits(
    molecule: Perceived<'_>,
    max_input_complexity: usize,
    max_graph_slots: usize,
) -> Result<String, FormatError> {
    write_canonical_emission_with_limits(molecule, max_input_complexity, max_graph_slots)?.render()
}

pub(super) fn write_canonical_emission(molecule: Perceived<'_>) -> Result<Emission, FormatError> {
    write_canonical_emission_with_limits(
        molecule,
        MAX_CANONICAL_INPUT_COMPLEXITY,
        MAX_CANONICAL_GRAPH_SLOTS,
    )
}

fn write_canonical_emission_with_limits(
    molecule: Perceived<'_>,
    max_input_complexity: usize,
    max_graph_slots: usize,
) -> Result<Emission, FormatError> {
    // Check before cloning or ranking. A sparse graph can have many deleted
    // slots, so live atom counts alone do not bound
    // the dense scratch arrays used by ranking and labeling.
    let slots = molecule.atom_count().checked_add(molecule.bond_count());
    if slots.is_none_or(|slots| slots > max_graph_slots) {
        return Err(SMILES_WRITE.resource_limit(
            "The molecule",
            LimitExceeded::new(
                Resource::GraphSlots,
                max_graph_slots,
                slots.unwrap_or(usize::MAX),
            ),
        ));
    }
    let atoms = molecule.atom_count();
    // This quadratic input-size guard bounds admission to canonicalization,
    // not its actual search work. Labeling separately meters refinement and
    // search states. Keep the established 2*n*(n+2*m) admission threshold.
    let input_complexity = molecule
        .bond_count()
        .checked_mul(2)
        .and_then(|edges| edges.checked_add(atoms))
        .and_then(|visits| visits.checked_mul(atoms))
        .and_then(|visits| visits.checked_mul(2));
    if input_complexity.is_none_or(|score| score > max_input_complexity) {
        return Err(SMILES_WRITE.resource_limit(
            "Canonical ordering of the molecule",
            LimitExceeded::new(
                Resource::Work,
                max_input_complexity,
                input_complexity.unwrap_or(usize::MAX),
            ),
        ));
    }
    // Identity reads the stereo that is chemistry, whether or not the caller
    // cleaned it up.
    let chemical = chemical_stereo(molecule.topology(), Some(molecule.perception()));
    let chemical_perception;
    let molecule = match &chemical.topology {
        Cow::Borrowed(_) => molecule,
        Cow::Owned(copy) => {
            // Only stereo changed, so every section but CIP holds.
            chemical_perception = molecule.perception().rebound_to(copy);
            Perceived::unchecked(copy, &chemical_perception)
        }
    };
    let unmarked = without_unknown_stereo(&molecule);
    // Dropping stereo keeps atoms and bonds, and so every section but CIP.
    let perception = match &unmarked {
        Cow::Borrowed(_) => Cow::Borrowed(molecule.perception()),
        Cow::Owned(copy) => Cow::Owned(molecule.perception().rebound_to(copy)),
    };
    let molecule = Perceived::unchecked(unmarked.as_ref(), perception.as_ref());
    validate_smiles_writeable(molecule, StereoWriteMode::Encode)?;
    let (normalized, normalized_perception, input_atoms) = canonical_hydrogen_graph(molecule)?;
    let normalized = Perceived::unchecked(&normalized, &normalized_perception);
    // Aromatic spelling and ranking read installed aromaticity. Without it,
    // each Kekule form of one cyclic molecule would have its own canonical
    // string. A connected graph has a ring exactly when it has as many bonds
    // as atoms; an acyclic molecule has no aromatic atom to perceive.
    if molecule.bond_count() >= molecule.atom_count()
        && molecule.perception().aromaticity().is_none()
    {
        return Err(SMILES_WRITE
            .missing_perception("The molecule has no aromaticity perception. Perceive it first."));
    }
    let atom_style = canonical_atom_style(normalized);
    let (projected, projected_perception) = canonical_projection_graph(normalized, atom_style)?;
    let mol = Perceived::unchecked(&projected, &projected_perception);
    let order = CanonicalOrder::new(mol, atom_style)?;
    let stereo = SmilesStereoWriteContext::new(&mol, |atom| order.rank(atom).1)?;
    // The molecule is nonempty and connected; topology writing owns component
    // ordering. Like RDKit, start this traversal at the least-ranked atom.
    let root = mol
        .atom_indices()
        .min_by_key(|atom| order.rank(*atom))
        .expect("canonical projection preserves a nonempty molecule");
    let mut emission = write_canonical_smiles_component(mol, root, &order, atom_style, &stereo)?;
    emission.rename_atoms(|atom| input_atoms[atom.index()]);
    Ok(emission)
}

/// `mol` with its graph hydrogens collapsed, its perception, and the atom of
/// `mol` each of its atoms was.
fn canonical_hydrogen_graph(
    mol: Perceived<'_>,
) -> Result<(Topology, Perception, Vec<AtomIndex>), FormatError> {
    let mut stripped = mol.topology().clone();
    // Metadata does not affect a molecular identifier. Use the common hydrogen
    // transform so carrier remapping and count reconstruction have one owner.
    stripped.properties_mut().owner_mut().clear();
    let Rewrite {
        topology: normalized,
        edit_map: ids,
        report: removal,
    } = crate::hydrogens::remove_hydrogens_keeping(
        &stripped,
        mol.perception(),
        &double_bond_reference_hydrogens(&mol),
    )
    .map_err(hydrogen_normalization_error)?;
    // Removal publishes dense IDs; translate the original hydrogen counts
    // and aromatic system.
    let mut perception = Perception::empty(&normalized);
    restore_projection_valence(&mut perception, mol.perception(), &ids, &removal);
    perception.project_aromaticity(
        mol.perception(),
        &normalized,
        |atom| ids.atom(atom),
        |bond| ids.bond(bond),
    );
    let mut input_atoms = vec![AtomIndex::new(0); normalized.atom_count()];
    for atom in mol.atom_indices() {
        if let Some(kept) = ids.atom(atom) {
            input_atoms[kept.index()] = atom;
        }
    }
    Ok((normalized, perception, input_atoms))
}

/// Graph hydrogens that carry a double bond's configuration at an endpoint
/// with no other single-bond substituent, such as the H of `[H]/N=C/C`. A
/// SMILES direction mark needs an explicit atom there, so they stay explicit.
fn double_bond_reference_hydrogens(mol: &Topology) -> BTreeSet<AtomIndex> {
    let is_hydrogen = |atom: AtomIndex| {
        mol.atom(atom)
            .is_some_and(|atom| atom.element().atomic_number() == 1)
    };
    let mut keep = BTreeSet::new();
    for (_, element) in mol.stereo_elements() {
        let StereoElementKind::DoubleBond(stereo) = &element.kind else {
            continue;
        };
        for (endpoint, other, carrier) in [
            (stereo.left, stereo.right, stereo.left_carrier),
            (stereo.right, stereo.left, stereo.right_carrier),
        ] {
            let StereoCarrier::Atom(carrier) = carrier else {
                continue;
            };
            let only_hydrogens = mol.incident_bonds(endpoint).is_some_and(|mut bonds| {
                bonds.all(|(_, bond)| {
                    let neighbor = bond.other_atom(endpoint).expect("the bond joins the atom");
                    neighbor == other || bond.order() != BondOrder::Single || is_hydrogen(neighbor)
                })
            });
            if is_hydrogen(carrier) && only_hydrogens {
                keep.insert(carrier);
            }
        }
    }
    keep
}

/// Classifies a hydrogen-normalization failure by its cause.
fn hydrogen_normalization_error(error: ChemistryError) -> FormatError {
    let message = "Cannot normalize the hydrogens of the molecule.";
    let classified = match error.kind() {
        ChemistryErrorKind::MissingPerception(_) | ChemistryErrorKind::TopologyMismatch(_) => {
            SMILES_WRITE.missing_perception(message)
        }
        ChemistryErrorKind::Limit(limit) => FormatError::write(
            kekule_core::diagnostics::Format::Smiles,
            kekule_core::diagnostics::DiagnosticKind::Limit,
            message,
        )
        .exceeding(*limit),
        ChemistryErrorKind::HydrogenCountOverflow { .. }
        | ChemistryErrorKind::UnsupportedImplicitAxisHydrogen { .. } => {
            SMILES_WRITE.unsupported(message)
        }
        // An inconsistent stereo hydrogen, or a failed edit.
        _ => SMILES_WRITE.invalid_structure(message),
    };
    classified.with_source(error)
}

fn canonical_projection_graph(
    mol: Perceived<'_>,
    atom_style: CanonicalAtomStyle,
) -> Result<(Topology, Perception), FormatError> {
    // Ranking and labeling must see the same isotope and hydrogen projection
    // as the output; only this private copy adopts the exported representation.
    let mut editor = mol.topology().edit();
    // The projection states every hydrogen count itself.
    editor.set_settles(false);
    let mut inferred = Vec::with_capacity(mol.atom_count());
    for (atom_id, atom) in mol.atoms() {
        let (payload, _, inferred_hydrogens) =
            canonical_smiles_atom_representation(mol, atom_id, atom, atom_style)?;
        editor
            .replace_atom(atom_id, payload)
            .expect("projected atom is live");
        inferred.push((atom_id, inferred_hydrogens));
    }
    let (projected, map) = editor.finish().map_err(|error| {
        SMILES_WRITE
            .invalid_structure("Cannot normalize the atoms of the molecule.")
            .with_source(error.into_parts().0)
    })?;
    debug_assert!(map.is_identity(), "the projection removes nothing");
    // The projection keeps every atom and bond; its counts replace the
    // perceived ones.
    let mut perception = mol.perception().rebound_to(&projected);
    for (atom_id, inferred_hydrogens) in inferred {
        perception.set_inferred_hydrogens(atom_id, inferred_hydrogens);
    }
    // Moving an unchanged hydrogen count invalidates aromaticity; keep the
    // original system, since the projection neither changes valence nor
    // selects another model.
    perception.project_aromaticity(mol.perception(), &projected, Some, Some);
    Ok((projected, perception))
}

fn restore_projection_valence(
    normalized: &mut Perception,
    original: &Perception,
    ids: &EditMap,
    removal: &RemoveHydrogensReport,
) {
    // Collapsing graph hydrogens changes only their parents' bonds and
    // declarations, so every other atom keeps its inferred contribution.
    // Removal verified each parent's reconstructed count. Translate these
    // counts instead of reperceiving the copy under a model nobody selected.
    let Some(valence) = original.valence() else {
        return;
    };
    let mut inferred = valence
        .inferred_hydrogens()
        .filter_map(|(atom, count)| Some((ids.atom(atom)?, count)))
        .collect::<BTreeMap<_, _>>();
    for adjustment in &removal.adjustments {
        if let Some(parent) = ids.atom(adjustment.parent) {
            let count = match adjustment.hydrogens {
                ImplicitHydrogens::Inferred => u8::try_from(adjustment.implicit_hydrogens)
                    .expect("inference reproduced this count as u8"),
                ImplicitHydrogens::Fixed(_) => 0,
            };
            inferred.insert(parent, count);
        }
    }
    normalized.install_valence(inferred);
}

fn canonical_atom_style(mol: Perceived<'_>) -> CanonicalAtomStyle {
    if mol
        .stereo_elements()
        .any(|(_, element)| match &element.kind {
            StereoElementKind::DoubleBond(value) => [value.left, value.right].iter().any(|atom| {
                mol.perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(*atom))
                    == Some(true)
            }),
            StereoElementKind::Tetrahedral(value) => {
                mol.perception()
                    .aromaticity()
                    .map(|aromaticity| aromaticity.atom_is_aromatic(value.center))
                    == Some(true)
            }
            StereoElementKind::Axis(_) | StereoElementKind::Allene(_) => false,
        })
    {
        CanonicalAtomStyle::StoredKekule
    } else {
        CanonicalAtomStyle::Aromatic
    }
}

fn write_canonical_smiles_component(
    mol: Perceived<'_>,
    root: AtomIndex,
    ranking: &CanonicalOrder,
    atom_style: CanonicalAtomStyle,
    stereo: &SmilesStereoWriteContext,
) -> Result<Emission, FormatError> {
    let rings = crate::perception::rings::compute_ring_membership(&mol);
    let plan = plan_smiles_component(mol, root, atom_style, |neighbors| {
        sort_canonical_smiles_neighbors(neighbors, ranking, &rings);
    })?;
    write_smiles_component(
        mol,
        root,
        &plan,
        Some(stereo),
        atom_style,
        true,
        |_, children| {
            sort_canonical_smiles_neighbors(children, ranking, &rings);
            children.len().checked_sub(1)
        },
    )
}

fn sort_canonical_smiles_neighbors(
    neighbors: &mut [(BondIndex, SmilesBondOrder, AtomIndex)],
    ranking: &CanonicalOrder,
    rings: &RingMembership,
) {
    // Tree planning and emission must use this one order.
    neighbors.sort_by_key(|&(bond, order, atom)| {
        (continuation_key(rings, bond, order), ranking.rank(atom))
    });
}

fn canonical_smiles_atom(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    atom_style: CanonicalAtomStyle,
) -> Result<String, FormatError> {
    let (atom, aromatic, inferred_hydrogens) =
        canonical_smiles_atom_representation(mol, atom_id, atom, atom_style)?;
    Ok(smiles_atom(
        &atom,
        aromatic,
        inferred_hydrogens,
        None,
        false,
    ))
}

fn canonical_smiles_atom_representation(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    atom_style: CanonicalAtomStyle,
) -> Result<(Atom, bool, u8), FormatError> {
    let aromatic = mol
        .perception()
        .aromaticity()
        .map(|aromaticity| aromaticity.atom_is_aromatic(atom_id))
        == Some(true);
    let perceived_hydrogens = mol
        .perception()
        .valence()
        .and_then(|valence| valence.inferred_hydrogen_count(atom_id));
    let inferred_hydrogens = perceived_hydrogens.unwrap_or(0);
    let aromatic = aromatic && !matches!(atom_style, CanonicalAtomStyle::StoredKekule);
    let (mut payload, mut inferred_hydrogens) = canonical_smiles_atom_normalized(
        mol,
        atom_id,
        atom,
        aromatic,
        inferred_hydrogens,
        matches!(atom_style, CanonicalAtomStyle::StoredKekule),
    );
    if !smiles_atom_is_organic_subset(&payload) {
        if atom.hydrogens().is_inferred() && perceived_hydrogens.is_none() {
            return Err(SMILES_WRITE.missing_perception(format!(
                "Atom {} has no hydrogen perception. Perceive the molecule first.",
                atom_id.index()
            )));
        }
        let hydrogens = payload
            .hydrogens()
            .represented_count()
            .saturating_add(inferred_hydrogens);
        payload = payload.with_hydrogens(ImplicitHydrogens::Fixed(hydrogens));
        inferred_hydrogens = 0;
        validate_smiles_bracket_radical(&mol, atom_id, &payload, inferred_hydrogens)?;
    }
    Ok((payload, aromatic, inferred_hydrogens))
}

fn canonical_smiles_atom_normalized(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    aromatic: bool,
    inferred_hydrogens: u8,
    stored_kekule: bool,
) -> (Atom, u8) {
    if canonical_smiles_should_bracket_metal_bound_hydrogens(
        &mol,
        atom_id,
        atom,
        aromatic,
        inferred_hydrogens,
    ) {
        let mut normalized = atom.clone();
        normalized = normalized.with_hydrogens(ImplicitHydrogens::Fixed(
            atom.hydrogens()
                .represented_count()
                .saturating_add(inferred_hydrogens),
        ));
        return (normalized, 0);
    }
    if canonical_smiles_should_bracket_metal_bound_zero_hydrogens(
        &mol,
        atom_id,
        atom,
        inferred_hydrogens,
    ) {
        let mut normalized = atom.clone();
        normalized = normalized.with_hydrogens(ImplicitHydrogens::Fixed(
            atom.hydrogens().represented_count(),
        ));
        return (normalized, 0);
    }
    if canonical_smiles_can_use_organic_form(
        mol,
        atom_id,
        atom,
        aromatic,
        inferred_hydrogens,
        stored_kekule,
    ) {
        let mut normalized = atom.clone();
        normalized = normalized.with_hydrogens(ImplicitHydrogens::Inferred);
        return (
            normalized,
            atom.hydrogens()
                .represented_count()
                .saturating_add(inferred_hydrogens),
        );
    }
    let mut normalized = atom.clone();
    if inferred_hydrogens > 0 {
        normalized = normalized.with_hydrogens(ImplicitHydrogens::Fixed(
            atom.hydrogens()
                .represented_count()
                .saturating_add(inferred_hydrogens),
        ));
    }
    (normalized, 0)
}

fn canonical_smiles_should_bracket_metal_bound_hydrogens(
    mol: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    aromatic: bool,
    inferred_hydrogens: u8,
) -> bool {
    atom.formal_charge() == 0
        && atom.radical().is_none()
        && atom.atom_map().is_none()
        && !aromatic
        && atom.hydrogens().is_inferred()
        && inferred_hydrogens > 0
        && matches!(atom.element().symbol(), "B" | "C" | "N" | "O" | "P" | "S")
        && atom_has_metal_neighbor(mol, atom_id)
}

fn canonical_smiles_should_bracket_metal_bound_zero_hydrogens(
    mol: &Topology,
    atom_id: AtomIndex,
    atom: &Atom,
    inferred_hydrogens: u8,
) -> bool {
    atom.formal_charge() == 0
        && atom.radical().is_none()
        && atom.atom_map().is_none()
        && atom.hydrogens().represented_count() == 0
        && inferred_hydrogens == 0
        && matches!(
            atom.element().symbol(),
            "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I"
        )
        && atom_has_metal_neighbor(mol, atom_id)
}

fn canonical_smiles_atom_for_sort(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom_style: CanonicalAtomStyle,
) -> String {
    let atom = mol
        .atom(atom_id)
        .expect("canonical atom sort should only use live atoms");
    canonical_smiles_atom(mol, atom_id, atom, atom_style)
        .expect("canonical atom sort should be encodable")
}

/// Whether the organic-subset spelling of `atom` reads back with the same
/// hydrogen count.
pub(super) fn canonical_smiles_can_use_organic_form(
    mol: Perceived<'_>,
    atom_id: AtomIndex,
    atom: &Atom,
    aromatic: bool,
    inferred_hydrogens: u8,
    stored_kekule: bool,
) -> bool {
    if atom.formal_charge() != 0
        || atom.radical().is_some()
        || atom.atom_map().is_some()
        || (aromatic && atom.hydrogens().represented_count() > 0)
    {
        return false;
    }
    if !matches!(
        atom.element().symbol(),
        "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I"
    ) {
        return false;
    }
    if (!atom.hydrogens().is_inferred() || inferred_hydrogens == 0)
        && atom_has_metal_neighbor(&mol, atom_id)
    {
        return false;
    }
    let total_hydrogens = atom
        .hydrogens()
        .represented_count()
        .saturating_add(inferred_hydrogens);
    let occupied_valence =
        smiles_bond_valence_sum(mol, atom_id, stored_kekule).saturating_add(total_hydrogens);
    if aromatic {
        return aromatic_organic_valence(atom) == Some(occupied_valence);
    }
    allowed_valences(atom).is_some_and(|allowed| allowed.contains(&occupied_valence))
        && (total_hydrogens == 0 || rdkit_default_valence(atom) == Some(occupied_valence))
}

fn atom_has_metal_neighbor(mol: &Topology, atom_id: AtomIndex) -> bool {
    mol.incident_bonds(atom_id)
        .expect("the writer visits live atoms")
        .any(|(_, bond)| {
            let neighbor = mol
                .atom(bond.other_atom(atom_id).expect("the bond joins the atom"))
                .expect("the writer visits live atoms");
            is_smiles_metal_like(neighbor.element().symbol())
        })
}

fn is_smiles_metal_like(symbol: &str) -> bool {
    matches!(
        symbol,
        "Li" | "Na"
            | "K"
            | "Rb"
            | "Cs"
            | "Fr"
            | "Be"
            | "Mg"
            | "Ca"
            | "Sr"
            | "Ba"
            | "Ra"
            | "Al"
            | "Ge"
            | "Ga"
            | "In"
            | "Tl"
            | "Sn"
            | "Pb"
            | "Sb"
            | "Bi"
            | "Po"
            | "Sc"
            | "Ti"
            | "V"
            | "Cr"
            | "Mn"
            | "Fe"
            | "Co"
            | "Ni"
            | "Cu"
            | "Zn"
            | "Y"
            | "Zr"
            | "Nb"
            | "Mo"
            | "Tc"
            | "Ru"
            | "Rh"
            | "Pd"
            | "Ag"
            | "Cd"
            | "La"
            | "Ce"
            | "Pr"
            | "Nd"
            | "Sm"
            | "Eu"
            | "Gd"
            | "Tb"
            | "Dy"
            | "Ho"
            | "Er"
            | "Tm"
            | "Yb"
            | "Lu"
            | "Ac"
            | "Th"
            | "Pa"
            | "U"
            | "Np"
            | "Pu"
            | "Am"
            | "Cm"
            | "Bk"
            | "Cf"
            | "Es"
            | "Fm"
            | "Md"
            | "No"
            | "Lr"
            | "Hf"
            | "Ta"
            | "W"
            | "Re"
            | "Os"
            | "Ir"
            | "Pt"
            | "Au"
            | "Hg"
    )
}

/// The valence a reader gives an aromatic organic-subset atom, counting
/// each aromatic bond once.
fn aromatic_organic_valence(atom: &Atom) -> Option<u8> {
    match atom.element().symbol() {
        "B" | "C" => Some(3),
        "N" | "O" | "S" | "P" => Some(2),
        _ => None,
    }
}

fn smiles_bond_valence_sum(mol: Perceived<'_>, atom_id: AtomIndex, stored_kekule: bool) -> u8 {
    mol.incident_bonds(atom_id)
        .expect("the writer visits live atoms")
        .map(|(bond_id, bond)| {
            if mol
                .perception()
                .aromaticity()
                .map(|aromaticity| aromaticity.bond_is_aromatic(bond_id))
                == Some(true)
                && !stored_kekule
            {
                return 1;
            }
            match bond.order() {
                BondOrder::Zero | BondOrder::Dative => 0,
                BondOrder::Single => 1,
                BondOrder::Double => 2,
                BondOrder::Triple => 3,
                BondOrder::Quadruple => 4,
            }
        })
        .fold(0u8, u8::saturating_add)
}

#[cfg(test)]
mod tests;
