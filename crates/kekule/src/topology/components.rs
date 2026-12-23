//! Shared connected-component publication for subsets and structural editors.
use super::editor::fixed_counts::{bond_valence, settle};
use super::TopologyBuilder;
use crate::molecule::MoleculeProperties;
use crate::molecule::{
    AtomId, BondId, Graph, ImplicitHydrogens, MoleculeEditor, MoleculeError,
    MoleculePublicationError, SlotLiveness,
};
use crate::molecule::{StereoCarrier, StereoElement, StereoElementKind, StereoGroup};
use crate::properties::PropertyError;
use std::collections::{BTreeMap, VecDeque};

pub(super) struct ComponentDefinition {
    pub(super) id: super::MoleculeDefinitionId,
    pub(super) source_atoms: Vec<AtomId>,
    pub(super) source_bonds: Vec<BondId>,
}

/// The component and component-local ID of each source atom or bond slot;
/// `None` for one outside every component.
type LocalIds<Id> = [Option<(usize, Id)>];

/// Publishes the connected components of the atoms of `source_molecule`
/// that `selected` flags, one flag per atom slot, as new definitions. Fails
/// with the caller's own error, which wraps each cause.
///
/// A selected atom with a fixed implicit-hydrogen count gains a hydrogen for
/// each unit of bond valence it loses to unselected neighbors, as deleting
/// those neighbors in an editor gives it, and a stereo carrier that is a cut
/// hydrogen becomes the implicit hydrogen that replaces it when that is the
/// atom's only one.
pub(super) fn build_component_definitions<E, L: SlotLiveness>(
    source_molecule: &Graph<L>,
    source_properties: &MoleculeProperties,
    selected: &[bool],
    class: Option<(super::MoleculeClass, bool)>,
    builder: &mut TopologyBuilder,
) -> Result<Vec<ComponentDefinition>, E>
where
    E: From<MoleculeError>
        + From<MoleculePublicationError>
        + From<PropertyError>
        + From<super::TopologyBuildError>,
{
    debug_assert_eq!(selected.len(), source_molecule.atom_slot_count());
    let is_selected = |atom: AtomId| selected.get(atom.index()).copied().unwrap_or(false);
    let mut definitions = Vec::new();
    let mut visited = vec![false; source_molecule.atom_slot_count()];
    let mut components = Vec::new();
    let mut local_atoms = vec![None; source_molecule.atom_slot_count()];
    let mut local_bonds = vec![None; source_molecule.bond_slot_count()];
    let mut selected_count = 0;
    for seed in source_molecule.atom_ids() {
        if !is_selected(seed) {
            continue;
        }
        selected_count += 1;
        if std::mem::replace(&mut visited[seed.index()], true) {
            continue;
        }
        let mut queue = VecDeque::from([seed]);
        let mut component = Vec::new();
        while let Some(atom) = queue.pop_front() {
            component.push(atom);
            for neighbor in source_molecule.require_neighbors(atom)? {
                if is_selected(neighbor) && !std::mem::replace(&mut visited[neighbor.index()], true)
                {
                    queue.push_back(neighbor);
                }
            }
        }
        component.sort_unstable();
        let mut editor = MoleculeEditor::new();
        for &atom in &component {
            let mut value = source_molecule.require_atom(atom)?.clone();
            let (before, after) = cut_valence(source_molecule, &is_selected, atom)?;
            let settled = settle(&value, 0, before, after)
                .map_err(|count| MoleculeError::HydrogenCountOverflow { atom, count })?;
            if let Some(settled) = settled {
                value.hydrogens = ImplicitHydrogens::Fixed(settled.count);
                value.radical = settled.radical;
            }
            let target_atom = editor.add_atom(value)?;
            local_atoms[atom.index()] = Some((components.len(), target_atom));
        }
        components.push(ComponentDraft {
            editor,
            source_atoms: component,
            source_bonds: Vec::new(),
        });
    }
    // Every atom selected, in one component: the whole connected instance.
    let whole_instance_selected =
        selected_count == source_molecule.atom_count() && components.len() == 1;

    // Scan source bonds and stereo once for all components, rather than
    // scanning or cloning the whole source molecule for every fragment.
    for (source_bond, bond) in source_molecule.bonds() {
        let (Some((component, a)), Some((other_component, b))) =
            (local_atoms[bond.a().index()], local_atoms[bond.b().index()])
        else {
            continue;
        };
        debug_assert_eq!(component, other_component);
        let target_bond = components[component].editor.add_bond(a, b, bond.order)?;
        components[component].source_bonds.push(source_bond);
        local_bonds[source_bond.index()] = Some((component, target_bond));
    }
    let mut local_stereo = BTreeMap::new();
    // A cut protium of an atom whose capped count is exactly one is that
    // implicit hydrogen.
    let capped_hydrogen = |focus: AtomId, carrier: AtomId| {
        !is_selected(carrier)
            && source_molecule.atom(carrier).is_some_and(|atom| {
                atom.element.atomic_number() == 1 && atom.isotope.is_none_or(|mass| mass.get() == 1)
            })
            && local_of(&local_atoms, focus.index()).is_some_and(|(component, target)| {
                components[component]
                    .editor
                    .graph()
                    .atom(target)
                    .is_some_and(|atom| atom.hydrogens == ImplicitHydrogens::Fixed(1))
            })
    };
    let mut remapped = Vec::new();
    for (source_element, element) in source_molecule.stereo_elements() {
        if let Some(remapped_element) = remap_subset_stereo(
            source_molecule,
            element,
            &local_atoms,
            &local_bonds,
            &capped_hydrogen,
        ) {
            remapped.push((source_element, remapped_element));
        }
    }
    for (source_element, (component, element)) in remapped {
        let target_element = components[component].editor.add_stereo_element(element)?;
        local_stereo.insert(source_element, (component, target_element));
    }
    for (group_id, group) in source_molecule.stereo_groups() {
        let mut members_by_component = BTreeMap::<_, Vec<_>>::new();
        for member in &group.members {
            if let Some(&(component, target_element)) = local_stereo.get(member) {
                members_by_component
                    .entry(component)
                    .or_default()
                    .push(target_element);
            }
        }
        if members_by_component.len() > 1
            && group.kind != crate::molecule::StereoGroupKind::Absolute
        {
            return Err(MoleculeError::InvalidStereoReference(
                crate::molecule::StereoViolation::SplitCorrelatedStereoGroup { group: group_id },
            )
            .into());
        }
        for (component, members) in members_by_component {
            components[component].editor.add_stereo_group(StereoGroup {
                kind: group.kind,
                members,
            })?;
        }
    }

    for mut component in components {
        let properties = component.editor.properties_storage_mut();
        *properties.atoms_mut() = source_properties.atoms().raw().select_indices(
            &component
                .source_atoms
                .iter()
                .map(|atom| atom.index())
                .collect::<Vec<_>>(),
        )?;
        *properties.bonds_mut() = source_properties.bonds().raw().select_indices(
            &component
                .source_bonds
                .iter()
                .map(|bond| bond.index())
                .collect::<Vec<_>>(),
        )?;
        if whole_instance_selected {
            for (key, value) in source_properties.owner().iter() {
                properties.owner_mut().insert(key.clone(), value.clone())?;
            }
        }
        let target_molecule = component.editor.finish()?;
        let definition = builder.add_molecule_definition(target_molecule)?;
        if whole_instance_selected {
            if let Some((class, explicit)) = class {
                builder.preserve_molecule_class(definition, class, explicit)?;
            }
        }
        definitions.push(ComponentDefinition {
            id: definition,
            source_atoms: component.source_atoms,
            source_bonds: component.source_bonds,
        });
    }
    Ok(definitions)
}

#[derive(Debug, Default)]
struct ComponentDraft {
    editor: MoleculeEditor,
    source_atoms: Vec<AtomId>,
    source_bonds: Vec<BondId>,
}

/// The component and local ID of the source atom or bond in slot `index`.
fn local_of<Id: Copy>(ids: &LocalIds<Id>, index: usize) -> Option<(usize, Id)> {
    ids.get(index).copied().flatten()
}

/// `atom`'s bond valence in `molecule`, and within the atoms `selected`
/// accepts.
fn cut_valence<L: SlotLiveness>(
    molecule: &Graph<L>,
    selected: &dyn Fn(AtomId) -> bool,
    atom: AtomId,
) -> Result<(usize, usize), MoleculeError> {
    let mut before = 0;
    let mut after = 0;
    for (_, bond) in molecule.require_incident_bonds(atom)? {
        before += bond_valence(bond.order);
        if selected(bond.other_atom(atom)) {
            after += bond_valence(bond.order);
        }
    }
    Ok((before, after))
}

// Retain an assertion only when all its represented references survive in the
// same component, matching atom/bond deletion's stereo-pruning semantics: a
// cut hydrogen carrier survives as the implicit hydrogen `capped_hydrogen`
// says replaces it. A cumulene keeps its stereo only when its whole chain
// does.
fn remap_subset_stereo(
    molecule: &Graph<impl SlotLiveness>,
    element: &StereoElement,
    atoms: &LocalIds<AtomId>,
    bonds: &LocalIds<BondId>,
    capped_hydrogen: &dyn Fn(AtomId, AtomId) -> bool,
) -> Option<(usize, StereoElement)> {
    let component = match &element.kind {
        StereoElementKind::Tetrahedral(stereo) => local_of(atoms, stereo.center.index())?.0,
        StereoElementKind::DoubleBond(stereo) => local_of(bonds, stereo.bond.index())?.0,
        StereoElementKind::Axis(stereo) => local_of(bonds, stereo.axis.index())?.0,
        StereoElementKind::Allene(stereo) => local_of(atoms, stereo.center.index())?.0,
    };
    let chain_bond = match &element.kind {
        StereoElementKind::DoubleBond(stereo) => Some(stereo.bond),
        StereoElementKind::Allene(stereo) => molecule
            .incident_bonds(stereo.center)
            .and_then(|mut bonds| bonds.next())
            .map(|(bond, _)| bond),
        _ => None,
    };
    if let Some(chain) = chain_bond.and_then(|bond| molecule.cumulated_chain(bond)) {
        for pair in chain.windows(2) {
            let bond = molecule.bond_between(pair[0], pair[1])?;
            if local_of(bonds, bond.index())?.0 != component {
                return None;
            }
        }
    }
    let atom = |source: AtomId| {
        local_of(atoms, source.index())
            .and_then(|(owner, target)| (owner == component).then_some(target))
    };
    let bond = |source: BondId| {
        local_of(bonds, source.index())
            .and_then(|(owner, target)| (owner == component).then_some(target))
    };
    let carrier = |focus: AtomId, source| match source {
        StereoCarrier::Atom(source) if capped_hydrogen(focus, source) => {
            Some(StereoCarrier::ImplicitHydrogen)
        }
        StereoCarrier::Atom(source) => atom(source).map(StereoCarrier::Atom),
        other => Some(other),
    };
    let mut kind = element.kind.clone();
    match &mut kind {
        StereoElementKind::Tetrahedral(stereo) => {
            let center = stereo.center;
            stereo.center = atom(center)?;
            for value in &mut stereo.carriers {
                *value = carrier(center, *value)?;
            }
        }
        StereoElementKind::DoubleBond(stereo) => {
            stereo.bond = bond(stereo.bond)?;
            stereo.left_carrier = carrier(stereo.left, stereo.left_carrier)?;
            stereo.right_carrier = carrier(stereo.right, stereo.right_carrier)?;
            stereo.left = atom(stereo.left)?;
            stereo.right = atom(stereo.right)?;
        }
        StereoElementKind::Axis(stereo) => {
            stereo.axis = bond(stereo.axis)?;
            for value in &mut stereo.carriers {
                *value = match *value {
                    StereoCarrier::Atom(source) => StereoCarrier::Atom(atom(source)?),
                    other => other,
                };
            }
        }
        StereoElementKind::Allene(stereo) => {
            stereo.center = atom(stereo.center)?;
            stereo.left_carrier = carrier(stereo.left, stereo.left_carrier)?;
            stereo.right_carrier = carrier(stereo.right, stereo.right_carrier)?;
            stereo.left = atom(stereo.left)?;
            stereo.right = atom(stereo.right)?;
        }
    }
    Some((component, StereoElement::new(kind)))
}
