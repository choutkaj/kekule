//! Validate represented chemistry and prepare ordered atom/connection rows.
use super::entities::{
    stated_author_id, AssignedEntityKind, AsymRow, AtomEntityAssignment, EntityPlan, EntityRow,
};
use super::implied::{
    mark_implied, residue_key, unstated_disulfides, ComponentTable, Implications, ReadBlock,
};
use super::one_based_serial;
use super::{fail, invalid_structure, MmcifWriteOptions};
use super::{MmcifSharedCategory, MmcifWriteErrorKind};
use crate::ccd::{structure_element_symbol, TemplateSources};
use crate::diagnostics::AtomField;
use crate::diagnostics::{Capitalized, Format, FormatError};
use crate::diagnostics::{UnrepresentablePolicy, WriteOmission};
use crate::io::macromolecular::connectivity::{link_sides, reads_as_metal_donor, writer_templates};
use crate::math::Point3;
use crate::molecule::{Atom, AtomId, BondOrder, ImplicitHydrogens};
use crate::structure::placement::ResidueNames;
use crate::structure::StructureView;
use crate::topology::{
    AtomSiteView, InstanceAtomId, MoleculeDefinition, MoleculeInstance, ResidueId,
};
use crate::units::{Quantity, UnitError, ANGSTROM, SQUARE_ANGSTROM};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, PartialEq)]
pub(super) struct AtomRow {
    pub(super) atom: InstanceAtomId,
    pub(super) residue: Option<ResidueId>,
    pub(super) entity_id: String,
    pub(super) asym_id: String,
    pub(super) group_pdb: String,
    pub(super) type_symbol: String,
    pub(super) label_atom_id: String,
    pub(super) label_alt_id: Option<String>,
    pub(super) label_comp_id: String,
    pub(super) label_seq_id: Option<i32>,
    pub(super) insertion_code: Option<String>,
    pub(super) position: Point3,
    pub(super) occupancy: Option<f64>,
    pub(super) b_factor: Option<f64>,
    pub(super) formal_charge: i8,
    pub(super) auth_seq_id: Option<String>,
    pub(super) auth_comp_id: String,
    pub(super) auth_asym_id: String,
    pub(super) auth_atom_id: String,
}

/// One bond of the structure, written as a `_struct_conn` row unless the reader
/// derives it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct ConnectionRow {
    pub(super) left: InstanceAtomId,
    pub(super) right: InstanceAtomId,
    pub(super) order: BondOrder,
    /// Perceived aromaticity, `None` before perception and for
    /// coordination between residues.
    pub(super) aromatic: Option<bool>,
    /// How the reader derives the bond, or `None` when the block states it.
    pub(super) implied: Option<Implied>,
}

/// Evidence from which an mmCIF reader derives a bond the block leaves out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Implied {
    /// The bundled component template of the bond's residue, which rebuilds
    /// all of that residue's bonds.
    Template,
    /// Polymer linkage between residues adjacent in sequence, within bonding
    /// distance in the written coordinates.
    PolymerLink,
    /// The block's own `_chem_comp_bond` table of a component no template
    /// covers.
    ComponentTable,
}

#[derive(Debug)]
pub(super) struct PreparedModel {
    pub(super) entities: Vec<EntityRow>,
    pub(super) asyms: Vec<AsymRow>,
    /// Each polymer entity's monomers, `_entity_poly_seq`, numbered from 1.
    pub(super) sequences: Vec<EntitySequence>,
    pub(super) atoms: Vec<AtomRow>,
    pub(super) connections: Vec<ConnectionRow>,
    /// The `_chem_comp_bond` tables of components no template covers.
    pub(super) component_tables: Vec<ComponentTable>,
    /// What the rows leave out, in report order: fixed implicit-hydrogen
    /// counts; the chemistry [`MmcifWriteOptions::chemistry`] omits;
    /// the provenance's coordination records that no longer match the
    /// structure; and dative bonds between residues, stated as `metalc` rows
    /// that readers record as coordination rather than bonds. Kinds with a
    /// zero count are listed too, and recording drops them.
    pub(super) omissions: Vec<WriteOmission>,
    /// The atoms readers bond from their distance that the structure leaves
    /// unbonded, each pair in row order: geometries count them together
    /// as [`WriteOmission::InferredBonds`].
    pub(super) inferred_bonds: BTreeSet<[InstanceAtomId; 2]>,
}

/// Counts of the chemistry the rows leave out, by kind.
#[derive(Debug, Default)]
struct OmittedChemistry {
    hydrogens: usize,
    isotopes: usize,
    radicals: usize,
    atom_maps: usize,
    /// Molecule instances.
    stereo: usize,
    bonds: usize,
}

pub(super) fn prepare_model(
    structure: StructureView<'_>,
    plan: EntityPlan,
    options: &MmcifWriteOptions,
) -> Result<PreparedModel, FormatError> {
    let EntityPlan {
        entities,
        asyms,
        atoms: assignments,
        coordination,
        omitted_coordination,
        sequences: known,
    } = plan;

    let mut atoms = Vec::new();
    let mut omitted = OmittedChemistry::default();
    let templates = writer_templates(
        Format::Mmcif,
        structure.topology(),
        options.components(),
        options.dictionary(),
    )?;
    let templates = templates.sources();
    let names = unnamed_site_names(structure, templates);
    for (id, molecule) in structure.topology().instance_records() {
        let definition = structure
            .topology()
            .instance(id)
            .expect("listed instances are topology molecules")
            .definition();
        validate_graph_chemistry(molecule, definition, options, &mut omitted)?;
        if definition.molecule().atom_ids().any(|atom| {
            structure
                .topology()
                .atom_site_of(molecule.qualify_atom(atom))
                .is_some()
        }) {
            collect_macro_rows(
                structure,
                molecule,
                definition,
                &assignments,
                &names,
                &mut atoms,
            )?;
        } else {
            collect_small_rows(structure, molecule, definition, &assignments, &mut atoms)?;
        }
    }

    // Rows follow dense atom order, so the interpreted block keeps this
    // topology's order and coordinate files written in it stay aligned.
    atoms.sort_by_key(|row| {
        structure
            .topology()
            .atom_index(row.atom)
            .expect("prepared atom-site row references a topology atom")
    });
    number_unsequenced_polymers(&mut atoms, &entities, &asyms, structure, templates);

    let atom_indexes = atoms
        .iter()
        .enumerate()
        .map(|(index, row)| (row.atom, index))
        .collect::<BTreeMap<_, _>>();
    validate_atom_identities(&atoms)?;
    let mut connections = Vec::new();
    for bond in structure.topology().bonds() {
        if bond.order == BondOrder::Zero {
            if options.chemistry == UnrepresentablePolicy::Fail {
                return Err(fail(MmcifWriteErrorKind::UnsupportedBondOrder {
                    bond: bond.id(),
                    order: bond.order,
                }));
            }
            omitted.bonds += 1;
            continue;
        }
        let [left, right] = bond.atoms().map(|atom| atom.id());
        connections.push(ConnectionRow {
            left,
            right,
            order: bond.order,
            aromatic: bond.is_aromatic(),
            implied: None,
        });
    }
    let elements = atoms
        .iter()
        .map(|row| {
            structure
                .topology()
                .atom(row.atom)
                .map(|atom| atom.atom().element)
                .ok_or_else(|| invalid_structure(format!("The topology has no {}.", row.atom)))
        })
        .collect::<Result<Vec<_>, _>>()?;
    // A sequence continues past the last modelled residue where the provenance
    // says so, or where its linking atom has a gap's fixed hydrogens.
    let mut lengths = sequence_lengths(&atoms, &entities, &known);
    let read_block = |lengths: &BTreeMap<String, i32>| {
        ReadBlock::new(
            templates,
            &atoms,
            &elements,
            &connections,
            &coordination,
            &atom_indexes,
            options.coordinate_precision,
            lengths,
        )
    };
    let mut block = read_block(&lengths);
    let open = open_after(
        &atoms,
        &block.fixed_hydrogens(&elements),
        structure,
        templates,
        &lengths,
    );
    if !open.is_empty() {
        for entity in &open {
            if let Some(length) = lengths.get_mut(entity) {
                *length += 1;
            }
        }
        block = read_block(&lengths);
    }
    let sequences = entity_sequences(&atoms, &lengths, &known);
    let polymer_entities = entities
        .iter()
        .filter(|entity| entity.kind == AssignedEntityKind::Polymer)
        .map(|entity| entity.id.as_str())
        .collect::<BTreeSet<_>>();
    let Implications {
        tables: component_tables,
        missing,
        unstated_links,
        misordered_links,
    } = mark_implied(
        &block,
        &atoms,
        &elements,
        &mut connections,
        options.coordinate_precision,
        |row| polymer_entities.contains(row.entity_id.as_str()),
    );
    if let Some(&[left, right]) = missing.first() {
        if options.chemistry == UnrepresentablePolicy::Fail {
            return Err(fail(MmcifWriteErrorKind::DictionaryBondMissing {
                atoms: [atoms[left].atom, atoms[right].atom],
            }));
        }
    }
    if let Some(&index) = misordered_links.first() {
        if options.chemistry == UnrepresentablePolicy::Fail {
            let ConnectionRow {
                left, right, order, ..
            } = connections[index];
            let bond = structure
                .topology()
                .bonds()
                .find(|bond| {
                    let [a, b] = bond.atoms().map(|atom| atom.id());
                    [a, b] == [left, right]
                })
                .ok_or_else(|| invalid_structure(format!("No bond joins {left} and {right}.")))?;
            return Err(fail(MmcifWriteErrorKind::UnsupportedBondOrder {
                bond: bond.id(),
                order,
            }));
        }
    }
    omitted.bonds += misordered_links.len();
    // No row keeps apart atoms that readers bond from their distance.
    let inferred = unstated_links
        .into_iter()
        .map(|[left, right]| [left.min(right), left.max(right)])
        .chain(unstated_disulfides(
            &block,
            &atoms,
            &elements,
            &connections,
            options.coordinate_precision,
        ))
        .collect::<BTreeSet<_>>();
    if let Some(&[left, right]) = inferred.first() {
        if options.chemistry == UnrepresentablePolicy::Fail {
            return Err(fail(MmcifWriteErrorKind::InferredBond {
                atoms: [atoms[left].atom, atoms[right].atom],
            }));
        }
    }
    // Fixed hydrogen counts have no mmCIF item; those a reader fixes again
    // are written as they are.
    let fixed = block.fixed_hydrogens(&elements);
    for (index, row) in atoms.iter().enumerate() {
        let atom = structure
            .topology()
            .atom(row.atom)
            .ok_or_else(|| invalid_structure(format!("The topology has no {}.", row.atom)))?;
        let hydrogens = atom.atom().hydrogens;
        if hydrogens == ImplicitHydrogens::default() || fixed.get(&index) == Some(&hydrogens) {
            continue;
        }
        let graph = atom.instance().definition().molecule().graph();
        if hydrogens == ImplicitHydrogens::Fixed(0)
            && block.reads_without_template(index)
            && reads_as_metal_donor(graph, row.atom.atom())
        {
            continue;
        }
        if options.implicit_hydrogens == UnrepresentablePolicy::Fail {
            return Err(fail(MmcifWriteErrorKind::UnsupportedAtomField {
                atom: row.atom,
                field: AtomField::Hydrogens,
            }));
        }
        omitted.hydrogens += 1;
    }
    // Readers derive the charges of templated residues. One they derive
    // differently, such as a stated 0 a residue without hydrogens ignores,
    // has no row that states it.
    let unread = block.unread_charges(&atoms, &connections);
    let first_unread = unread
        .first_key_value()
        .map(|(&row, &read)| (atoms[row].atom, atoms[row].formal_charge, read));
    if let Some((atom, charge, read)) = first_unread {
        if options.chemistry == UnrepresentablePolicy::Fail {
            return Err(fail(MmcifWriteErrorKind::ChargeNotReadBack {
                atom,
                charge,
                read,
            }));
        }
    }
    // Readers record coordination between residues rather than bond it, so
    // a structure's dative bond between residues does not read back as a bond.
    let coordination_bonds = connections
        .iter()
        .filter(|connection| {
            connection.order == BondOrder::Dative
                && residue_key(&atoms[atom_indexes[&connection.left]])
                    != residue_key(&atoms[atom_indexes[&connection.right]])
        })
        .count();
    // Coordination between residues is no bond; the provenance keeps it and the
    // block states it as `metalc`, which readers record the same way.
    connections.extend(coordination.into_iter().map(|[left, right]| ConnectionRow {
        left,
        right,
        order: BondOrder::Dative,
        aromatic: None,
        implied: None,
    }));
    // A polymer link another geometry stretches beyond bonding
    // distance is stated after all, so its partners are checked too.
    let selectors = ConnectionSelectors::new(&atoms);
    for connection in connections.iter().filter(|connection| {
        !matches!(
            connection.implied,
            Some(Implied::Template | Implied::ComponentTable)
        )
    }) {
        selectors.validate(connection.left, &atoms, &atom_indexes)?;
        selectors.validate(connection.right, &atoms, &atom_indexes)?;
    }
    let inferred_bonds = inferred
        .into_iter()
        .map(|pair| pair.map(|row| atoms[row].atom))
        .collect();
    Ok(PreparedModel {
        entities,
        asyms,
        sequences,
        atoms,
        connections,
        component_tables,
        omissions: vec![
            WriteOmission::ImplicitHydrogens {
                atoms: omitted.hydrogens,
            },
            WriteOmission::Isotopes {
                atoms: omitted.isotopes,
            },
            WriteOmission::Radicals {
                atoms: omitted.radicals,
            },
            WriteOmission::AtomMaps {
                atoms: omitted.atom_maps,
            },
            WriteOmission::Stereo {
                molecules: omitted.stereo,
            },
            WriteOmission::Bonds {
                bonds: omitted.bonds,
            },
            WriteOmission::Coordination {
                records: omitted_coordination,
            },
            WriteOmission::CoordinationBonds {
                bonds: coordination_bonds,
            },
            WriteOmission::DictionaryBonds {
                residues: missing.len(),
            },
            WriteOmission::FormalCharges {
                atoms: unread.len(),
                first: first_unread.map(|(atom, _, _)| atom),
            },
        ],
        inferred_bonds,
    })
}

/// Fails on chemistry mmCIF cannot carry unless `options` omits it, and
/// counts what it omits into `omitted`.
fn validate_graph_chemistry(
    molecule: &MoleculeInstance,
    definition: &MoleculeDefinition,
    options: &MmcifWriteOptions,
    omitted: &mut OmittedChemistry,
) -> Result<(), FormatError> {
    let strict = options.chemistry == UnrepresentablePolicy::Fail;
    let molecule_definition = definition.molecule();
    if molecule_definition.stereo_elements().next().is_some()
        || molecule_definition.stereo_groups().next().is_some()
    {
        if strict {
            return Err(fail(MmcifWriteErrorKind::UnsupportedStereo(molecule.id())));
        }
        omitted.stereo += 1;
    }
    for (atom_id, atom) in molecule_definition.atoms() {
        let atom_id = molecule.qualify_atom(atom_id);
        let isotope = atom.isotope.map(std::num::NonZero::get);
        let fields = [
            (
                structure_element_symbol(atom.element, isotope).is_none(),
                AtomField::Isotope,
            ),
            (atom.radical.is_some(), AtomField::Radical),
            (atom.atom_map.is_some(), AtomField::AtomMap),
        ];
        for (present, field) in fields {
            if !present {
                continue;
            }
            if strict {
                return Err(fail(MmcifWriteErrorKind::UnsupportedAtomField {
                    atom: atom_id,
                    field,
                }));
            }
            match field {
                AtomField::Isotope => omitted.isotopes += 1,
                AtomField::Radical => omitted.radicals += 1,
                _ => omitted.atom_maps += 1,
            }
        }
        if !(-8..=8).contains(&atom.formal_charge) {
            return Err(fail(MmcifWriteErrorKind::FormalChargeOutOfRange {
                atom: atom_id,
                charge: atom.formal_charge,
            }));
        }
    }
    Ok(())
}

fn collect_macro_rows(
    structure: StructureView<'_>,
    molecule: &MoleculeInstance,
    definition: &MoleculeDefinition,
    assignments: &BTreeMap<InstanceAtomId, AtomEntityAssignment>,
    names: &BTreeMap<InstanceAtomId, String>,
    rows: &mut Vec<AtomRow>,
) -> Result<(), FormatError> {
    for (atom_id, atom) in definition.molecule().atoms() {
        let qualified = molecule.qualify_atom(atom_id);
        let site = structure
            .topology()
            .atom_site_of(qualified)
            .ok_or_else(|| fail(MmcifWriteErrorKind::MissingAtomSite(qualified)))?;
        let residue = site.residue();
        let chain = residue.chain();
        let assignment = assignments
            .get(&qualified)
            .ok_or_else(|| fail(MmcifWriteErrorKind::MissingAtomSite(qualified)))?;
        if site
            .metadata()
            .label_asym_id
            .as_deref()
            .is_some_and(|value| value != chain.label_id())
        {
            return Err(fail(MmcifWriteErrorKind::InconsistentAtomSite {
                atom: qualified,
                field: AtomField::LabelAsymId,
            }));
        }
        if site
            .metadata()
            .type_symbol
            .as_deref()
            .is_some_and(|value| !value.eq_ignore_ascii_case(type_symbol(atom)))
        {
            return Err(fail(MmcifWriteErrorKind::InconsistentAtomSite {
                atom: qualified,
                field: AtomField::TypeSymbol,
            }));
        }
        let group_pdb = assignment.kind.default_group_pdb().to_owned();
        let label_atom_id = site
            .metadata()
            .label_atom_id
            .as_ref()
            .or(site.metadata().auth_atom_id.as_ref())
            .or_else(|| names.get(&qualified))
            .cloned()
            .ok_or_else(|| fail(MmcifWriteErrorKind::MissingAtomSite(qualified)))?;
        let label_comp_id = residue.label_comp_id().unwrap_or(residue.name()).to_owned();
        rows.push(AtomRow {
            atom: qualified,
            residue: Some(residue.id()),
            entity_id: assignment.entity_id.clone(),
            asym_id: assignment.asym_id.clone(),
            group_pdb,
            type_symbol: type_symbol(atom).to_owned(),
            label_atom_id: label_atom_id.clone(),
            label_alt_id: None,
            label_comp_id: label_comp_id.clone(),
            // Only a polymer's residues have places in a sequence.
            label_seq_id: residue
                .label_seq_id()
                .filter(|_| assignment.kind == AssignedEntityKind::Polymer),
            insertion_code: residue.insertion_code().map(str::to_owned),
            position: structure
                .position(qualified)
                .ok_or_else(|| missing_position(qualified))?
                .value_in(ANGSTROM)
                .map_err(|error| invalid_position(qualified).with_source(error))?,
            occupancy: structure.occupancy(dense_index(structure, qualified)?),
            b_factor: structure
                .b_factor(dense_index(structure, qualified)?)
                .map(written_b_factor)
                .transpose()
                .map_err(|error| invalid_b_factor(qualified).with_source(error))?,
            formal_charge: atom.formal_charge,
            auth_seq_id: residue
                .author_seq_id()
                .map(str::to_owned)
                .or_else(|| residue.label_seq_id().map(|value| value.to_string())),
            auth_comp_id: residue
                .author_comp_id()
                .map(str::to_owned)
                .unwrap_or(label_comp_id),
            // A blank author chain, as a PDB chain column states, takes one
            // name for all asyms of the chain.
            auth_asym_id: stated_author_id(site, chain)
                .map_or_else(|| assignment.author_asym_id.clone(), str::to_owned),
            auth_atom_id: site
                .metadata()
                .auth_atom_id
                .clone()
                .unwrap_or(label_atom_id),
        });
    }
    Ok(())
}

fn collect_small_rows(
    structure: StructureView<'_>,
    molecule: &MoleculeInstance,
    definition: &MoleculeDefinition,
    assignments: &BTreeMap<InstanceAtomId, AtomEntityAssignment>,
    rows: &mut Vec<AtomRow>,
) -> Result<(), FormatError> {
    for (atom_id, atom) in definition.molecule().atoms() {
        let qualified = molecule.qualify_atom(atom_id);
        let assignment = assignments
            .get(&qualified)
            .ok_or_else(|| fail(MmcifWriteErrorKind::MissingAtomSite(qualified)))?;
        let component_id = if assignment.kind == AssignedEntityKind::Water {
            "HOH"
        } else {
            "MOL"
        };
        let atom_name = if assignment.kind == AssignedEntityKind::Water {
            water_atom_name(definition.molecule(), atom_id)
        } else {
            generated_atom_name(atom.element.symbol(), atom_id)
        };
        rows.push(AtomRow {
            atom: qualified,
            residue: None,
            entity_id: assignment.entity_id.clone(),
            asym_id: assignment.asym_id.clone(),
            group_pdb: assignment.kind.default_group_pdb().to_owned(),
            type_symbol: type_symbol(atom).to_owned(),
            label_atom_id: atom_name.clone(),
            label_alt_id: None,
            label_comp_id: component_id.to_owned(),
            label_seq_id: None,
            insertion_code: None,
            position: structure
                .position(qualified)
                .ok_or_else(|| missing_position(qualified))?
                .value_in(ANGSTROM)
                .map_err(|error| invalid_position(qualified).with_source(error))?,
            occupancy: structure.occupancy(dense_index(structure, qualified)?),
            b_factor: structure
                .b_factor(dense_index(structure, qualified)?)
                .map(written_b_factor)
                .transpose()
                .map_err(|error| invalid_b_factor(qualified).with_source(error))?,
            formal_charge: atom.formal_charge,
            auth_seq_id: None,
            auth_comp_id: component_id.to_owned(),
            auth_asym_id: assignment.author_asym_id.clone(),
            auth_atom_id: atom_name,
        });
    }
    Ok(())
}

/// The Chemical Component Dictionary names of water atoms: `O`, `H1`, `H2`.
fn water_atom_name(molecule: &crate::molecule::Molecule, atom: AtomId) -> String {
    let hydrogen = molecule
        .atoms()
        .filter(|(_, candidate)| candidate.element.atomic_number() == 1)
        .position(|(id, _)| id == atom);
    match hydrogen {
        Some(index) => format!("H{}", index + 1),
        None => "O".to_owned(),
    }
}

/// The atom's `type_symbol`: its element alone for an isotope the format
/// cannot name, which validation rejects unless the caller omits it.
fn type_symbol(atom: &Atom) -> &'static str {
    structure_element_symbol(atom.element, atom.isotope.map(std::num::NonZero::get))
        .unwrap_or_else(|| atom.element.symbol())
}

/// Names for the atom sites that state no atom name: the element symbol
/// and the atom's 1-based number, else a name by residue as placement
/// names new atoms (see [`ResidueNames`]). Never a name the residue's other
/// atoms take or its component's template places elsewhere, so that
/// readers do not bond the atom where the name says.
fn unnamed_site_names(
    structure: StructureView<'_>,
    templates: TemplateSources<'_>,
) -> BTreeMap<InstanceAtomId, String> {
    let stated = |site: AtomSiteView<'_>| {
        site.metadata()
            .label_atom_id
            .clone()
            .or_else(|| site.metadata().auth_atom_id.clone())
    };
    let mut names = BTreeMap::new();
    for residue in structure.topology().residues() {
        if residue.atom_sites().all(|site| stated(site).is_some()) {
            continue;
        }
        let mut residue_names = ResidueNames::new(
            templates.named(residue.label_comp_id().unwrap_or(residue.name())),
            residue.atom_sites().filter_map(stated),
        );
        for site in residue.atom_sites().filter(|site| stated(*site).is_none()) {
            let atom = site.atom();
            // The first heavy neighbor in the residue.
            let parent = atom
                .neighbors()
                .filter(|neighbor| neighbor.atom().element.atomic_number() != 1)
                .find_map(|neighbor| {
                    let site = structure.topology().atom_site_of(neighbor.id())?;
                    (site.residue().id() == residue.id())
                        .then(|| stated(site).or_else(|| names.get(&neighbor.id()).cloned()))
                        .flatten()
                });
            let generated = generated_atom_name(atom.atom().element.symbol(), atom.id().atom());
            let name = if residue_names.claim(&generated) {
                generated
            } else {
                residue_names.allocate(atom.atom().element, parent.as_deref())
            };
            names.insert(atom.id(), name);
        }
    }
    names
}

fn generated_atom_name(symbol: &str, atom: AtomId) -> String {
    format!("{symbol}{}", one_based_serial(atom.raw()))
}

/// Rows by label asym and atom name, among which a `_struct_conn` partner
/// selector must match exactly one: the one with its component, and its
/// label sequence number, author sequence number, and insertion code where
/// it states them, as the reader matches partners.
struct ConnectionSelectors<'a> {
    by_name: BTreeMap<(&'a str, &'a str), Vec<&'a AtomRow>>,
}

impl<'a> ConnectionSelectors<'a> {
    fn new(rows: &'a [AtomRow]) -> Self {
        let mut by_name = BTreeMap::<_, Vec<_>>::new();
        for row in rows {
            by_name
                .entry((row.asym_id.as_str(), row.label_atom_id.as_str()))
                .or_default()
                .push(row);
        }
        Self { by_name }
    }

    fn validate(
        &self,
        atom: InstanceAtomId,
        rows: &[AtomRow],
        indexes: &BTreeMap<InstanceAtomId, usize>,
    ) -> Result<(), FormatError> {
        let row = &rows[*indexes
            .get(&atom)
            .ok_or_else(|| invalid_structure(format!("{} has no atom row.", Capitalized(atom))))?];
        let stated = |field: &Option<String>, candidate: &Option<String>| {
            field.is_none() || field == candidate
        };
        let matches = self
            .by_name
            .get(&(row.asym_id.as_str(), row.label_atom_id.as_str()))
            .map_or(0, |candidates| {
                candidates
                    .iter()
                    .filter(|candidate| {
                        candidate.label_comp_id == row.label_comp_id
                            && row
                                .label_seq_id
                                .is_none_or(|sequence| candidate.label_seq_id == Some(sequence))
                            && stated(&row.auth_seq_id, &candidate.auth_seq_id)
                            && stated(&row.insertion_code, &candidate.insertion_code)
                    })
                    .count()
            });
        if matches != 1 {
            return Err(fail(MmcifWriteErrorKind::AmbiguousConnectionSelector(atom)));
        }
        Ok(())
    }
}

/// mmCIF sequences every polymer residue by `label_seq_id`. Sources that
/// number residues by author alone, as PDB does, leave a polymer asym without
/// one; its residues are numbered in chain order. Unobserved residues are
/// unknown, so the numbers count observed residues only. They start at 2
/// when the first residue's linking atom has a fixed hydrogen count, as an
/// `N` after a gap does, so readers keep the chain open there.
fn number_unsequenced_polymers(
    rows: &mut [AtomRow],
    entities: &[EntityRow],
    asyms: &[AsymRow],
    structure: StructureView<'_>,
    templates: TemplateSources<'_>,
) {
    let hierarchy = structure.topology().hierarchy();
    let polymers = entities
        .iter()
        .filter(|entity| entity.kind == AssignedEntityKind::Polymer)
        .map(|entity| entity.id.as_str())
        .collect::<BTreeSet<_>>();
    let chain_position = |residue: ResidueId| {
        hierarchy
            .chain_residues(hierarchy.residue_chain(residue))
            .iter()
            .position(|candidate| *candidate == residue)
            .expect("a chain lists its residues")
    };
    for asym in asyms
        .iter()
        .filter(|asym| polymers.contains(asym.entity_id.as_str()))
    {
        let in_asym = |row: &&mut AtomRow| row.asym_id == asym.id;
        if rows
            .iter_mut()
            .filter(in_asym)
            .any(|row| row.label_seq_id.is_some())
        {
            continue;
        }
        let mut residues = rows
            .iter_mut()
            .filter(in_asym)
            .filter_map(|row| row.residue)
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        residues.sort_by_key(|residue| chain_position(*residue));
        let open = residues
            .first()
            .is_some_and(|&first| opens_before(rows, first, structure, templates));
        let numbers = residues
            .into_iter()
            .zip(if open { 2 } else { 1 }..)
            .collect::<BTreeMap<_, i32>>();
        for row in rows.iter_mut().filter(in_asym) {
            row.label_seq_id = row.residue.map(|residue| numbers[&residue]);
        }
    }
}

/// Whether the leading linking atom of `residue`, a peptide's `N` or a
/// nucleotide's `P`, has a fixed hydrogen count and no bond to another
/// residue: the chain continues before it.
fn opens_before(
    rows: &[AtomRow],
    residue: ResidueId,
    structure: StructureView<'_>,
    templates: TemplateSources<'_>,
) -> bool {
    let topology = structure.topology();
    rows.iter()
        .filter(|row| row.residue == Some(residue))
        .any(|row| {
            let Some((component, _)) = templates.named(&row.label_comp_id) else {
                return false;
            };
            if !link_sides(component.linking())[0].contains(&row.label_atom_id.as_str()) {
                return false;
            }
            let Some(atom) = topology.atom(row.atom) else {
                return false;
            };
            matches!(atom.atom().hydrogens, ImplicitHydrogens::Fixed(_))
                && !topology.bonds().any(|bond| {
                    let [a, b] = bond.atoms().map(|atom| atom.id());
                    let other = match (a == row.atom, b == row.atom) {
                        (true, _) => b,
                        (_, true) => a,
                        _ => return false,
                    };
                    rows.iter()
                        .find(|candidate| candidate.atom == other)
                        .is_none_or(|candidate| candidate.residue != Some(residue))
                })
        })
}

/// The number of monomers of each polymer entity's sequence, by entity ID:
/// its last numbered residue's, or the provenance's last monomer's.
fn sequence_lengths(
    rows: &[AtomRow],
    entities: &[EntityRow],
    known: &BTreeMap<String, BTreeMap<i32, String>>,
) -> BTreeMap<String, i32> {
    let mut lengths = BTreeMap::new();
    for entity in entities
        .iter()
        .filter(|entity| entity.kind == AssignedEntityKind::Polymer)
    {
        let modelled = rows
            .iter()
            .filter(|row| row.entity_id == entity.id)
            .filter_map(|row| row.label_seq_id)
            .max();
        let stated = known
            .get(&entity.id)
            .and_then(|monomers| monomers.keys().copied().max());
        if let Some(length) = modelled.max(stated) {
            lengths.insert(entity.id.clone(), length);
        }
    }
    lengths
}

/// The polymer entities whose last monomer is modelled, and whose linking
/// atom to the next, a peptide's `C` or a nucleotide's `O3'`, has fixed
/// hydrogens that readers do not fix again (`fixed`, by row): their
/// sequence continues past it.
fn open_after(
    rows: &[AtomRow],
    fixed: &BTreeMap<usize, ImplicitHydrogens>,
    structure: StructureView<'_>,
    templates: TemplateSources<'_>,
    lengths: &BTreeMap<String, i32>,
) -> BTreeSet<String> {
    let topology = structure.topology();
    rows.iter()
        .enumerate()
        .filter(|(index, row)| {
            if row.label_seq_id.is_none()
                || row.label_seq_id != lengths.get(&row.entity_id).copied()
            {
                return false;
            }
            let Some((component, _)) = templates.named(&row.label_comp_id) else {
                return false;
            };
            if !link_sides(component.linking())[1].contains(&row.label_atom_id.as_str()) {
                return false;
            }
            topology.atom(row.atom).is_some_and(|atom| {
                let hydrogens = atom.atom().hydrogens;
                matches!(hydrogens, ImplicitHydrogens::Fixed(_))
                    && fixed.get(index) != Some(&hydrogens)
            })
        })
        .map(|(_, row)| row.entity_id.clone())
        .collect()
}

/// A polymer entity's ID and the components at each of its places.
pub(super) type EntitySequence = (String, Vec<Vec<String>>);

/// Each polymer entity's monomers: the modelled residues at each number, more
/// than one where the entity's asyms differ, the provenance's monomer where
/// none is modelled, and `UNK` where neither is known.
fn entity_sequences(
    rows: &[AtomRow],
    lengths: &BTreeMap<String, i32>,
    known: &BTreeMap<String, BTreeMap<i32, String>>,
) -> Vec<EntitySequence> {
    let mut modelled = BTreeMap::<(&str, i32), Vec<String>>::new();
    for row in rows {
        if let Some(position) = row.label_seq_id {
            let components = modelled.entry((&row.entity_id, position)).or_default();
            if !components.contains(&row.label_comp_id) {
                components.push(row.label_comp_id.clone());
            }
        }
    }
    lengths
        .iter()
        .map(|(entity, &length)| {
            let monomers = (1..=length)
                .map(|number| {
                    modelled
                        .remove(&(entity.as_str(), number))
                        .unwrap_or_else(|| {
                            let known =
                                known.get(entity).and_then(|monomers| monomers.get(&number));
                            vec![known.map_or("UNK", String::as_str).to_owned()]
                        })
                })
                .collect();
            (entity.clone(), monomers)
        })
        .collect()
}

fn validate_atom_identities(rows: &[AtomRow]) -> Result<(), FormatError> {
    let mut identities = BTreeSet::new();
    for row in rows {
        let residue = if let Some(sequence) = row.label_seq_id {
            format!(
                "label:{sequence}:{}",
                row.insertion_code.as_deref().unwrap_or("")
            )
        } else if let Some(sequence) = &row.auth_seq_id {
            format!(
                "auth:{sequence}:{}",
                row.insertion_code.as_deref().unwrap_or("")
            )
        } else {
            format!("unsequenced:{:?}", row.residue)
        };
        if !identities.insert((row.asym_id.clone(), residue, row.label_atom_id.clone())) {
            return Err(fail(MmcifWriteErrorKind::DuplicateAtomIdentity(row.atom)));
        }
    }
    Ok(())
}

/// A B factor in Å²: rounded to 15 significant digits where that reads back
/// as the same stored value, so that the noise of the unit conversion does not
/// show (`13.77`, not `13.769999999999998`).
fn written_b_factor(stored: Quantity<f64>) -> Result<f64, UnitError> {
    let value = stored.value_in(SQUARE_ANGSTROM)?;
    let rounded = format!("{value:.14e}")
        .parse()
        .expect("a formatted number reads back");
    let read = Quantity::new(rounded, SQUARE_ANGSTROM).value_in(stored.unit())?;
    Ok(if read == stored.into_value() {
        rounded
    } else {
        value
    })
}

fn missing_position(atom: InstanceAtomId) -> FormatError {
    invalid_structure(format!("{} has no position.", Capitalized(atom)))
}

fn invalid_position(atom: InstanceAtomId) -> FormatError {
    invalid_structure(format!("The position of {atom} is invalid."))
}

fn invalid_b_factor(atom: InstanceAtomId) -> FormatError {
    invalid_structure(format!("The B factor of {atom} is invalid."))
}

pub(super) fn validate_geometry(
    model: &PreparedModel,
    candidate: &PreparedModel,
    geometry: usize,
) -> Result<(), FormatError> {
    if candidate.entities != model.entities {
        return Err(fail(MmcifWriteErrorKind::IncompatibleGeometry {
            geometry,
            category: MmcifSharedCategory::Entities,
        }));
    }
    if candidate.asyms != model.asyms {
        return Err(fail(MmcifWriteErrorKind::IncompatibleGeometry {
            geometry,
            category: MmcifSharedCategory::StructuralAsymmetry,
        }));
    }
    let bonds = |model: &PreparedModel| {
        model
            .connections
            .iter()
            .map(|connection| (connection.left, connection.right, connection.order))
            .collect::<Vec<_>>()
    };
    if bonds(candidate) != bonds(model) {
        return Err(fail(MmcifWriteErrorKind::IncompatibleGeometry {
            geometry,
            category: MmcifSharedCategory::Connectivity,
        }));
    }
    if candidate.atoms.len() != model.atoms.len()
        || candidate
            .atoms
            .iter()
            .zip(&model.atoms)
            .any(|(left, right)| !same_static_atom_row(left, right))
    {
        return Err(fail(MmcifWriteErrorKind::IncompatibleGeometry {
            geometry,
            category: MmcifSharedCategory::AtomSites,
        }));
    }
    Ok(())
}

fn same_static_atom_row(left: &AtomRow, right: &AtomRow) -> bool {
    left.atom == right.atom
        && left.residue == right.residue
        && left.entity_id == right.entity_id
        && left.asym_id == right.asym_id
        && left.group_pdb == right.group_pdb
        && left.type_symbol == right.type_symbol
        && left.label_atom_id == right.label_atom_id
        && left.label_alt_id == right.label_alt_id
        && left.label_comp_id == right.label_comp_id
        && left.label_seq_id == right.label_seq_id
        && left.insertion_code == right.insertion_code
        && left.formal_charge == right.formal_charge
        && left.auth_seq_id == right.auth_seq_id
        && left.auth_comp_id == right.auth_comp_id
        && left.auth_asym_id == right.auth_asym_id
        && left.auth_atom_id == right.auth_atom_id
}

fn dense_index(
    structure: StructureView<'_>,
    atom: InstanceAtomId,
) -> Result<crate::topology::TopologyAtomIndex, FormatError> {
    structure
        .topology()
        .atom_index(atom)
        .ok_or_else(|| invalid_structure(format!("The topology has no {atom}.")))
}

#[cfg(test)]
mod tests;
