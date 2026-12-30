//! Assembles interpreted coordinate models, each under one or several
//! alternate-location selections, into one shared-topology, unordered
//! structure set.
use crate::provenance::StructureProvenance;
use std::collections::BTreeSet;
use std::sync::Arc;

use crate::diagnostics::{DiagnosticKind, Format, FormatError, FormatErrorDetail};
use crate::structure::{Geometry, StructureSet, StructureSetError};

use super::types::{
    structure_set_error, StructureInterpretation, StructureSetInterpretOptions,
    StructureSetInterpretation,
};
use super::{PreparedSource, SourceContent};

/// Interprets explicitly selected or all of the `available` coordinate models
/// of one source as one shared-topology unordered structure set.
pub(super) fn interpret_models(
    available: Vec<String>,
    options: StructureSetInterpretOptions,
    source: impl Fn(&StructureSetInterpretOptions) -> Result<SourceContent, FormatError>,
) -> Result<StructureSetInterpretation, FormatError> {
    check_options(&options)?;
    if available.is_empty() {
        return Err(no_coordinate_models());
    }
    let selected = options
        .model_ids
        .clone()
        .unwrap_or_else(|| available.clone());
    let mut seen = BTreeSet::new();
    for model in &selected {
        if !seen.insert(model.clone()) {
            return Err(structure_set_error(
                DiagnosticKind::Inconsistent,
                format!("Coordinate model {model:?} is requested twice."),
                FormatErrorDetail::DuplicateRequestedModel {
                    model_id: model.clone(),
                },
            ));
        }
        if !available.contains(model) {
            return Err(structure_set_error(
                DiagnosticKind::Inconsistent,
                format!("Coordinate model {model:?} does not exist."),
                FormatErrorDetail::UnknownRequestedModel {
                    model_id: model.clone(),
                },
            ));
        }
    }

    // One prepared source per conformation, each choosing alternate
    // locations by its own policy; without conformations, one by the set's.
    let policies = match &options.conformations {
        Some(policies) => policies.iter().map(Some).collect::<Vec<_>>(),
        None => vec![None],
    };
    let mut prepared = Vec::with_capacity(policies.len());
    for (selection, policy) in policies.into_iter().enumerate() {
        let failed = |error: FormatError| match policy {
            Some(_) => in_conformation(error, selection),
            None => in_model(error, selected[0].clone()),
        };
        let source = source(&options).map_err(failed)?;
        let policy = policy.unwrap_or(&options.altloc_policy);
        prepared.push(
            PreparedSource::new(source, policy, options.cancellation.clone()).map_err(failed)?,
        );
    }
    let conformations = options.conformations.is_some();
    let count = prepared.len();
    let mut geometries = selected
        .into_iter()
        .flat_map(|model_id| (0..count).map(move |selection| (model_id.clone(), selection)));
    let mut interpret = |(model_id, selection): (String, usize)| {
        prepared[selection]
            .interpret_model(&model_id)
            .map_err(|error| match conformations {
                true => in_conformation(error, selection),
                false => in_model(error, model_id),
            })
    };
    let first = interpret(
        geometries
            .next()
            .expect("validated nonempty model selection"),
    )?;
    assemble(first, geometries.map(interpret))
}

/// Fails when `options` selects an empty list of models or conformations.
pub(super) fn check_options(options: &StructureSetInterpretOptions) -> Result<(), FormatError> {
    if options.model_ids.as_ref().is_some_and(Vec::is_empty) {
        return Err(empty_model_selection());
    }
    if options.conformations.as_ref().is_some_and(Vec::is_empty) {
        return Err(empty_conformation_selection());
    }
    Ok(())
}

/// Interpreting the zero-based conformation `selection` failed with `error`.
fn in_conformation(error: FormatError, selection: usize) -> FormatError {
    error.with_detail(FormatErrorDetail::Conformation { selection })
}

/// An explicit conformation selection is empty.
fn empty_conformation_selection() -> FormatError {
    structure_set_error(
        DiagnosticKind::Inconsistent,
        "The conformation selection is empty.",
        FormatErrorDetail::EmptyConformationSelection,
    )
}

/// An explicit coordinate-model selection is empty.
fn empty_model_selection() -> FormatError {
    structure_set_error(
        DiagnosticKind::Inconsistent,
        "The coordinate model selection is empty.",
        FormatErrorDetail::EmptyModelSelection,
    )
}

/// The source contains no coordinate models.
pub(super) fn no_coordinate_models() -> FormatError {
    structure_set_error(
        DiagnosticKind::Inconsistent,
        "The input has no coordinate models.",
        FormatErrorDetail::NoCoordinateModels,
    )
}

/// Interpreting coordinate model `model_id` failed with `error`.
fn in_model(error: FormatError, model_id: String) -> FormatError {
    error.with_detail(FormatErrorDetail::Model { model_id })
}

fn inconsistent_atom_set(model_id: String) -> FormatError {
    structure_set_error(
        DiagnosticKind::Inconsistent,
        format!("Coordinate model {model_id:?} has other atoms than the first model."),
        FormatErrorDetail::InconsistentAtomSet { model_id },
    )
}

fn inconsistent_dense_atom_order(model_id: String) -> FormatError {
    structure_set_error(
        DiagnosticKind::Inconsistent,
        format!("Coordinate model {model_id:?} orders its atoms differently from the first model."),
        FormatErrorDetail::InconsistentDenseAtomOrder { model_id },
    )
}

fn assembly_error(error: StructureSetError) -> FormatError {
    FormatError::interpret(
        Format::Mmcif,
        DiagnosticKind::Chemistry,
        "Cannot assemble the structure set.",
    )
    .with_source(error)
}

fn assemble(
    first: StructureInterpretation,
    remaining: impl Iterator<Item = Result<StructureInterpretation, FormatError>>,
) -> Result<StructureSetInterpretation, FormatError> {
    let shared_topology = first.structure.shared_topology();
    let shared_atom_identity = provenance_identity(&first.provenance);
    let mut set = StructureSet::new(Arc::clone(&shared_topology));
    let (first_structure, first_provenance, first_report) = first.into_parts();
    set.push(Geometry::from_structure(first_structure))
        .map_err(assembly_error)?;
    let mut provenances = vec![first_provenance];
    let mut reports = vec![first_report];
    for interpreted in remaining {
        let (structure, provenance, report) = interpreted?.into_parts();
        let model_id = provenance
            .selected_model()
            .expect("interpreted model has a source ID")
            .to_owned();
        let atom_identity = provenance_identity(&provenance);
        if atom_identity != shared_atom_identity {
            return Err(if sorted(&atom_identity) != sorted(&shared_atom_identity) {
                inconsistent_atom_set(model_id)
            } else {
                inconsistent_dense_atom_order(model_id)
            });
        }
        // Equality compares atoms, bonds, stereo, and hierarchy in order.
        if *shared_topology != *structure.topology() {
            return Err(structure_set_error(
                DiagnosticKind::Inconsistent,
                format!(
                    "Coordinate model {model_id:?} differs from the first model in its molecules, chemistry, bonds or residues."
                ),
                FormatErrorDetail::InconsistentTopology { model_id },
            ));
        }
        set.push(Geometry::from_structure(structure))
            .map_err(assembly_error)?;
        provenances.push(provenance);
        reports.push(report);
    }
    Ok(StructureSetInterpretation {
        set,
        provenance: provenances,
        reports,
    })
}

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct ProvenanceAtomIdentity {
    atom_name: String,
    component_id: String,
    asym_id: String,
    auth_asym_id: Option<String>,
    entity_id: Option<String>,
    label_sequence_id: Option<i32>,
    author_sequence_id: Option<String>,
    insertion_code: Option<String>,
    occurrence: Option<usize>,
}

fn sorted(atoms: &[ProvenanceAtomIdentity]) -> Vec<ProvenanceAtomIdentity> {
    let mut atoms = atoms.to_vec();
    atoms.sort_unstable();
    atoms
}

/// The identity of each atom of `provenance`, in atom order.
fn provenance_identity(provenance: &StructureProvenance) -> Vec<ProvenanceAtomIdentity> {
    provenance
        .atoms
        .iter()
        .flatten()
        .map(|atom| ProvenanceAtomIdentity {
            atom_name: atom.atom_name.clone(),
            component_id: atom.component_id.clone(),
            asym_id: atom.asym_id.clone(),
            auth_asym_id: atom.auth_asym_id.clone(),
            entity_id: atom.entity_id.clone(),
            label_sequence_id: atom.label_sequence_id,
            author_sequence_id: atom.author_sequence_id.clone(),
            insertion_code: atom.insertion_code.clone(),
            occurrence: atom.occurrence,
        })
        .collect()
}
