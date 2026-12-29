//! Biological assemblies a source states: mmCIF `_pdbx_struct_assembly`,
//! `_pdbx_struct_assembly_gen` and `_pdbx_struct_oper_list`, and PDB
//! `REMARK 350` biomolecules.
//!
//! An assembly the source states incompletely, whose operators are not
//! rotations, or that would take the source's operator uses past 100,000 is
//! left out of the report with an issue. [`crate::assembly`] builds the
//! structures they make.
use std::collections::BTreeMap;

use crate::assembly::{
    is_rotation, Assembly, AssemblyGenerator, AssemblyOperation, ROTATION_TOLERANCE,
};
use crate::diagnostics::FormatError;
use crate::math::{Matrix3, Vector3};
use crate::units::{ANGSTROM, CANONICAL_LENGTH_UNIT};

use super::atom_site::optional;
use super::types::{AssemblyOmissionReason, Finding};
use crate::cif::{MmcifBlock, MmcifCategory};
use crate::io::pdb::document::PdbBiomolecule;

/// The most operator uses the assemblies of one source hold together: an
/// operation that is the product of three operators uses three. Sizes are
/// counted before anything expands, so a damaged expression cannot ask for
/// an unbounded product. Real entries use a few thousand.
pub(super) const MAX_OPERATOR_USES: usize = 100_000;

/// A stated operator's entries in ångströms: the matrix by rows and the
/// vector, or `None` when any is missing or not a number.
pub(super) type OperatorEntries = Option<([[f64; 3]; 3], [f64; 3])>;

/// The operation one stated operator gives, checked to be a rotation and
/// made exactly one.
pub(super) fn operator(
    id: &str,
    entries: OperatorEntries,
) -> Result<AssemblyOperation, AssemblyOmissionReason> {
    let Some((matrix, vector)) = entries.filter(|(matrix, vector)| {
        matrix
            .iter()
            .flatten()
            .chain(vector)
            .all(|value| value.is_finite())
    }) else {
        return Err(AssemblyOmissionReason::UnreadableOperator {
            operator: id.to_owned(),
        });
    };
    let rotation = Matrix3::from_columns(
        Vector3::new(matrix[0][0], matrix[1][0], matrix[2][0]),
        Vector3::new(matrix[0][1], matrix[1][1], matrix[2][1]),
        Vector3::new(matrix[0][2], matrix[1][2], matrix[2][2]),
    );
    if !is_rotation(rotation, ROTATION_TOLERANCE) {
        return Err(AssemblyOmissionReason::NotRotation {
            operator: id.to_owned(),
        });
    }
    let scale = ANGSTROM
        .conversion_factor_to(CANONICAL_LENGTH_UNIT)
        .expect("lengths convert");
    Ok(AssemblyOperation {
        operators: vec![id.to_owned()],
        rotation: rotation.nearest_rotation(),
        translation: Vector3::new(vector[0], vector[1], vector[2]) * scale,
    })
}

/// One group of an operator expression, its numeric ranges not yet
/// expanded.
#[derive(Debug)]
struct Group<'a> {
    /// Identifiers, and ranges such as `1-60` as their first and last.
    items: Vec<Result<&'a str, (usize, usize)>>,
    /// The identifiers it names.
    len: usize,
}

impl Group<'_> {
    /// The identifiers, ranges expanded.
    fn ids(&self) -> Vec<String> {
        let mut ids = Vec::with_capacity(self.len);
        for item in &self.items {
            match *item {
                Ok(id) => ids.push(id.to_owned()),
                Err((first, last)) => ids.extend((first..=last).map(|n| n.to_string())),
            }
        }
        ids
    }
}

/// The groups of operator identifiers an mmCIF operator expression names,
/// left to right: `1` or `1,2,5` is one group, `(1-60)` one group of 60, and
/// `(1-60)(61-88)` two groups whose product it names. `None` when the
/// expression cannot be read.
fn expression_groups(expression: &str) -> Option<Vec<Group<'_>>> {
    let text = expression.trim();
    if text.is_empty() {
        return None;
    }
    if !text.contains(['(', ')']) {
        return group_items(text).map(|group| vec![group]);
    }
    let mut groups = Vec::new();
    let mut rest = text;
    loop {
        rest = rest.trim_start();
        if rest.is_empty() {
            return Some(groups);
        }
        let (group, after) = rest.strip_prefix('(')?.split_once(')')?;
        groups.push(group_items(group)?);
        rest = after;
    }
}

/// One comma-separated group; numeric ranges such as `1-60` stay
/// unexpanded.
fn group_items(group: &str) -> Option<Group<'_>> {
    let mut items = Vec::new();
    let mut len = 0_usize;
    for item in group.split(',') {
        let item = item.trim();
        if item.is_empty() || item.contains(|c: char| c.is_whitespace() || "()".contains(c)) {
            return None;
        }
        let range = item.split_once('-').and_then(|(first, last)| {
            Some((first.parse::<usize>().ok()?, last.parse::<usize>().ok()?))
        });
        match range {
            Some((first, last)) => {
                if first > last {
                    return None;
                }
                len = len.checked_add(last - first)?.checked_add(1)?;
                items.push(Err((first, last)));
            }
            None => {
                len = len.checked_add(1)?;
                items.push(Ok(item));
            }
        }
    }
    Some(Group { items, len })
}

/// The operations an expression names, as products of the operators in
/// `operators`: the rightmost group's operator applies first. `budget` is
/// the operator uses left for the source, and they are taken from it.
fn expression_operations(
    expression: &str,
    operators: &BTreeMap<String, OperatorEntries>,
    budget: &mut usize,
) -> Result<Vec<AssemblyOperation>, AssemblyOmissionReason> {
    let groups =
        expression_groups(expression).ok_or_else(|| AssemblyOmissionReason::Expression {
            expression: expression.to_owned(),
        })?;
    // Every group names at least one identifier, so the expanded groups hold
    // no more identifiers than the uses counted here.
    let count = groups
        .iter()
        .try_fold(1_usize, |count, group| count.checked_mul(group.len));
    let uses = count.and_then(|count| count.checked_mul(groups.len()));
    let (Some(count), Some(uses)) = (count, uses) else {
        return Err(AssemblyOmissionReason::TooManyOperations);
    };
    if uses > *budget {
        return Err(AssemblyOmissionReason::TooManyOperations);
    }
    *budget -= uses;
    let groups = groups.iter().map(Group::ids).collect::<Vec<_>>();
    let mut resolved = BTreeMap::<&str, AssemblyOperation>::new();
    for id in groups.iter().flatten() {
        if resolved.contains_key(id.as_str()) {
            continue;
        }
        let entries = operators
            .get(id)
            .ok_or_else(|| AssemblyOmissionReason::UnknownOperator {
                operator: id.clone(),
            })?;
        resolved.insert(id, operator(id, *entries)?);
    }
    let mut operations = Vec::with_capacity(count);
    let mut picks = vec![0_usize; groups.len()];
    for _ in 0..count {
        let mut picked = groups
            .iter()
            .zip(&picks)
            .map(|(group, &pick)| &resolved[group[pick].as_str()])
            .rev();
        let first = picked.next().expect("an expression has a group");
        let (mut rotation, mut translation) = (first.rotation, first.translation);
        for outer in picked {
            outer.apply_after(&mut rotation, &mut translation);
        }
        operations.push(AssemblyOperation {
            operators: groups
                .iter()
                .zip(&picks)
                .map(|(group, &pick)| group[pick].clone())
                .collect(),
            rotation,
            translation,
        });
        // The next pick, the last group fastest.
        for (pick, group) in picks.iter_mut().zip(&groups).rev() {
            *pick += 1;
            if *pick < group.len() {
                break;
            }
            *pick = 0;
        }
    }
    Ok(operations)
}

/// The assemblies an mmCIF block states, in `_pdbx_struct_assembly` order,
/// then those only `_pdbx_struct_assembly_gen` names. Those that cannot be
/// read are left out with an issue.
pub(super) fn read_mmcif_assemblies(
    block: &MmcifBlock,
    issues: &mut Vec<Finding>,
) -> Result<Vec<Assembly>, FormatError> {
    struct Stated {
        id: Option<String>,
        details: Option<String>,
        oligomeric_details: Option<String>,
        oligomeric_count: Option<usize>,
        line: Option<usize>,
        generators: Vec<(Vec<String>, String)>,
    }
    let text = |table: &MmcifCategory<'_>, row: usize, tag: &str| {
        optional(table, row, tag).map(str::to_owned)
    };
    let mut stated = Vec::<Stated>::new();
    if let Some(table) = block.category("_pdbx_struct_assembly")? {
        for row in 0..table.row_count() {
            stated.push(Stated {
                id: text(&table, row, "_pdbx_struct_assembly.id"),
                details: text(&table, row, "_pdbx_struct_assembly.details"),
                oligomeric_details: text(&table, row, "_pdbx_struct_assembly.oligomeric_details"),
                oligomeric_count: optional(&table, row, "_pdbx_struct_assembly.oligomeric_count")
                    .and_then(|count| count.parse().ok()),
                line: table.row_line(row),
                generators: Vec::new(),
            });
        }
    }
    if let Some(table) = block.category("_pdbx_struct_assembly_gen")? {
        for row in 0..table.row_count() {
            let id = text(&table, row, "_pdbx_struct_assembly_gen.assembly_id");
            let chains = optional(&table, row, "_pdbx_struct_assembly_gen.asym_id_list")
                .map(|list| {
                    list.split(',')
                        .map(str::trim)
                        .filter(|chain| !chain.is_empty())
                        .map(str::to_owned)
                        .collect()
                })
                .unwrap_or_default();
            let expression =
                text(&table, row, "_pdbx_struct_assembly_gen.oper_expression").unwrap_or_default();
            let index = match stated
                .iter()
                .position(|assembly| assembly.id.is_some() && assembly.id == id)
            {
                Some(index) => index,
                None => {
                    stated.push(Stated {
                        id,
                        details: None,
                        oligomeric_details: None,
                        oligomeric_count: None,
                        line: table.row_line(row),
                        generators: Vec::new(),
                    });
                    stated.len() - 1
                }
            };
            stated[index].generators.push((chains, expression));
        }
    }
    if stated.is_empty() {
        return Ok(Vec::new());
    }
    let mut operators = BTreeMap::<String, OperatorEntries>::new();
    if let Some(table) = block.category("_pdbx_struct_oper_list")? {
        for row in 0..table.row_count() {
            let Some(id) = optional(&table, row, "_pdbx_struct_oper_list.id") else {
                continue;
            };
            let number = |tag: String| optional(&table, row, &tag)?.parse::<f64>().ok();
            let mut matrix = [[0.0; 3]; 3];
            let mut vector = [0.0; 3];
            let mut complete = true;
            for (i, (row, shift)) in matrix.iter_mut().zip(&mut vector).enumerate() {
                for (j, entry) in row.iter_mut().enumerate() {
                    match number(format!(
                        "_pdbx_struct_oper_list.matrix[{}][{}]",
                        i + 1,
                        j + 1
                    )) {
                        Some(value) => *entry = value,
                        None => complete = false,
                    }
                }
                match number(format!("_pdbx_struct_oper_list.vector[{}]", i + 1)) {
                    Some(value) => *shift = value,
                    None => complete = false,
                }
            }
            operators.insert(id.to_owned(), complete.then_some((matrix, vector)));
        }
    }
    let mut assemblies = Vec::new();
    let mut budget = MAX_OPERATOR_USES;
    for assembly in stated {
        let omitted = |reason| Finding::AssemblyOmitted {
            assembly: assembly.id.clone(),
            reason,
            line: assembly.line,
        };
        let Some(id) = assembly.id.clone() else {
            issues.push(omitted(AssemblyOmissionReason::Unidentified));
            continue;
        };
        if assembly.generators.is_empty()
            || assembly
                .generators
                .iter()
                .any(|(chains, _)| chains.is_empty())
        {
            issues.push(omitted(AssemblyOmissionReason::NoGenerators));
            continue;
        }
        let generators = assembly
            .generators
            .iter()
            .map(|(chains, expression)| {
                Ok(AssemblyGenerator {
                    chains: chains.clone(),
                    operations: expression_operations(expression, &operators, &mut budget)?,
                })
            })
            .collect::<Result<Vec<_>, AssemblyOmissionReason>>();
        match generators {
            Ok(generators) => assemblies.push(Assembly {
                id,
                details: assembly.details,
                oligomeric_details: assembly.oligomeric_details,
                oligomeric_count: assembly.oligomeric_count,
                generators,
            }),
            Err(reason) => issues.push(omitted(reason)),
        }
    }
    Ok(assemblies)
}

/// The assemblies of a PDB entry's `REMARK 350` biomolecules, in source
/// order. A biomolecule is `author_defined_assembly` when it states an
/// author-determined unit, `software_defined_assembly` when it states a
/// software-determined one, and `author_and_software_defined_assembly` when
/// both; its oligomeric details are the author's unit, else the software's.
/// Those that cannot be read are left out with an issue.
pub(super) fn read_pdb_assemblies(
    biomolecules: &[PdbBiomolecule],
    issues: &mut Vec<Finding>,
) -> Vec<Assembly> {
    let mut assemblies = Vec::new();
    let mut budget = MAX_OPERATOR_USES;
    for biomolecule in biomolecules {
        let id = Some(biomolecule.id.clone()).filter(|id| !id.is_empty());
        let omitted = |reason| Finding::AssemblyOmitted {
            assembly: id.clone(),
            reason,
            line: Some(biomolecule.location.line()),
        };
        let Some(id) = id.clone() else {
            issues.push(omitted(AssemblyOmissionReason::Unidentified));
            continue;
        };
        if biomolecule.generators.is_empty()
            || biomolecule
                .generators
                .iter()
                .any(|generator| generator.chains.is_empty() || generator.operators.is_empty())
        {
            issues.push(omitted(AssemblyOmissionReason::NoGenerators));
            continue;
        }
        let uses = biomolecule
            .generators
            .iter()
            .map(|generator| generator.operators.len())
            .sum::<usize>();
        if uses > budget {
            issues.push(omitted(AssemblyOmissionReason::TooManyOperations));
            continue;
        }
        budget -= uses;
        let generators = biomolecule
            .generators
            .iter()
            .map(|generator| {
                let operations = generator
                    .operators
                    .iter()
                    .map(|(serial, rows)| {
                        let entries = match rows {
                            [Some(x), Some(y), Some(z)] => Some((
                                [[x[0], x[1], x[2]], [y[0], y[1], y[2]], [z[0], z[1], z[2]]],
                                [x[3], y[3], z[3]],
                            )),
                            _ => None,
                        };
                        operator(serial, entries)
                    })
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(AssemblyGenerator {
                    chains: generator.chains.clone(),
                    operations,
                })
            })
            .collect::<Result<Vec<_>, AssemblyOmissionReason>>();
        let details = match (&biomolecule.author_unit, &biomolecule.software_unit) {
            (Some(_), Some(_)) => Some("author_and_software_defined_assembly"),
            (Some(_), None) => Some("author_defined_assembly"),
            (None, Some(_)) => Some("software_defined_assembly"),
            (None, None) => None,
        };
        match generators {
            Ok(generators) => assemblies.push(Assembly {
                id,
                details: details.map(str::to_owned),
                oligomeric_details: biomolecule
                    .author_unit
                    .clone()
                    .or_else(|| biomolecule.software_unit.clone()),
                oligomeric_count: None,
                generators,
            }),
            Err(reason) => issues.push(omitted(reason)),
        }
    }
    assemblies
}

#[cfg(test)]
mod tests;
