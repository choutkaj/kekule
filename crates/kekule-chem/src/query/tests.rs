use super::expression::MAX_QUERY_EXPRESSION_DEPTH;
use super::graph::MAX_QUERY_TOTAL_ATOMS;
use crate::diagnostics::ChemistryErrorKind;
use crate::query::*;
use crate::smarts::{self};
use crate::substructure::*;
use kekule_core::diagnostics::{LimitExceeded, Resource};

use crate::perception::Perception;
use crate::test_fixtures::carbon;
use kekule_core::molecule::{BondOrder, Element};
use kekule_core::topology::Topology;

/// `molecule` with nothing perceived.
fn bare(molecule: Topology) -> (Topology, Perception) {
    let perception = Perception::empty(&molecule);
    (molecule, perception)
}

/// `molecule` and its perception as a match target.
fn prepared(molecule: &(Topology, Perception)) -> PreparedTarget<'_> {
    PreparedTarget::new(&molecule.0, &molecule.1).unwrap()
}

fn manual_element_query(symbol: &str) -> QueryGraph {
    let mut builder = QueryGraph::builder();
    builder
        .add_atom(AtomExpression::predicate(AtomPredicate::Element(
            Element::from_symbol(symbol).expect("known test element"),
        )))
        .expect("query atom");
    builder.build().expect("non-empty query")
}

#[test]
fn query_graph_builder_bounds_total_atoms() {
    let graph = |atoms: usize| {
        let mut builder = QueryGraphBuilder::with_capacity(atoms, 0);
        for _ in 0..atoms {
            builder
                .add_atom(AtomExpression::predicate(AtomPredicate::Element(
                    Element::C,
                )))
                .unwrap();
        }
        builder.build()
    };
    assert_eq!(
        graph(MAX_QUERY_TOTAL_ATOMS).map(|graph| graph.atom_count()),
        Ok(4_096)
    );
    let error = graph(MAX_QUERY_TOTAL_ATOMS + 1).expect_err("the query is too large");
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::Limit(LimitExceeded::new(Resource::Atoms, 4_096, 4_097))
    );
    assert!(error.to_string().starts_with("The query exceeded its "));
}

#[test]
fn query_graph_is_distinct_from_the_concrete_molecule_kernel() {
    let mut builder = QueryGraphBuilder::with_capacity(2, 1);
    let carbon = builder
        .add_atom(AtomExpression::predicate(AtomPredicate::Element(
            Element::from_symbol("C").unwrap(),
        )))
        .unwrap();
    let hetero = builder
        .add_atom(
            AtomExpression::any([
                AtomExpression::predicate(AtomPredicate::Element(
                    Element::from_symbol("N").unwrap(),
                )),
                AtomExpression::predicate(AtomPredicate::Element(
                    Element::from_symbol("O").unwrap(),
                )),
            ])
            .unwrap(),
        )
        .unwrap();
    let bond = builder
        .add_bond(carbon, hetero, BondExpression::always())
        .unwrap();
    assert_eq!(
        builder
            .add_bond(carbon, hetero, BondExpression::always())
            .map_err(|error| error.kind().clone()),
        Err(ChemistryErrorKind::DuplicateQueryBond {
            a: carbon,
            b: hetero
        })
    );

    let graph = builder.build().unwrap();
    assert_eq!((graph.atom_count(), graph.bond_count()), (2, 1));
    assert_eq!(graph.bond_between(carbon, hetero), Some(bond));
    assert_eq!(
        graph.neighbors(carbon).unwrap().collect::<Vec<_>>(),
        vec![hetero]
    );
}

#[test]
fn query_expressions_normalize_constants_and_enforce_depth_bounds() {
    let carbon =
        AtomExpression::predicate(AtomPredicate::Element(Element::from_symbol("C").unwrap()));
    let expression = AtomExpression::all([
        AtomExpression::always(),
        AtomExpression::all([carbon.clone()]).unwrap(),
    ])
    .unwrap();
    assert_eq!(expression, carbon);

    let oxygen =
        AtomExpression::predicate(AtomPredicate::Element(Element::from_symbol("O").unwrap()));
    let mut deep = AtomExpression::all([carbon.clone(), oxygen]).unwrap();
    while deep.depth() < MAX_QUERY_EXPRESSION_DEPTH {
        deep = AtomExpression::all([deep.negate().unwrap(), carbon.clone()]).unwrap();
    }
    assert_eq!(deep.depth(), MAX_QUERY_EXPRESSION_DEPTH);
    let error = deep.negate().expect_err("the expression is too deep");
    assert!(matches!(
        error.kind(),
        ChemistryErrorKind::Limit(limit) if limit.resource() == Resource::ExpressionDepth
    ));
    assert!(error
        .to_string()
        .starts_with("The query expression exceeded its "));
}

#[test]
fn matcher_requires_only_the_perception_used_by_the_ir() {
    let mut raw = kekule_core::topology::TopologyEditor::new();
    let first = raw.add_atom(carbon()).expect("atom identifier capacity");
    let second = raw.add_atom(carbon()).expect("atom identifier capacity");
    raw.add_bond(first, second, BondOrder::Single).unwrap();
    let elemental = manual_element_query("C");
    let raw = bare(raw.into_unchecked());
    assert_eq!(prepared(&raw).all(&elemental).unwrap().len(), 2);

    for (smarts, perception) in [
        ("C", QueryPerception::Aromaticity),
        ("[R]", QueryPerception::RingMembership),
        ("[H1]", QueryPerception::Valence),
        ("[X4]", QueryPerception::Valence),
        ("[!X4]", QueryPerception::Valence),
        ("[x2]", QueryPerception::RingMembership),
        ("[!x0]", QueryPerception::RingMembership),
    ] {
        let query = smarts::parse(smarts).unwrap();
        assert_eq!(
            prepared(&raw)
                .all(&query)
                .map_err(|error| error.kind().clone()),
            Err(ChemistryErrorKind::MissingTargetPerception(perception)),
            "{smarts}"
        );
    }
}

/// The query identifier spaces use the fixed-width identifier check of
/// `kekule-core`, whose own test covers the topology identifier spaces.
#[test]
fn query_identifier_spaces_check_their_boundary() {
    use kekule_core::diagnostics::{CapacityExceeded, Countable};
    use kekule_core::fixed_u32_id::{checked_id, FixedId};

    const MAX_SLOT: usize = u32::MAX as usize;
    const FIRST_UNSUPPORTED_SLOT: usize = MAX_SLOT + 1;

    fn check_boundary<T: FixedId + std::fmt::Debug>(kind: Countable) {
        assert_eq!(checked_id::<T>(MAX_SLOT, kind), Ok(T::new(u32::MAX)));
        assert_eq!(
            checked_id::<T>(FIRST_UNSUPPORTED_SLOT, kind),
            Err(CapacityExceeded::new(kind))
        );
    }

    check_boundary::<QueryAtomId>(Countable::Atom);
    check_boundary::<QueryBondId>(Countable::Bond);
}
