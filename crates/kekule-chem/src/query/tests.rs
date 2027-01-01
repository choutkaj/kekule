use super::expression::MAX_QUERY_EXPRESSION_DEPTH;
use super::graph::MAX_QUERY_TOTAL_ATOMS;
use crate::diagnostics::ChemistryErrorKind;
use crate::query::*;
use kekule_core::diagnostics::{LimitExceeded, Resource};

use kekule_core::molecule::Element;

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
