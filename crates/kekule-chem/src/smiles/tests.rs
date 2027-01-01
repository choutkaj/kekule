use super::cx::{SmilesCxFieldKind, SmilesCxStereoGroupKind};
use crate::perception::Perception;
use crate::smiles as smiles_api;
use crate::smiles::SmilesReadOptions;
use crate::test_fixtures::{carbon, element_atom, perceive, read_smiles};
use kekule_core::diagnostics::{DiagnosticKind, SourceLocation};
use kekule_core::topology::AtomIndex;
use kekule_core::topology::TopologyEditor;
use kekule_core::{
    molecule::BondOrder,
    stereo::{
        DoubleBondOrientation, DoubleBondStereo, StereoCarrier, StereoElement, StereoElementKind,
        StereoGroupKind,
    },
};

/// Parses one record as [`smiles_api::read`] does, without reading it.
fn parse(
    source: &str,
) -> Result<super::parse::SmilesDocument, kekule_core::diagnostics::FormatError> {
    super::parse::parse_smiles_record(source, 1, SmilesReadOptions::default())
}

#[test]
fn smiles_full_interpretation_never_silently_drops_unsupported_cx_extensions() {
    for extension in ["|a:0|", "|(0,0,0)|", "|futureField:0|", "|r:0|"] {
        let source = format!("C {extension} name");
        let document = parse(&source).unwrap();
        assert_eq!(document.cx_extension(), Some(extension));
        assert!(document.read(false).is_err(), "{source}");
        assert!(smiles_api::read_record(&source).is_err(), "{source}");
    }
    for source in ["C ||", "C | \t | name"] {
        assert!(smiles_api::read_record(source)
            .unwrap()
            .omitted_cx_fields
            .is_empty());
    }
}

#[test]
fn unsupported_cxsmiles_fields_are_typed_and_reported_on_request() {
    let source = "C/C=C/[C@H](F)Cl |c:1,t:3,&1:3,$_AV:;;x$| name";
    let document = parse(source).unwrap();
    let fields = document
        .cx_fields()
        .iter()
        .map(|field| (field.kind.clone(), &source[field.span.clone()]))
        .collect::<Vec<_>>();
    assert_eq!(
        fields,
        [
            (SmilesCxFieldKind::Unsupported("c:1".to_owned()), "c:1"),
            (SmilesCxFieldKind::Unsupported("t:3".to_owned()), "t:3"),
            (
                SmilesCxFieldKind::StereoGroup {
                    kind: SmilesCxStereoGroupKind::And(1),
                    atoms: vec![3],
                },
                "&1:3"
            ),
            (
                SmilesCxFieldKind::Unsupported("$_AV:;;x$".to_owned()),
                "$_AV:;;x$"
            ),
        ]
    );

    let error = smiles_api::read_record(source).unwrap_err();
    assert_eq!(error.kind(), DiagnosticKind::Unsupported);
    assert_eq!(error.location(), Some(SourceLocation::at_column(1, 19)));
    assert_eq!(
        error.message(),
        "The CXSMILES field \"c:1\" is not supported."
    );

    let lenient = SmilesReadOptions {
        lenient: true,
        ..SmilesReadOptions::default()
    };
    let interpretation = smiles_api::read_record_with(source, &lenient).unwrap();
    let omitted = interpretation
        .omitted_cx_fields
        .iter()
        .map(|span| &source[span.clone()])
        .collect::<Vec<_>>();
    assert_eq!(omitted, ["c:1", "t:3", "$_AV:;;x$"]);
    let molecule = &interpretation.topology;
    assert_eq!(
        molecule.stereo_groups().next().unwrap().1.kind,
        StereoGroupKind::And
    );
}

#[test]
fn isomeric_smiles_writes_implicit_carrier_double_bond_elements() {
    for (left_carrier, right_carrier, stored_orientation, expected_orientation) in [
        (
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::ImplicitHydrogen,
            DoubleBondOrientation::Together,
            DoubleBondOrientation::Together,
        ),
        (
            StereoCarrier::ImplicitHydrogen,
            StereoCarrier::Atom(AtomIndex::new(3)),
            DoubleBondOrientation::Together,
            DoubleBondOrientation::Opposite,
        ),
    ] {
        let mut molecule = TopologyEditor::new();
        let left = molecule
            .add_atom(carbon())
            .expect("atom identifier capacity");
        let right = molecule
            .add_atom(carbon())
            .expect("atom identifier capacity");
        let fluorine = molecule
            .add_atom(element_atom("F"))
            .expect("atom identifier capacity");
        let chlorine = molecule
            .add_atom(element_atom("Cl"))
            .expect("atom identifier capacity");
        molecule
            .add_bond(left, fluorine, BondOrder::Single)
            .expect("left carrier bond");
        let double_bond = molecule
            .add_bond(left, right, BondOrder::Double)
            .expect("double bond");
        molecule
            .add_bond(right, chlorine, BondOrder::Single)
            .expect("right carrier bond");
        molecule
            .add_stereo_element(StereoElement::new(StereoElementKind::DoubleBond(
                DoubleBondStereo {
                    bond: double_bond,
                    left,
                    right,
                    left_carrier,
                    right_carrier,
                    orientation: Some(stored_orientation),
                },
            )))
            .expect("double-bond stereo");
        let molecule = molecule.into_unchecked();
        let mut perception = Perception::empty(&molecule);
        perception.set_inferred_hydrogens(left, 1);
        perception.set_inferred_hydrogens(right, 1);

        let written = smiles_api::write_with(
            (&molecule, &perception),
            &smiles_api::SmilesWriteOptions::isomeric(),
        )
        .expect("implicit-carrier stereo should write");
        assert!(
            written.contains('/') || written.contains('\\'),
            "isomeric output should contain directional marks: {written}"
        );

        let reparsed = read_smiles(&written).expect("isomeric alkene output should parse");
        perceive(&reparsed).expect("isomeric alkene output should perceive");
        let stereo = reparsed
            .stereo_elements()
            .filter_map(|(_, element)| match &element.kind {
                StereoElementKind::DoubleBond(stereo) => Some(stereo),
                StereoElementKind::Tetrahedral(_)
                | StereoElementKind::Allene(_)
                | StereoElementKind::Axis(_) => None,
            })
            .collect::<Vec<_>>();
        assert_eq!(stereo.len(), 1);
        assert_eq!(stereo[0].orientation, Some(expected_orientation));
    }
}
