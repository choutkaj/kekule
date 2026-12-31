//! The text names of public enums. Applications store them, so from 1.0 a
//! name must not change.

use std::fmt::{Debug, Display};
use std::str::FromStr;

use kekule_analysis::interactions::{InteractionKind, InteractionRole};
use kekule_chem::perception::hybridization::Hybridization;
use kekule_core::diagnostics::UnknownName;
use kekule_core::molecule::BondOrder;
use kekule_core::stereo::StereoDescriptor;
use kekule_core::topology::polymer::BackboneRole;
use kekule_core::topology::{MoleculeClass, ResidueClass};

/// Checks that `all` has the names `expected` in order, that `Display` writes
/// them, and that they, and no other spelling, read back.
fn check<T>(all: &[T], name: fn(T) -> &'static str, what: &str, expected: &[&str])
where
    T: Copy + Debug + Display + PartialEq + FromStr<Err = UnknownName>,
{
    let names = all.iter().map(|&value| name(value)).collect::<Vec<_>>();
    assert_eq!(names, expected);
    for &value in all {
        let text = name(value);
        assert_eq!(value.to_string(), text);
        assert_eq!(text.parse(), Ok(value));
        for other in [format!(" {text}"), format!("{text}x"), text.repeat(2)] {
            let error = other.parse::<T>().unwrap_err();
            assert_eq!(error.name(), other);
            assert_eq!(error.to_string(), format!("There is no {what} {other:?}."));
        }
    }
    assert!("".parse::<T>().is_err());
}

#[test]
fn names_are_stable_and_read_back() {
    check(
        &BondOrder::ALL,
        BondOrder::name,
        "bond order",
        &[
            "zero-order",
            "single",
            "double",
            "triple",
            "quadruple",
            "dative",
        ],
    );
    check(
        &StereoDescriptor::ALL,
        StereoDescriptor::name,
        "CIP descriptor",
        &[
            "R", "S", "r", "s", "seqTrans", "seqCis", "E", "Z", "M", "P", "m", "p",
        ],
    );
    check(
        &Hybridization::ALL,
        Hybridization::name,
        "hybridization",
        &["unspecified", "s", "sp", "sp2", "sp3", "sp3d", "sp3d2"],
    );
    check(
        &MoleculeClass::ALL,
        MoleculeClass::name,
        "molecule class",
        &[
            "protein",
            "dna",
            "rna",
            "carbohydrate",
            "water",
            "ion",
            "small_molecule",
            "other",
        ],
    );
    check(
        &ResidueClass::ALL,
        ResidueClass::name,
        "residue class",
        &[
            "amino_acid",
            "dna",
            "rna",
            "carbohydrate",
            "water",
            "ion",
            "other",
        ],
    );
    check(
        &InteractionKind::ALL,
        InteractionKind::name,
        "interaction kind",
        &[
            "hydrogen bond",
            "salt bridge",
            "parallel pi stacking",
            "T-shaped pi stacking",
            "cation-pi",
            "halogen bond",
            "metal coordination",
            "hydrophobic contact",
        ],
    );
    check(
        &InteractionRole::ALL,
        InteractionRole::name,
        "interaction role",
        &[
            "donor",
            "acceptor",
            "anion",
            "cation",
            "ring",
            "halogen donor",
            "metal",
            "metal ligand",
            "hydrophobic",
        ],
    );
    check(
        &BackboneRole::ALL,
        BackboneRole::name,
        "backbone role",
        &[
            "N", "CA", "C", "O", "OXT", "P", "OP1", "OP2", "OP3", "O5'", "C5'", "C4'", "C3'", "O3'",
        ],
    );
}

#[test]
fn class_names_are_the_words_of_the_selection_language() {
    for class in MoleculeClass::ALL {
        let expression = format!("molclass {class}");
        kekule_analysis::select::parse(&expression, Default::default()).unwrap();
    }
    for class in ResidueClass::ALL {
        let expression = format!("resclass {class}");
        kekule_analysis::select::parse(&expression, Default::default()).unwrap();
    }
}

#[test]
fn a_crate_names_its_own_enums_with_the_same_error() {
    let error = UnknownName::new("trajectory format", "PDBx");
    assert_eq!(error.name(), "PDBx");
    assert_eq!(error.to_string(), "There is no trajectory format \"PDBx\".");
    // It is the error kekule's own enums fail to parse with.
    assert_eq!(
        "triplet".parse::<BondOrder>().unwrap_err(),
        UnknownName::new("bond order", "triplet")
    );
}
