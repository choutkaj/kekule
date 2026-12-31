//! Gasteiger charges, one focused molecule per rule. Expected values are
//! derived by hand from the parameter table and RDKit's iteration; they
//! agree with `computeGasteigerCharges` of RDKit 2026.03.3, the pinned
//! release, which also gives every other charge of these molecules.

use std::error::Error;

use kekule_chem::charges::{self, gasteiger_charges, ChargeModel, Gasteiger, GasteigerOptions};
use kekule_chem::diagnostics::{ChemistryError, ChemistryErrorKind};
use kekule_chem::perception::{Perceived, Perception, PerceptionStep};
use kekule_chem::smiles;
use kekule_core::topology::AtomIndex;
use kekule_core::topology::Topology;

fn perceived(text: &str) -> (Topology, Perception) {
    let molecule = smiles::read(text, &Default::default()).unwrap().topology;
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

fn view((molecule, perception): &(Topology, Perception)) -> Perceived<'_> {
    Perceived::new(molecule, perception).unwrap()
}

/// A perceived molecule whose hydrogens are all atoms, after the heavy atoms.
fn explicit(text: &str) -> (Topology, Perception) {
    let (mut molecule, perception) = perceived(text);
    kekule_chem::hydrogens::add_hydrogens(&mut molecule, &perception, Default::default()).unwrap();
    let perception = Perception::of(&molecule).unwrap();
    (molecule, perception)
}

fn charges(perceived: &(Topology, Perception), iterations: u32) -> Vec<f64> {
    let molecule = &perceived.0;
    let options = GasteigerOptions { iterations };
    let charges = gasteiger_charges(view(perceived), options).unwrap();
    assert_eq!(charges.atom_charges.len(), molecule.atom_count());
    assert_eq!(
        charges.implicit_hydrogen_charges.len(),
        molecule.atom_count()
    );
    for (atom, _) in molecule.atoms() {
        assert_eq!(
            charges.atom(atom).unwrap().as_e(),
            charges.atom_charges[atom.index()]
        );
    }
    let absent = AtomIndex::new(u32::try_from(molecule.atom_count()).unwrap());
    assert!(charges.atom(absent).is_none());
    charges.atom_charges.to_vec()
}

fn close(actual: f64, expected: f64) {
    assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
}

#[test]
fn one_iteration_of_methane_follows_the_table_by_hand() {
    // Carbon sp3 has a = 7.98 V and hydrogen 7.17 V. Each C-H transfer runs
    // downhill from carbon's point of view, over hydrogen's ionization term
    // of 20.02 V, at the first damping of 0.5.
    let transfer = 0.81 / 20.02 * 0.5;
    let methane = explicit("C");
    let q = charges(&methane, 1);
    close(q[0], -4.0 * transfer);
    for &hydrogen in &q[1..] {
        close(hydrogen, transfer);
    }

    // Implicit hydrogens take the same transfers as one total.
    let implicit = perceived("C");
    let result = gasteiger_charges(view(&implicit), GasteigerOptions { iterations: 1 }).unwrap();
    close(result.atom_charges[0], -4.0 * transfer);
    close(result.implicit_hydrogen_charges[0], 4.0 * transfer);
}

#[test]
fn zero_iterations_share_formal_charges_over_conjugated_atoms_of_one_element() {
    // N0 C1 N2: the amidinium charge spreads over both nitrogens.
    let amidinium = explicit("NC(=[NH2+])c1ccccc1");
    let q = charges(&amidinium, 0);
    assert_eq!(&q[..3], &[0.5, 0.0, 0.5]);
    assert!(q[3..].iter().all(|&q| q == 0.0));
    // C0 C1 O2 O3: so does the carboxylate's over both oxygens.
    let acetate = explicit("CC(=O)[O-]");
    assert_eq!(&charges(&acetate, 0)[..4], &[0.0, 0.0, -0.5, -0.5]);
    assert_eq!(GasteigerOptions::default().iterations, 12);
}

#[test]
fn charges_sum_to_the_formal_charge() {
    for (text, formal) in [("CCO", 0.0), ("CC(=O)[O-]", -1.0), ("[NH4+]", 1.0)] {
        let molecule = explicit(text);
        let sum: f64 = charges(&molecule, 12).iter().sum();
        close(sum, formal);
        let implicit = perceived(text);
        let result = gasteiger_charges(view(&implicit), GasteigerOptions::default()).unwrap();
        let sum: f64 = result.atom_charges.iter().sum::<f64>()
            + result.implicit_hydrogen_charges.iter().sum::<f64>();
        close(sum, formal);
    }
}

#[test]
fn symmetric_atoms_take_equal_charges() {
    let benzene = explicit("c1ccccc1");
    let q = charges(&benzene, 12);
    assert!(q[..6].iter().all(|&carbon| carbon == q[0]));
    assert!(q[6..].iter().all(|&hydrogen| hydrogen == q[6]));
    assert!(q[0] < 0.0);
    close(q[0], -q[6]);
}

#[test]
fn implicit_hydrogens_take_the_charges_of_explicit_ones() {
    for text in ["CCO", "CC(=O)[O-]", "[NH4+]", "CS(C)=O", "c1cc[nH]c1"] {
        let implicit = perceived(text);
        let result = gasteiger_charges(view(&implicit), GasteigerOptions::default()).unwrap();
        let molecule = explicit(text);
        let q = charges(&molecule, 12);
        for (atom, _) in implicit.0.atoms() {
            close(q[atom.index()], result.atom_charges[atom.index()]);
            let hydrogens: f64 = molecule
                .0
                .neighbors(atom)
                .unwrap()
                .filter(|&neighbour| neighbour.index() >= implicit.0.atom_count())
                .map(|hydrogen| q[hydrogen.index()])
                .sum();
            close(hydrogens, result.implicit_hydrogen_charges[atom.index()]);
        }
    }
}

#[test]
fn sulfur_without_an_sp_hybridization_reads_its_oxygen_rows() {
    // The sulfur of sulfur hexafluoride is sp3d2 with no oxygen, so it reads
    // the sp3 row and every fluorine is negative.
    let hexafluoride = perceived("FS(F)(F)(F)(F)F");
    let q = charges(&hexafluoride, 12);
    assert!(q[1] > 0.0);
    assert!(q.iter().enumerate().all(|(i, &q)| i == 1 || q < 0.0));
    close(q.iter().sum(), 0.0);
}

#[test]
fn atoms_without_parameters_fail_unless_they_are_alone() {
    // Na0 Cl1: sodium has no row and a bond.
    let error =
        gasteiger_charges(view(&perceived("[Na]Cl")), GasteigerOptions::default()).unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::Unparameterized {
            model: Gasteiger::default().name(),
            atoms: vec![AtomIndex::new(0)].into()
        }
    );
    assert_eq!(
        error.to_string(),
        "Atom 0 has no parameters in the charge model \"kekule.gasteiger\"."
    );
    // F0 P1 F2 F3 F4 F5: five-coordinate phosphorus has no row.
    let error = gasteiger_charges(
        view(&perceived("FP(F)(F)(F)F")),
        GasteigerOptions::default(),
    )
    .unwrap_err();
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::Unparameterized {
            model: Gasteiger::default().name(),
            atoms: vec![AtomIndex::new(1)].into()
        }
    );
    assert_eq!(
        error.to_string(),
        "Atom 1 has no parameters in the charge model \"kekule.gasteiger\"."
    );
    // A lone ion keeps its formal charge, as in RDKit.
    let salt = charges::assign(
        &Gasteiger::default(),
        smiles::read("[Na+].[Cl-]", &Default::default())
            .unwrap()
            .topology,
    )
    .unwrap();
    assert_eq!(salt.charges(), &[1.0, -1.0]);
}

#[test]
fn unperceived_molecules_fail_on_hybridization() {
    let molecule = smiles::read("CCO", &Default::default()).unwrap().topology;
    let empty = Perception::empty(&molecule);
    let error = gasteiger_charges(
        Perceived::new(&molecule, &empty).unwrap(),
        GasteigerOptions::default(),
    )
    .unwrap_err();
    // The perception failure is the error itself.
    assert_eq!(
        error.kind(),
        &ChemistryErrorKind::MissingPerception(PerceptionStep::Conjugation)
    );
    assert_eq!(
        error.to_string(),
        "Cannot assign hybridization without conjugation. Perceive conjugation first."
    );
}

#[test]
fn an_atom_collected_twice_breaks_conservation_and_the_model_refuses_it() {
    // C0 N1 C2 N3: from the charged N1, N3 lies two conjugated bonds away
    // along either side of the ring, so it is collected twice and the three
    // shares of +1 sum to 2/3, as in RDKit.
    let diazete = explicit("C1=[NH+]C=N1");
    let q = charges(&diazete, 0);
    close(q[1], 1.0 / 3.0);
    close(q[3], 1.0 / 3.0);
    let error = charges::assign(&Gasteiger::default(), diazete.0).unwrap_err();
    let ChemistryErrorKind::ChargeSum { formal, sum, .. } = error.kind() else {
        panic!("{error}");
    };
    assert_eq!(*formal, 1);
    assert!((sum.as_e() - 1.0).abs() > 1e-3);
    assert!(error
        .to_string()
        .starts_with("The charges of molecule 0 sum to 0.6"));
}

#[test]
fn the_model_names_the_molecule_with_implicit_hydrogens() {
    // The carbons and oxygen of ethanol, atoms 3 to 5 of the topology, all
    // have implicit hydrogens; the error names them by topology index.
    let topology = smiles::read("[H]O[H].CCO", &Default::default())
        .unwrap()
        .topology;
    let error = charges::assign(&Gasteiger::default(), topology).unwrap_err();
    let ChemistryErrorKind::ChargeModel {
        molecule: Some(molecule),
    } = error.kind()
    else {
        panic!("{error}");
    };
    assert_eq!(*molecule, 1);
    let source = error
        .source()
        .unwrap()
        .downcast_ref::<ChemistryError>()
        .unwrap();
    assert_eq!(
        source.kind(),
        &ChemistryErrorKind::ImplicitHydrogens(
            vec![AtomIndex::new(3), AtomIndex::new(4), AtomIndex::new(5)].into()
        )
    );
    assert_eq!(
        crate::support::error_chain(&error),
        "Cannot assign charges to molecule 1. Atoms 3, 4 and 5 have implicit hydrogens. \
         Add them as explicit atoms."
    );
}
