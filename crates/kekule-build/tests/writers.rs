//! Solvated systems through the PDB and mmCIF writers.

use kekule::diagnostics::{FormatErrorDetail, WriteOmission};
use kekule::macromolecular::{ModelSelection, StructureInterpretOptions};
use kekule::pdb::{self, PdbChainIdPolicy, PdbWriteErrorKind, PdbWriteOptions};
use kekule::structure::{Positions, Structure};
use kekule::units::{Quantity, MOLAR, NANOMETER};
use kekule::{mmcif, smiles};
use kekule_build::{self as build, BoxShape, PeriodicBoxOptions, SolventOptions};
use std::collections::BTreeSet;

fn interpret(text: &str) -> Structure {
    pdb::parse_str(text, Default::default())
        .unwrap()
        .interpret(StructureInterpretOptions::default().with_model_selection(ModelSelection::First))
        .unwrap()
        .into_structure()
}

fn issue(error: &kekule::diagnostics::FormatError) -> &PdbWriteErrorKind {
    match error.detail() {
        Some(FormatErrorDetail::PdbWrite(issue)) => issue,
        other => panic!("not a PDB write issue: {other:?}"),
    }
}

/// Methane solvated in a 1.5 nm padded cube of water at 0.15 M salt.
fn solvated() -> Structure {
    let mut structure = Structure::from_molecule(
        smiles::to_molecules("C").unwrap().remove(0),
        &Positions::zeros(1),
    )
    .unwrap();
    build::add_periodic_box(
        &mut structure,
        &PeriodicBoxOptions::Padding {
            padding: Quantity::new(1.5, NANOMETER),
            shape: BoxShape::Cube,
        },
    )
    .unwrap();
    build::solvate(
        &mut structure,
        &SolventOptions::default().with_ionic_strength(Quantity::new(0.15, MOLAR)),
    )
    .unwrap();
    structure
}

#[test]
fn solvated_systems_export_their_solvent_chains_through_every_writer() {
    let structure = solvated();
    let solvent = structure
        .topology()
        .chains()
        .map(|chain| chain.label_id().to_owned())
        .collect::<Vec<_>>();
    assert_eq!(solvent, ["SOL1", "ION1", "ION2"]);
    // Solvent counts no implicit hydrogen, as PDB and mmCIF readers infer.
    for instance in structure.topology().instances().skip(1) {
        let molecule = instance.definition().molecule();
        for (atom, _) in molecule.atoms() {
            assert_eq!(molecule.implicit_hydrogens(atom), Some(0));
        }
    }
    // By default PDB refuses the chain identifiers, and nothing else.
    let error = pdb::write(&structure, Default::default()).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "SOL1"
    ));

    // PDB writes the solvent chains as segments, which read back as chains.
    let options = PdbWriteOptions::default().with_chain_ids(PdbChainIdPolicy::SegmentId);
    let (text, report) = pdb::write(&structure, options.clone()).unwrap();
    assert!(report.omissions().contains(&WriteOmission::ChainIds {
        chains: solvent.len()
    }));
    for line in text.lines().filter(|line| line.starts_with("HETATM")) {
        if &line[17..20] == "HOH" {
            assert_eq!((&line[21..22], &line[72..76]), (" ", "SOL1"), "{line}");
        }
    }
    let reread = interpret(&text);
    assert_eq!(
        reread.topology().atom_count(),
        structure.topology().atom_count()
    );
    let chains = reread
        .topology()
        .chains()
        .map(|chain| chain.author_id().unwrap_or(chain.label_id()).to_owned())
        .collect::<BTreeSet<_>>();
    assert!(
        solvent.iter().all(|chain| chains.contains(chain)),
        "{chains:?}"
    );
    assert_eq!(pdb::write(&reread, options).unwrap().0, text);

    // mmCIF names the chains as they are.
    let (cif, _) = mmcif::write(
        [mmcif::MmcifBlockSource::structure(&structure)],
        Default::default(),
    )
    .unwrap();
    let reread = mmcif::parse_str(&cif, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure();
    assert_eq!(
        reread.topology().atom_count(),
        structure.topology().atom_count()
    );
    let chains = reread
        .topology()
        .chains()
        .map(|chain| chain.author_id().unwrap_or(chain.label_id()).to_owned())
        .collect::<BTreeSet<_>>();
    assert!(
        solvent.iter().all(|chain| chains.contains(chain)),
        "{chains:?}"
    );
}

#[test]
fn chain_ids_longer_than_a_segment_fail_under_the_segment_policy() {
    let mut editor = solvated().to_editor();
    let (solvent, _) = editor.topology().chains().next().unwrap();
    editor
        .set_chain_identifiers(solvent, "SOLVENT", None)
        .unwrap();
    let renamed = editor.finish().unwrap();
    let options = PdbWriteOptions::default().with_chain_ids(PdbChainIdPolicy::SegmentId);
    let error = pdb::write(&renamed, options).unwrap_err();
    assert!(matches!(
        issue(&error),
        PdbWriteErrorKind::InvalidChainId { chain_id, .. } if chain_id == "SOLVENT"
    ));
}
