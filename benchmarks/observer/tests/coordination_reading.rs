//! Metal coordination a heme entry states, read as records by default and as
//! dative bonds on request.

use std::io::Read;
use std::path::Path;

use kekule::diagnostics::WriteOmission;
use kekule::formats::{
    BondEvidence, ConnectivityOptions, CoordinationReading, StructureInterpretOptions,
    StructureInterpretation,
};
use kekule::mmcif;
use kekule::molecule::BondOrder;
use kekule::sequence::{chain_sequences, SequenceOptions};
use kekule::topology::{AtomIndex, MoleculeClass};

/// 3KMF, deoxy human haemoglobin: each of its four hemes' iron is bound to
/// a proximal histidine NE2 by a `metalc` row.
fn haemoglobin() -> mmcif::MmcifDocument {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../datasets/bio/curated/pdb/pdb_00003kmf_xyz_v2-2.cif.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).expect("dataset file"))
        .read_to_string(&mut text)
        .expect("gzip mmCIF");
    mmcif::parse_str(&text, Default::default()).expect("readable entry")
}

fn dative_coordination() -> StructureInterpretOptions {
    StructureInterpretOptions {
        connectivity: ConnectivityOptions {
            coordination: CoordinationReading::DativeBonds,
            ..ConnectivityOptions::default()
        },
        ..StructureInterpretOptions::default()
    }
}

/// An atom by its asym, author residue number, component, and name, which
/// a written entry keeps while it numbers atom sites anew.
fn site_id(result: &StructureInterpretation, atom: AtomIndex) -> String {
    let atom = result.provenance().atom(atom).expect("a source atom");
    format!(
        "{} {} {} {}",
        atom.asym_id(),
        atom.author_sequence_id().unwrap_or_default(),
        atom.component_id(),
        atom.atom_name()
    )
}

/// Each pair of atoms of different residues that a dative bond joins, by
/// [`site_id`], each pair and the list sorted.
fn dative_pairs(result: &StructureInterpretation) -> Vec<[String; 2]> {
    let topology = result.topology();
    let residue = |atom| topology.residue_of(atom).expect("a residue").index();
    let mut pairs = topology
        .bonds()
        .filter(|(_, bond)| bond.order() == BondOrder::Dative)
        .filter(|(_, bond)| residue(bond.a()) != residue(bond.b()))
        .map(|(_, bond)| {
            let mut pair = [bond.a(), bond.b()].map(|atom| site_id(result, atom));
            pair.sort();
            pair
        })
        .collect::<Vec<_>>();
    pairs.sort();
    pairs
}

/// The classes of the molecules holding a heme.
fn heme_classes(result: &StructureInterpretation) -> Vec<MoleculeClass> {
    let topology = result.topology();
    topology
        .molecules()
        .filter(|molecule| {
            (molecule.atoms().iter())
                .any(|&atom| topology.residue_of(atom).expect("a residue").name() == "HEM")
        })
        .map(|molecule| molecule.class())
        .collect()
}

#[test]
fn heme_coordination_reads_as_records_or_as_dative_bonds() {
    let document = haemoglobin();
    let recorded = document
        .interpret(Default::default())
        .expect("default reading");
    let dative = document
        .interpret(dative_coordination())
        .expect("dative reading");

    // By default each heme is a molecule of its own beside its globin, and
    // the four iron-histidine bonds are records.
    let records = recorded.provenance().coordination();
    assert_eq!(records.len(), 4);
    assert!(dative_pairs(&recorded).is_empty());
    assert_eq!(heme_classes(&recorded), [MoleculeClass::SmallMolecule; 4]);

    // Read as dative bonds, each heme joins its globin.
    assert!(dative.provenance().coordination().is_empty());
    let mut stated = records
        .iter()
        .map(|record| {
            let mut pair = record.map(|atom| site_id(&recorded, atom));
            pair.sort();
            pair
        })
        .collect::<Vec<_>>();
    stated.sort();
    assert_eq!(dative_pairs(&dative), stated);
    assert_eq!(heme_classes(&dative), [MoleculeClass::Protein; 4]);
    assert_eq!(
        dative.topology().molecule_count(),
        recorded.topology().molecule_count() - 4
    );

    // The globins keep their backbone links and their sequences: a heme
    // is no monomer of the chain it joins.
    let links = |result: &StructureInterpretation| {
        let mut links = (result.report().bonds.iter())
            .filter(|bond| bond.evidence == BondEvidence::PolymerLink)
            .map(|bond| bond.atoms.map(|atom| site_id(result, atom)))
            .collect::<Vec<_>>();
        links.sort();
        links
    };
    assert_eq!(links(&dative), links(&recorded));
    let sequences = |result: &StructureInterpretation| {
        chain_sequences(result.topology(), &SequenceOptions::default())
            .into_iter()
            .map(|chain| chain.sequence().to_owned())
            .collect::<Vec<_>>()
    };
    assert_eq!(sequences(&dative), sequences(&recorded));

    // Written, the dative bonds are `metalc` rows again, and a reader that
    // takes them as dative bonds gives the same structure back.
    let (written, report) =
        mmcif::write([mmcif::MmcifBlockSource::from(&dative)], Default::default())
            .expect("written entry");
    assert_eq!(written.matches(" metalc ").count(), 4);
    assert_eq!(
        report.omissions,
        [WriteOmission::CoordinationBonds { bonds: 4 }]
    );
    let reread = mmcif::parse_str(&written, Default::default())
        .expect("readable output")
        .interpret(dative_coordination())
        .expect("dative reading of the output");
    assert_eq!(dative_pairs(&reread), dative_pairs(&dative));
    assert_eq!(
        reread.topology().bond_count(),
        dative.topology().bond_count()
    );
    assert_eq!(heme_classes(&reread), [MoleculeClass::Protein; 4]);
}
