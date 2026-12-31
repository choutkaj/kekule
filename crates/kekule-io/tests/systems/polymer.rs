//! The polymer vocabulary of residues: their kind, backbone and guide atom.

use kekule_core::structure::Structure;
use kekule_core::topology::polymer::{
    atom_name, backbone_role, BackboneOptions, BackboneRole, PolymerKind,
};
use kekule_core::topology::{ResidueView, Topology};
use kekule_io::mmcif;
use kekule_io::pdb;

use crate::support::fixture;

fn read_pdb(name: &str) -> Structure {
    let text = std::fs::read_to_string(fixture(name)).unwrap();
    pdb::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

fn read_mmcif(name: &str) -> Structure {
    let text = std::fs::read_to_string(fixture(name)).unwrap();
    mmcif::parse_str(&text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
        .into_structure()
}

fn names(topology: &Topology, residue: ResidueView<'_>, options: BackboneOptions) -> Vec<String> {
    residue
        .backbone_atoms(options)
        .into_iter()
        .map(|atom| atom_name(topology, atom).unwrap().to_owned())
        .collect()
}

#[test]
fn backbone_roles_accept_the_names_of_other_conventions() {
    for (name, role) in [
        ("N", BackboneRole::N),
        (" ca ", BackboneRole::Ca),
        ("OT1", BackboneRole::O),
        ("OC1", BackboneRole::O),
        ("OXT", BackboneRole::Oxt),
        ("OT2", BackboneRole::Oxt),
        ("OC2", BackboneRole::Oxt),
    ] {
        assert_eq!(
            backbone_role(PolymerKind::Peptide, name),
            Some(role),
            "{name}"
        );
        assert_eq!(role.kind(), PolymerKind::Peptide);
    }
    for (name, role) in [
        ("P", BackboneRole::P),
        ("O1P", BackboneRole::Op1),
        ("OP2", BackboneRole::Op2),
        ("O3P", BackboneRole::Op3),
        ("O5'", BackboneRole::O5Prime),
        ("C4*", BackboneRole::C4Prime),
        ("O3\u{2019}", BackboneRole::O3Prime),
    ] {
        assert_eq!(
            backbone_role(PolymerKind::NucleicAcid, name),
            Some(role),
            "{name}"
        );
        assert_eq!(role.kind(), PolymerKind::NucleicAcid);
    }
    for (kind, name) in [
        (PolymerKind::Peptide, "CB"),
        (PolymerKind::Peptide, "P"),
        (PolymerKind::NucleicAcid, "CA"),
        (PolymerKind::NucleicAcid, "C1'"),
        (PolymerKind::Peptide, "O*"),
    ] {
        assert_eq!(backbone_role(kind, name), None, "{name}");
    }
    assert!(BackboneRole::Oxt.is_terminal());
    assert!(!BackboneRole::Op3.is_terminal());
}

#[test]
fn amino_acids_have_a_backbone_of_n_ca_c_o_and_a_ca_guide() {
    let crambin = read_pdb("pdb/1CRN.pdb");
    let topology = crambin.topology();
    let residues = topology.residues().collect::<Vec<_>>();
    assert_eq!(residues.len(), 46);
    for residue in &residues {
        assert_eq!(residue.polymer_kind(), Some(PolymerKind::Peptide));
        assert_eq!(
            names(topology, *residue, BackboneOptions::default()),
            ["N", "CA", "C", "O"]
        );
        let guide = residue.guide_atom().unwrap();
        assert_eq!(atom_name(topology, guide), Some("CA"));
        assert_eq!(residue.backbone_atom(BackboneRole::Ca), Some(guide));
        assert!(residue.backbone_atom(BackboneRole::P).is_none());
    }
    // Only the C terminus has OXT, which the terminal option adds.
    let last = residues[45];
    assert_eq!(
        names(
            topology,
            last,
            BackboneOptions {
                terminal: true,
                ..BackboneOptions::default()
            }
        ),
        ["N", "CA", "C", "O", "OXT"]
    );
    assert_eq!(
        names(
            topology,
            residues[0],
            BackboneOptions {
                terminal: true,
                ..BackboneOptions::default()
            }
        ),
        ["N", "CA", "C", "O"]
    );
}

#[test]
fn backbone_hydrogens_are_those_bonded_to_backbone_atoms() {
    // An NMR model of a zinc finger, with its hydrogens.
    let finger = read_pdb("pdb/1ZNF-model1.pdb");
    let topology = finger.topology();
    let mut amide_and_alpha = 0;
    for residue in topology
        .residues()
        .filter(|residue| residue.polymer_kind() == Some(PolymerKind::Peptide))
    {
        let heavy = residue.backbone_atoms(BackboneOptions::default());
        for atom in residue.backbone_atoms(BackboneOptions {
            hydrogens: true,
            ..BackboneOptions::default()
        }) {
            if heavy.contains(&atom) {
                continue;
            }
            assert_eq!(
                topology.atom(atom).unwrap().element(),
                kekule_core::molecule::Element::H
            );
            assert!(topology
                .neighbors(atom)
                .unwrap()
                .any(|neighbor| heavy.contains(&neighbor)));
            let name = atom_name(topology, atom).unwrap();
            assert!(!name.starts_with("HB"), "{name}");
            amide_and_alpha += usize::from(matches!(name, "H" | "HA"));
        }
    }
    assert_eq!(amide_and_alpha, 25 + 24);
}

#[test]
fn nucleotides_have_a_sugar_phosphate_backbone_and_a_phosphorus_guide() {
    let trna = read_mmcif("mmcif/1EHZ.cif");
    let topology = trna.topology();
    let nucleotides = topology
        .residues()
        .filter(|residue| residue.polymer_kind() == Some(PolymerKind::NucleicAcid))
        .collect::<Vec<_>>();
    // 76 residues, of which modified nucleotides are classified otherwise.
    assert_eq!(nucleotides.len(), 62);
    for residue in &nucleotides {
        let backbone = names(topology, *residue, BackboneOptions::default());
        for name in ["O5'", "C5'", "C4'", "C3'", "O3'"] {
            assert!(backbone.iter().any(|found| found == name), "{backbone:?}");
        }
        let guide = residue.guide_atom().unwrap();
        let guide_name = atom_name(topology, guide).unwrap();
        let has_phosphorus = residue.backbone_atom(BackboneRole::P).is_some();
        assert_eq!(guide_name, if has_phosphorus { "P" } else { "O5'" });
    }
    // Water and ions are monomers of no polymer.
    let others = topology
        .residues()
        .filter(|residue| residue.polymer_kind().is_none())
        .collect::<Vec<_>>();
    assert!(!others.is_empty());
    assert!(others.iter().all(|residue| residue.guide_atom().is_none()
        && residue
            .backbone_atoms(BackboneOptions::default())
            .is_empty()));
}
