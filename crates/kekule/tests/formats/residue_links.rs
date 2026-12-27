//! Links between residues: polymer links, branch links, and the components'
//! bonds within them.

use kekule::macromolecular::{
    BondEvidence, SourceResidueId, SourceResiduePosition, StructureInterpretation,
};
use kekule::mmcif;
use kekule::molecule::BondOrder;
use kekule::topology::MoleculeInstanceId;

fn interpret(text: &str) -> StructureInterpretation {
    mmcif::parse_str(text, Default::default())
        .unwrap()
        .interpret(Default::default())
        .unwrap()
}

const PEPTIDE: &str = r#"
data_peptide
loop_
_entity.id
_entity.type
1 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.nstd_linkage
1 'polypeptide(L)' no
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
loop_
_pdbx_poly_seq_scheme.asym_id
_pdbx_poly_seq_scheme.entity_id
_pdbx_poly_seq_scheme.seq_id
_pdbx_poly_seq_scheme.mon_id
A 1 1 GLY
A 1 2 GLY
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
GLY N CA sing
GLY CA C sing
GLY C O doub
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
ATOM 1 N N GLY A 1 1 0.0 0.0 0.0
ATOM 2 C CA GLY A 1 1 1.4 0.0 0.0
ATOM 3 C C GLY A 1 1 2.8 0.0 0.0
ATOM 4 O O GLY A 1 1 3.8 0.0 0.0
ATOM 5 N N GLY A 1 2 4.1 0.0 0.0
ATOM 6 C CA GLY A 1 2 5.5 0.0 0.0
ATOM 7 C C GLY A 1 2 6.9 0.0 0.0
ATOM 8 O O GLY A 1 2 7.9 0.0 0.0
"#;

const BRANCH: &str = r#"
data_branch
loop_
_entity.id
_entity.type
2 branched
loop_
_struct_asym.id
_struct_asym.entity_id
B 2
loop_
_pdbx_entity_branch_list.entity_id
_pdbx_entity_branch_list.comp_id
_pdbx_entity_branch_list.num
_pdbx_entity_branch_list.hetero
2 NAG 1 n
2 GAL 2 n
loop_
_pdbx_branch_scheme.asym_id
_pdbx_branch_scheme.entity_id
_pdbx_branch_scheme.mon_id
_pdbx_branch_scheme.num
_pdbx_branch_scheme.pdb_seq_num
B 2 NAG 1 10
B 2 GAL 2 11
loop_
_pdbx_entity_branch_link.link_id
_pdbx_entity_branch_link.entity_id
_pdbx_entity_branch_link.entity_branch_list_num_1
_pdbx_entity_branch_link.comp_id_1
_pdbx_entity_branch_link.atom_id_1
_pdbx_entity_branch_link.entity_branch_list_num_2
_pdbx_entity_branch_link.comp_id_2
_pdbx_entity_branch_link.atom_id_2
_pdbx_entity_branch_link.value_order
1 2 1 NAG O4 2 GAL C1 sing
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
NAG C4 O4 sing
GAL C1 O5 sing
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
HETATM 1 C C4 NAG B 2 . 10 0.0 0.0 0.0
HETATM 2 O O4 NAG B 2 . 10 1.4 0.0 0.0
HETATM 3 C C1 GAL B 2 . 11 2.8 0.0 0.0
HETATM 4 O O5 GAL B 2 . 11 4.2 0.0 0.0
"#;

#[test]
fn singleton_connectivity_categories_are_syntax_independent() {
    for (input, bonds) in [(PEPTIDE, 7), (BRANCH, 3)] {
        let scalar = crate::support::singleton_loops_as_scalars(input);
        let a = mmcif::parse_str(input, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        let b = mmcif::parse_str(&scalar, Default::default())
            .unwrap()
            .interpret(Default::default())
            .unwrap();
        assert_eq!(b.topology().bond_count(), bonds);
        assert_eq!(b.topology().instance_count(), 1);
        assert!(a.topology().same_layout(b.topology()));
        assert_eq!(a.structure().positions(), b.structure().positions());
    }
}

#[test]
fn component_templates_and_polymer_links_complete_peptide_graph() {
    let document = mmcif::parse_str(PEPTIDE, Default::default()).expect("parse peptide");
    let interpretation = document
        .interpret(Default::default())
        .expect("interpret peptide");
    let graph = interpretation
        .topology()
        .instance(MoleculeInstanceId::new(0))
        .expect("peptide instance")
        .molecule();
    assert_eq!(graph.bond_count(), 7);
    assert_eq!(
        graph
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Single)
            .count(),
        5
    );
    assert_eq!(
        graph
            .bonds()
            .filter(|(_, bond)| bond.order() == BondOrder::Double)
            .count(),
        2
    );
    assert!(graph.to_editor().connected_components().len() == 1);
}

#[test]
fn sequence_gap_is_not_bridged_by_a_fake_polymer_bond() {
    let input = PEPTIDE
        .replace("A 1 2 GLY", "A 1 3 GLY")
        .replace("GLY A 1 2 4.1", "GLY A 1 3 4.1")
        .replace("GLY A 1 2 5.5", "GLY A 1 3 5.5")
        .replace("GLY A 1 2 6.9", "GLY A 1 3 6.9")
        .replace("GLY A 1 2 7.9", "GLY A 1 3 7.9");
    let document = mmcif::parse_str(&input, Default::default()).expect("parse gapped peptide");
    let interpretation = document
        .interpret(Default::default())
        .expect("interpret gapped peptide");
    assert_eq!(interpretation.topology().instance_count(), 2);
    assert!(interpretation
        .topology()
        .instances()
        .map(|instance| instance.id())
        .all(|instance| interpretation
            .topology()
            .instance(instance)
            .expect("partitioned peptide instance")
            .molecule()
            .to_editor()
            .connected_components()
            .len()
            == 1));
}

#[test]
fn branch_link_connects_branched_macromolecule() {
    let document = mmcif::parse_str(BRANCH, Default::default()).expect("parse branch");
    let interpretation = document
        .interpret(Default::default())
        .expect("interpret branch");
    let graph = interpretation
        .topology()
        .instance(MoleculeInstanceId::new(0))
        .expect("branch instance")
        .molecule();
    assert_eq!(graph.bond_count(), 3);
    assert!(graph
        .bonds()
        .all(|(_, bond)| bond.order() == BondOrder::Single));
    assert!(graph.to_editor().connected_components().len() == 1);
}

/// Two copies, B and C, of [`BRANCH`]'s NAG-GAL entity, which a covalent
/// `_struct_conn` from B's `O5` to C's `C4` joins into one molecule
/// group. `rows` are the `_atom_site` rows of [`BRANCH`]'s layout.
fn two_branch_copies(rows: &str) -> String {
    let header = BRANCH
        .split("loop_\n_atom_site.group_PDB")
        .next()
        .unwrap()
        .replace("B 2\n", "B 2\nC 2\n")
        .replace(
            "B 2 GAL 2 11\n",
            "B 2 GAL 2 11\nC 2 NAG 1 20\nC 2 GAL 2 21\n",
        );
    let atom_site = BRANCH.split("loop_\n_atom_site.group_PDB").nth(1).unwrap();
    let columns = atom_site.split("HETATM").next().unwrap();
    format!(
        "{header}loop_\n_struct_conn.id\n_struct_conn.conn_type_id\n\
             _struct_conn.ptnr1_label_asym_id\n_struct_conn.ptnr1_label_comp_id\n\
             _struct_conn.ptnr1_label_atom_id\n_struct_conn.ptnr1_label_seq_id\n\
             _struct_conn.ptnr2_label_asym_id\n_struct_conn.ptnr2_label_comp_id\n\
             _struct_conn.ptnr2_label_atom_id\n_struct_conn.ptnr2_label_seq_id\n\
             covale1 covale B GAL O5 . C NAG C4 .\n\
             loop_\n_atom_site.group_PDB{columns}{rows}"
    )
}

#[test]
fn branch_links_bond_each_copy_within_bonding_distance() {
    let copy_b = "HETATM 1 C C4 NAG B 2 . 10 0.0 0.0 0.0\n\
                      HETATM 2 O O4 NAG B 2 . 10 1.4 0.0 0.0\n";
    let copy_b_gal = "HETATM 3 C C1 GAL B 2 . 11 2.8 0.0 0.0\n\
                          HETATM 4 O O5 GAL B 2 . 11 4.2 0.0 0.0\n";
    let copy_c = "HETATM 5 C C4 NAG C 2 . 20 5.6 0.0 0.0\n\
                      HETATM 6 O O4 NAG C 2 . 20 7.0 0.0 0.0\n";
    let copy_c_gal = "HETATM 7 C C1 GAL C 2 . 21 8.4 0.0 0.0\n\
                          HETATM 8 O O5 GAL C 2 . 21 9.8 0.0 0.0\n";
    // C's galactose 5 Å off its link partner.
    let copy_c_gal_far = "HETATM 7 C C1 GAL C 2 . 21 8.4 5.0 0.0\n\
                              HETATM 8 O O5 GAL C 2 . 21 9.8 5.0 0.0\n";
    let residue = |asym: &str, sequence: &str| {
        SourceResidueId::from_parts(
            "1",
            asym,
            SourceResiduePosition::Author(sequence.to_owned()),
            None,
        )
    };
    for (rows, links, breaks) in [
        // Each copy is linked, not only the first one listed.
        (
            [copy_b, copy_b_gal, copy_c, copy_c_gal].concat(),
            vec![("B", "B"), ("C", "C")],
            vec![],
        ),
        // B's unmodelled NAG leaves its GAL unlinked; C's NAG does not
        // stand in for it.
        (
            [copy_b_gal, copy_c, copy_c_gal].concat(),
            vec![("C", "C")],
            vec![],
        ),
        // A link beyond bonding distance is a reported break.
        (
            [copy_b, copy_b_gal, copy_c, copy_c_gal_far].concat(),
            vec![("B", "B")],
            vec![format!(
                "A{} and {} are not bonded. Their linking atoms are too far apart.",
                &residue("C", "20").to_string()[1..],
                residue("C", "21")
            )],
        ),
    ] {
        let text = two_branch_copies(&rows);
        let interpretation = interpret(&text);
        let asym_of = |atom| {
            interpretation
                .provenance()
                .instances()
                .iter()
                .flat_map(|instance| instance.atoms())
                .find(|candidate| candidate.atom() == atom)
                .unwrap()
                .asym_id()
                .to_owned()
        };
        let mut actual = interpretation
            .report()
            .bonds()
            .iter()
            .filter(|bond| *bond.evidence() == BondEvidence::BranchLink)
            .map(|bond| bond.atoms().map(asym_of))
            .collect::<Vec<_>>();
        actual.sort();
        let expected = links
            .iter()
            .map(|(left, right)| [left.to_string(), right.to_string()])
            .collect::<Vec<_>>();
        assert_eq!(actual, expected, "{rows}");
        let actual_breaks = interpretation
            .report()
            .issues()
            .iter()
            .map(|issue| issue.message())
            .filter(|message| {
                message.ends_with(" are not bonded. Their linking atoms are too far apart.")
            })
            .collect::<Vec<_>>();
        assert_eq!(actual_breaks, breaks, "{rows}");
    }
}
