//! Crippen atom-contribution logP and molar refractivity.

use std::sync::OnceLock;

use kekule_core::topology::AtomIndex;

use super::input::{DescriptorInput, Scope};
use crate::diagnostics::ChemistryError;
use crate::perception::Perception;
use crate::query::QueryGraph;
use crate::substructure::{PreparedTarget, SubstructureMatchOptions};

/// The Wildman and Crippen atom types, in matching order: label, SMARTS,
/// logP contribution, and molar refractivity contribution in cm³/mol. The
/// first pattern whose first atom is an untyped atom types it, so the order
/// is part of the definition.
#[rustfmt::skip]
const ATOM_TYPES: &[(&str, &str, f64, f64)] = &[
    ("C1", r#"[CH4]"#, 0.1441, 2.503),
    ("C1", r#"[CH3]C"#, 0.1441, 2.503),
    ("C1", r#"[CH2](C)C"#, 0.1441, 2.503),
    ("C2", r#"[CH](C)(C)C"#, 0.0, 2.433),
    ("C2", r#"[C](C)(C)(C)C"#, 0.0, 2.433),
    ("C3", r#"[CH3][N,O,P,S,F,Cl,Br,I]"#, -0.2035, 2.753),
    ("C3", r#"[CH2X4]([N,O,P,S,F,Cl,Br,I])[A;!#1]"#, -0.2035, 2.753),
    ("C4", r#"[CH1X4]([N,O,P,S,F,Cl,Br,I])([A;!#1])[A;!#1]"#, -0.2051, 2.731),
    ("C4", r#"[CH0X4]([N,O,P,S,F,Cl,Br,I])([A;!#1])([A;!#1])[A;!#1]"#, -0.2051, 2.731),
    ("C5", r#"[C]=[!C;A;!#1]"#, -0.2783, 5.007),
    ("C6", r#"[CH2]=C"#, 0.1551, 3.513),
    ("C6", r#"[CH1](=C)[A;!#1]"#, 0.1551, 3.513),
    ("C6", r#"[CH0](=C)([A;!#1])[A;!#1]"#, 0.1551, 3.513),
    ("C6", r#"[C](=C)=C"#, 0.1551, 3.513),
    ("C7", r#"[CX2]#[A;!#1]"#, 0.0017, 3.888),
    ("C8", r#"[CH3]c"#, 0.08452, 2.464),
    ("C9", r#"[CH3]a"#, -0.1444, 2.412),
    ("C10", r#"[CH2X4]a"#, -0.0516, 2.488),
    ("C11", r#"[CHX4]a"#, 0.1193, 2.582),
    ("C12", r#"[CH0X4]a"#, -0.0967, 2.576),
    ("C13", r#"[cH0]-[A;!C;!N;!O;!S;!F;!Cl;!Br;!I;!#1]"#, -0.5443, 4.041),
    ("C14", r#"[c][#9]"#, 0.0, 3.257),
    ("C15", r#"[c][#17]"#, 0.245, 3.564),
    ("C16", r#"[c][#35]"#, 0.198, 3.180),
    ("C17", r#"[c][#53]"#, 0.0, 3.104),
    ("C18", r#"[cH]"#, 0.1581, 3.350),
    ("C19", r#"[c](:a)(:a):a"#, 0.2955, 4.346),
    ("C20", r#"[c](:a)(:a)-a"#, 0.2713, 3.904),
    ("C21", r#"[c](:a)(:a)-C"#, 0.1360, 3.509),
    ("C22", r#"[c](:a)(:a)-N"#, 0.4619, 4.067),
    ("C23", r#"[c](:a)(:a)-O"#, 0.5437, 3.853),
    ("C24", r#"[c](:a)(:a)-S"#, 0.1893, 2.673),
    ("C25", r#"[c](:a)(:a)=[C,N,O]"#, -0.8186, 3.135),
    ("C26", r#"[C](=C)(a)[A;!#1]"#, 0.2640, 4.305),
    ("C26", r#"[C](=C)(c)a"#, 0.2640, 4.305),
    ("C26", r#"[CH1](=C)a"#, 0.2640, 4.305),
    ("C26", r#"[C]=c"#, 0.2640, 4.305),
    ("C27", r#"[CX4][A;!C;!N;!O;!P;!S;!F;!Cl;!Br;!I;!#1]"#, 0.2148, 2.693),
    ("CS", r#"[#6]"#, 0.08129, 3.243),
    ("H1", r#"[#1][#6,#1]"#, 0.1230, 1.057),
    ("H2", r#"[#1]O[CX4,c]"#, -0.2677, 1.395),
    ("H2", r#"[#1]O[!#6;!#7;!#8;!#16]"#, -0.2677, 1.395),
    ("H2", r#"[#1][!#6;!#7;!#8]"#, -0.2677, 1.395),
    ("H3", r#"[#1][#7]"#, 0.2142, 0.9627),
    ("H3", r#"[#1]O[#7]"#, 0.2142, 0.9627),
    ("H4", r#"[#1]OC=[#6,#7,O,S]"#, 0.2980, 1.805),
    ("H4", r#"[#1]O[O,S]"#, 0.2980, 1.805),
    ("HS", r#"[#1]"#, 0.1125, 1.112),
    ("N1", r#"[NH2+0][A;!#1]"#, -1.019, 2.262),
    ("N2", r#"[NH+0]([A;!#1])[A;!#1]"#, -0.7096, 2.173),
    ("N3", r#"[NH2+0]a"#, -1.027, 2.827),
    ("N4", r#"[NH1+0]([!#1;A,a])a"#, -0.5188, 3.000),
    ("N5", r#"[NH+0]=[!#1;A,a]"#, 0.08387, 1.757),
    ("N6", r#"[N+0](=[!#1;A,a])[!#1;A,a]"#, 0.1836, 2.428),
    ("N7", r#"[N+0]([A;!#1])([A;!#1])[A;!#1]"#, -0.3187, 1.839),
    ("N8", r#"[N+0](a)([!#1;A,a])[A;!#1]"#, -0.4458, 2.819),
    ("N8", r#"[N+0](a)(a)a"#, -0.4458, 2.819),
    ("N9", r#"[N+0]#[A;!#1]"#, 0.01508, 1.725),
    ("N10", r#"[NH3,NH2,NH;+,+2,+3]"#, -1.95, 0.0),
    ("N11", r#"[n+0]"#, -0.3239, 2.202),
    ("N12", r#"[n;+,+2,+3]"#, -1.119, 0.0),
    ("N13", r#"[NH0;+,+2,+3]([A;!#1])([A;!#1])([A;!#1])[A;!#1]"#, -0.3396, 0.2604),
    ("N13", r#"[NH0;+,+2,+3](=[A;!#1])([A;!#1])[!#1;A,a]"#, -0.3396, 0.2604),
    ("N13", r#"[NH0;+,+2,+3](=[#6])=[#7]"#, -0.3396, 0.2604),
    ("N14", r#"[N;+,+2,+3]#[A;!#1]"#, 0.2887, 3.359),
    ("N14", r#"[N;-,-2,-3]"#, 0.2887, 3.359),
    ("N14", r#"[N;+,+2,+3](=[N;-,-2,-3])=N"#, 0.2887, 3.359),
    ("NS", r#"[#7]"#, -0.4806, 2.134),
    ("O1", r#"[o]"#, 0.1552, 1.080),
    ("O2", r#"[OH,OH2]"#, -0.2893, 0.8238),
    ("O3", r#"[O]([A;!#1])[A;!#1]"#, -0.0684, 1.085),
    ("O4", r#"[O](a)[!#1;A,a]"#, -0.4195, 1.182),
    ("O5", r#"[O]=[#7,#8]"#, 0.0335, 3.367),
    ("O5", r#"[OX1;-,-2,-3][#7]"#, 0.0335, 3.367),
    ("O6", r#"[OX1;-,-2,-2][#16]"#, -0.3339, 0.7774),
    ("O6", r#"[O;-0]=[#16;-0]"#, -0.3339, 0.7774),
    ("O12", r#"[O-]C(=O)"#, -1.326, 0.0),
    ("O7", r#"[OX1;-,-2,-3][!#1;!N;!S]"#, -1.189, 0.0),
    ("O8", r#"[O]=c"#, 0.1788, 3.135),
    ("O9", r#"[O]=[CH]C"#, -0.1526, 0.0),
    ("O9", r#"[O]=C(C)([A;!#1])"#, -0.1526, 0.0),
    ("O9", r#"[O]=[CH][N,O]"#, -0.1526, 0.0),
    ("O9", r#"[O]=[CH2]"#, -0.1526, 0.0),
    ("O9", r#"[O]=[CX2]=O"#, -0.1526, 0.0),
    ("O10", r#"[O]=[CH]c"#, 0.1129, 0.2215),
    ("O10", r#"[O]=C([C,c])[a;!#1]"#, 0.1129, 0.2215),
    ("O10", r#"[O]=C(c)[A;!#1]"#, 0.1129, 0.2215),
    ("O11", r#"[O]=C([!#1;!#6])[!#1;!#6]"#, 0.4833, 0.389),
    ("OS", r#"[#8]"#, -0.1188, 0.6865),
    ("F", r#"[#9-0]"#, 0.4202, 1.108),
    ("Cl", r#"[#17-0]"#, 0.6895, 5.853),
    ("Br", r#"[#35-0]"#, 0.8456, 8.927),
    ("I", r#"[#53-0]"#, 0.8857, 14.02),
    ("Hal", r#"[#9,#17,#35,#53;-]"#, -2.996, 0.0),
    ("Hal", r#"[#53;+,+2,+3]"#, -2.996, 0.0),
    ("Hal", r#"[+;#3,#11,#19,#37,#55]"#, -2.996, 0.0),
    ("P", r#"[#15]"#, 0.8612, 6.920),
    ("S2", r#"[S;-,-2,-3,-4,+1,+2,+3,+5,+6]"#, -0.0024, 7.365),
    ("S2", r#"[S-0]=[N,O,P,S]"#, -0.0024, 7.365),
    ("S1", r#"[S;A]"#, 0.6482, 7.591),
    ("S3", r#"[s;a]"#, 0.6237, 6.691),
    ("Me1", r#"[#3,#11,#19,#37,#55]"#, -0.3808, 5.754),
    ("Me1", r#"[#4,#12,#20,#38,#56]"#, -0.3808, 5.754),
    ("Me1", r#"[#5,#13,#31,#49,#81]"#, -0.3808, 5.754),
    ("Me1", r#"[#14,#32,#50,#82]"#, -0.3808, 5.754),
    ("Me1", r#"[#33,#51,#83]"#, -0.3808, 5.754),
    ("Me1", r#"[#34,#52,#84]"#, -0.3808, 5.754),
    ("Me2", r#"[#21,#22,#23,#24,#25,#26,#27,#28,#29,#30]"#, -0.0025, 0.0),
    ("Me2", r#"[#39,#40,#41,#42,#43,#44,#45,#46,#47,#48]"#, -0.0025, 0.0),
    ("Me2", r#"[#72,#73,#74,#75,#76,#77,#78,#79,#80]"#, -0.0025, 0.0),
];

/// The compiled patterns, parsed once.
fn patterns() -> &'static [QueryGraph] {
    static PATTERNS: OnceLock<Vec<QueryGraph>> = OnceLock::new();
    PATTERNS.get_or_init(|| {
        ATOM_TYPES
            .iter()
            .map(|&(label, smarts, _, _)| {
                crate::smarts::parse(smarts).unwrap_or_else(|error| {
                    panic!("the Crippen pattern {label} {smarts:?} parses: {error}")
                })
            })
            .collect()
    })
}

/// What one atom contributes to [`crippen_descriptors`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CrippenContribution {
    /// The atom, in the topology the contributions were computed for, whose
    /// hydrogens are explicit atoms.
    pub atom: AtomIndex,
    /// The atom type's label, such as `C1` or `N11`, or `None` for an atom
    /// no pattern types, which contributes nothing.
    pub atom_type: Option<&'static str>,
    /// The logP contribution.
    pub log_p: f64,
    /// The molar refractivity contribution, in cm³/mol.
    pub molar_refractivity: f64,
}

/// The Crippen logP and molar refractivity of a topology or one of its
/// molecules ([`DescriptorInput`]), and what each atom contributed.
#[derive(Debug, Clone, PartialEq)]
pub struct CrippenDescriptors {
    /// The octanol/water partition coefficient, as the sum of the atom
    /// contributions.
    pub log_p: f64,
    /// The molar refractivity in cm³/mol, as the sum of the atom
    /// contributions.
    pub molar_refractivity: f64,
    /// Every atom's contribution, in the order of the atoms of
    /// [`Self::topology`]: the input's atoms in their own order, then the
    /// hydrogens that were made explicit.
    pub contributions: Vec<CrippenContribution>,
    /// The topology the contributions name: the input's, with its implicit
    /// hydrogens made explicit, since hydrogens carry contributions of their
    /// own. The input's atoms keep their indices.
    pub topology: kekule_core::topology::Topology,
}

/// The Crippen logP of a topology or one of its molecules
/// ([`DescriptorInput`]): the atom-contribution estimate of the
/// octanol/water partition coefficient by Wildman and Crippen
/// (*J. Chem. Inf. Comput. Sci.* 1999, **39**, 868).
///
/// Hydrogens contribute, so they are made explicit on a copy first and the
/// copy is perceived; the input is unchanged. An atom no pattern types
/// contributes nothing. [`crippen_descriptors`] also gives the molar
/// refractivity and every atom's share.
///
/// ```
/// use kekule::descriptors::crippen_log_p;
///
/// let aspirin = kekule::smiles::read("CC(=O)Oc1ccccc1C(=O)O")?;
/// assert!((crippen_log_p(&aspirin)? - 1.3101).abs() < 0.005);
/// let benzene = kekule::smiles::read("c1ccccc1")?;
/// assert!((crippen_log_p(&benzene)? - 1.6866).abs() < 0.005);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`crippen_descriptors`].
pub fn crippen_log_p<'a>(input: impl DescriptorInput<'a>) -> Result<f64, ChemistryError> {
    Ok(crippen_descriptors(input)?.log_p)
}

/// The Crippen molar refractivity in cm³/mol, from the same atom
/// contributions as [`crippen_log_p`].
///
/// ```
/// use kekule::descriptors::crippen_molar_refractivity;
///
/// let benzene = kekule::smiles::read("c1ccccc1")?;
/// assert!((crippen_molar_refractivity(&benzene)? - 26.4420).abs() < 0.005);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// As [`crippen_descriptors`].
pub fn crippen_molar_refractivity<'a>(
    input: impl DescriptorInput<'a>,
) -> Result<f64, ChemistryError> {
    Ok(crippen_descriptors(input)?.molar_refractivity)
}

/// The Crippen logP and molar refractivity of a topology or one of its
/// molecules ([`DescriptorInput`]), with the type and contribution of each
/// atom and the explicit-hydrogen topology they name.
///
/// ```
/// use kekule::descriptors::crippen_descriptors;
///
/// let ethanol = kekule::smiles::read("CCO")?;
/// let crippen = crippen_descriptors(&ethanol)?;
/// assert_eq!(crippen.topology.atom_count(), 9);
/// assert_eq!(crippen.contributions[2].atom_type, Some("O2"));
/// assert!((crippen.log_p - (-0.0014)).abs() < 0.005);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// The errors of
/// [`hydrogens::add_hydrogens`](crate::hydrogens::add_hydrogens) and of
/// [`Perception::perceive`] on the copy with explicit hydrogens, and the
/// errors of matching the patterns, such as
/// [`SubstructureLimit`](crate::diagnostics::ChemistryErrorKind::SubstructureLimit)
/// when matching a pattern exceeds the default search bounds, as for a
/// macromolecule.
pub fn crippen_descriptors<'a>(
    input: impl DescriptorInput<'a>,
) -> Result<CrippenDescriptors, ChemistryError> {
    let scope = Scope::of(input);
    // Hydrogens carry contributions, so they must be atoms. Addition keeps
    // every atom's index and appends the new hydrogens.
    let perception = Perception::perceive(scope.topology)?;
    let explicit = crate::hydrogens::add_hydrogens(scope.topology, &perception)?;
    let source_atoms = scope.topology.atom_count();
    let topology = explicit.topology;
    let perception = Perception::perceive(&topology)?;
    let target =
        PreparedTarget::new(&topology, &perception).map_err(ChemistryError::topology_mismatch)?;
    let mut typed: Vec<Option<usize>> = vec![None; topology.atom_count()];
    let mut untyped = topology.atom_count();
    // Every embedding is needed, not one per atom set: a pattern that maps
    // two atoms of the same environment types both, as water's hydrogens
    // show.
    let options = SubstructureMatchOptions {
        max_matches: usize::MAX,
        uniquify: false,
        ..SubstructureMatchOptions::default()
    };
    for (index, pattern) in patterns().iter().enumerate() {
        if untyped == 0 {
            break;
        }
        target.visit(pattern, &options, |matched| {
            let first = matched.atoms()[0];
            if typed[first.index()].is_none() {
                typed[first.index()] = Some(index);
                untyped -= 1;
            }
            std::ops::ControlFlow::Continue(())
        })?;
    }
    // An atom of the input's scope, or a hydrogen of one, contributes.
    let mut contributions = Vec::with_capacity(topology.atom_count());
    let mut log_p = 0.0;
    let mut molar_refractivity = 0.0;
    for (atom, _) in topology.atoms() {
        if !in_scope(scope, &topology, atom, source_atoms) {
            continue;
        }
        let (atom_type, atom_log_p, atom_refractivity) = match typed[atom.index()] {
            Some(index) => {
                let (label, _, log_p, refractivity) = ATOM_TYPES[index];
                (Some(label), log_p, refractivity)
            }
            None => (None, 0.0, 0.0),
        };
        log_p += atom_log_p;
        molar_refractivity += atom_refractivity;
        contributions.push(CrippenContribution {
            atom,
            atom_type,
            log_p: atom_log_p,
            molar_refractivity: atom_refractivity,
        });
    }
    Ok(CrippenDescriptors {
        log_p,
        molar_refractivity,
        contributions,
        topology,
    })
}

/// Whether `atom` of the explicit-hydrogen topology belongs to the input's
/// scope: an atom of the scope, or a hydrogen added to one. Addition keeps
/// every source atom's index and appends the new hydrogens, so an index
/// below the source count is a source atom.
fn in_scope(
    scope: Scope<'_>,
    topology: &kekule_core::topology::Topology,
    atom: AtomIndex,
    source_atoms: usize,
) -> bool {
    if atom.index() < source_atoms {
        return scope.contains_atom(atom);
    }
    topology
        .neighbors(atom)
        .expect("a live atom")
        .any(|parent| parent.index() < source_atoms && scope.contains_atom(parent))
}
