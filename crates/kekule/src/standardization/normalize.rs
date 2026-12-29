//! Functional groups written one way.
//!
//! Patterns, products and their order are those of RDKit 2026.03.3
//! (`TransformCatalog/normalizations.in`, Copyright (C) 2021 Greg Landrum),
//! the control flow that of `Normalize.cpp` (Copyright (C) 2018-2021 Susan H.
//! Leung and other RDKit contributors); BSD 3-Clause, see LICENSE-RDKit. RDKit
//! derives the rules from MolVS, the InChI technical manual and Francis
//! Atkinson's standardiser.
use std::collections::HashSet;
use std::sync::OnceLock;

use super::error::StandardizationError;
use super::mixture::{Edit, Edited, Mixture, Part, StandardizationChange};
use crate::molecule::BondOrder;
use crate::topology::AtomIndex;
use crate::query::QueryGraph;
use crate::smarts;

/// Most rules applied to one molecule, as in RDKit.
const MAX_ROUNDS: usize = 200;

/// Most times in a row one rule is applied, as in RDKit.
const MAX_REPEATS: usize = 20;

/// A rewriting rule of
/// [`StandardizationStep::Normalize`](super::StandardizationStep::Normalize).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum NormalizationRule {
    /// `N(=O)=O` to `[N+](=O)[O-]`, and its analogues.
    Nitro,
    /// `[S+2]([O-])[O-]` to `S(=O)=O`.
    Sulfone,
    /// An aromatic `n=O` to `[n+][O-]`.
    PyridineOxide,
    /// `N=N#N` to `N=[N+]=[N-]`.
    Azide,
    /// `C=N#N` to `C=[N+]=[N-]`.
    Diazo,
    /// `S=O` between two atoms other than oxygen to `[S+][O-]`.
    Sulfoxide,
    /// `[O-][P+][O-]` to `O=P[O-]`, and its analogues.
    Phosphate,
    /// `[C+](N)N` to `C(N)=[N+]`, and its sulfur analogue.
    Amidinium,
    /// `[P+](N)N` to `P(N)=[N+]`.
    Phosphonium,
    /// `NNC[N+]#N` to `N=[NH+]CN=N`.
    HydrazineDiazonium,
    /// `[N-]C=[N+]` to `N=CN`, and its analogues.
    Recombine13,
    /// As [`Self::Recombine13`] with the anion in an aromatic ring.
    Recombine13AromaticAnion,
    /// As [`Self::Recombine13`] with the cation in an aromatic ring.
    Recombine13AromaticCation,
    /// `[N-]C=CC=[N+]` to `N=CC=CN`, and its analogues.
    Recombine15,
    /// As [`Self::Recombine15`] with the anion in an aromatic ring.
    Recombine15AromaticAnion,
    /// As [`Self::Recombine15`] with the cation in an aromatic ring.
    Recombine15AromaticCation,
    /// `NC=[N+]` whose cation has no hydrogen to `[N+]=CN`.
    ConjugatedCation13,
    /// As [`Self::ConjugatedCation13`] with the neutral atom in an aromatic
    /// ring.
    ConjugatedCation13Aromatic,
    /// `NC=CC=[N+]` whose cation has no hydrogen to `[N+]=CC=CN`.
    ConjugatedCation15,
    /// As [`Self::ConjugatedCation15`] with the neutral atom in an aromatic
    /// ring.
    ConjugatedCation15Aromatic,
    /// `[Cl-]=O` to `Cl[O-]`, and its analogues.
    HalogenOxide,
    /// `[N-]=[C+]` to `N#C`, and its analogues.
    Recombine12,
}

named_enum! {
    /// The rule's name in RDKit's set, with those that share one told apart.
    NormalizationRule, "normalization rule", {
        Nitro => "Nitro to N+(O-)=O",
        Sulfone => "Sulfone to S(=O)(=O)",
        PyridineOxide => "Pyridine oxide to n+O-",
        Azide => "Azide to N=N+=N-",
        Diazo => "Diazo/azo to =N+=N-",
        Sulfoxide => "Sulfoxide to -S+(O-)-",
        Phosphate => "Phosphate to P(O-)=O",
        Amidinium => "C/S+N to C/S=N+",
        Phosphonium => "P+N to P=N+",
        HydrazineDiazonium => "Normalize hydrazine-diazonium",
        Recombine13 => "Recombine 1,3-separated charges",
        Recombine13AromaticAnion => "Recombine 1,3-separated charges, aromatic anion",
        Recombine13AromaticCation => "Recombine 1,3-separated charges, aromatic cation",
        Recombine15 => "Recombine 1,5-separated charges",
        Recombine15AromaticAnion => "Recombine 1,5-separated charges, aromatic anion",
        Recombine15AromaticCation => "Recombine 1,5-separated charges, aromatic cation",
        ConjugatedCation13 => "Normalize 1,3 conjugated cation",
        ConjugatedCation13Aromatic => "Normalize 1,3 conjugated cation, aromatic",
        ConjugatedCation15 => "Normalize 1,5 conjugated cation",
        ConjugatedCation15Aromatic => "Normalize 1,5 conjugated cation, aromatic",
        HalogenOxide => "Charge normalization",
        Recombine12 => "Charge recombination",
    }
}

/// What a rule makes of its pattern, by pattern atom.
struct Product {
    charges: &'static [(usize, i8)],
    orders: &'static [(usize, usize, BondOrder)],
    hydrogens: &'static [(usize, i8)],
    /// Whether the aromatic ring the pattern touches takes a new Kekulé form.
    kekulize: bool,
}

const fn product(
    charges: &'static [(usize, i8)],
    orders: &'static [(usize, usize, BondOrder)],
) -> Product {
    Product {
        charges,
        orders,
        hydrogens: &[],
        kekulize: false,
    }
}

const fn aromatic(
    charges: &'static [(usize, i8)],
    orders: &'static [(usize, usize, BondOrder)],
) -> Product {
    Product {
        kekulize: true,
        ..product(charges, orders)
    }
}

impl NormalizationRule {
    /// The rule's pattern.
    pub const fn smarts(self) -> &'static str {
        match self {
            Self::Nitro => "[N,P,As,Sb;X3:1](=[O,S,Se,Te:2])=[O,S,Se,Te:3]",
            Self::Sulfone => "[S+2:1]([O-:2])([O-:3])",
            Self::PyridineOxide => "[nH0+0:1]=[OH0+0:2]",
            Self::Azide => "[*:1][N:2]=[N:3]#[N:4]",
            Self::Diazo => "[*:1]=[N:2]#[N:3]",
            Self::Sulfoxide => "[!O:1][S+0;X3:2](=[O:3])[!O:4]",
            Self::Phosphate => "[O,S,Se,Te;-1:1][P+;D4:2][O,S,Se,Te;-1:3]",
            Self::Amidinium => "[C,S&!$([S+]-[O-]);X3+1:1]([NX3:2])[NX3!H0:3]",
            Self::Phosphonium => "[P;X4+1:1]([NX3:2])[NX3!H0:3]",
            Self::HydrazineDiazonium => "[CX4:1][NX3H:2]-[NX3H:3][CX4:4][NX2+:5]#[NX1:6]",
            Self::Recombine13 => "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[N,P,As,Sb,O,S,Se,Te;+1:3]",
            Self::Recombine13AromaticAnion => "[n,o,p,s;-1:1]:[a:2]=[N,O,P,S;+1:3]",
            Self::Recombine13AromaticCation => "[N,O,P,S;-1:1]-[a+0:2]:[n,o,p,s;+1:3]",
            Self::Recombine15 => {
                "[N,P,As,Sb,O,S,Se,Te;-1:1]-[A+0:2]=[A:3]-[A:4]=[N,P,As,Sb,O,S,Se,Te;+1:5]"
            }
            Self::Recombine15AromaticAnion => "[n,o,p,s;-1:1]:[a:2]:[a:3]:[c:4]=[N,O,P,S;+1:5]",
            Self::Recombine15AromaticCation => "[N,O,P,S;-1:1]-[c:2]:[a:3]:[a:4]:[n,o,p,s;+1:5]",
            Self::ConjugatedCation13 => "[N,O!$(*N);+0!H0:1]-[A:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]",
            Self::ConjugatedCation13Aromatic => "[n;+0!H0:1]:[c:2]=[N!$(*~[N,O,P,S;-1]),O;+1H0:3]",
            Self::ConjugatedCation15 => {
                "[N,O!$(*N);+0!H0:1]-[A:2]=[A:3]-[A:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]"
            }
            Self::ConjugatedCation15Aromatic => {
                "[n;+0!H0:1]:[a:2]:[a:3]:[c:4]=[N!$(*~[N,O,P,S;-1]),O;+1H0:5]"
            }
            Self::HalogenOxide => "[F,Cl,Br,I,At;-1:1]=[O:2]",
            Self::Recombine12 => "[N,P,As,Sb;-1:1]=[C+;v3:2]",
        }
    }

    const fn product(self) -> Product {
        use BondOrder::{Double, Single, Triple};
        match self {
            Self::Nitro => product(&[(0, 1), (1, -1)], &[(0, 1, Single)]),
            Self::Sulfone => product(&[(0, 0), (1, 0), (2, 0)], &[(0, 1, Double), (0, 2, Double)]),
            Self::PyridineOxide => aromatic(&[(0, 1), (1, -1)], &[(0, 1, Single)]),
            Self::Azide => product(&[(2, 1), (3, -1)], &[(2, 3, Double)]),
            Self::Diazo => product(&[(1, 1), (2, -1)], &[(1, 2, Double)]),
            Self::Sulfoxide => product(&[(1, 1), (2, -1)], &[(1, 2, Single)]),
            Self::Phosphate => product(&[(0, 0), (1, 0), (2, -1)], &[(0, 1, Double)]),
            Self::Amidinium | Self::Phosphonium => product(&[(0, 0), (2, 1)], &[(0, 2, Double)]),
            Self::HydrazineDiazonium => Product {
                hydrogens: &[(1, -1), (5, 1)],
                ..product(&[(2, 1), (4, 0)], &[(1, 2, Double), (4, 5, Double)])
            },
            Self::Recombine13 => product(&[(0, 0), (2, 0)], &[(0, 1, Double), (1, 2, Single)]),
            Self::Recombine13AromaticAnion => aromatic(&[(0, 0), (2, 0)], &[(1, 2, Single)]),
            Self::Recombine13AromaticCation => aromatic(&[(0, 0), (2, 0)], &[(0, 1, Double)]),
            Self::Recombine15 => product(
                &[(0, 0), (4, 0)],
                &[
                    (0, 1, Double),
                    (1, 2, Single),
                    (2, 3, Double),
                    (3, 4, Single),
                ],
            ),
            Self::Recombine15AromaticAnion => aromatic(&[(0, 0), (4, 0)], &[(3, 4, Single)]),
            Self::Recombine15AromaticCation => aromatic(&[(0, 0), (4, 0)], &[(0, 1, Double)]),
            Self::ConjugatedCation13 => {
                product(&[(0, 1), (2, 0)], &[(0, 1, Double), (1, 2, Single)])
            }
            Self::ConjugatedCation13Aromatic => aromatic(&[(0, 1), (2, 0)], &[(1, 2, Single)]),
            Self::ConjugatedCation15 => product(
                &[(0, 1), (4, 0)],
                &[
                    (0, 1, Double),
                    (1, 2, Single),
                    (2, 3, Double),
                    (3, 4, Single),
                ],
            ),
            Self::ConjugatedCation15Aromatic => aromatic(&[(0, 1), (4, 0)], &[(3, 4, Single)]),
            Self::HalogenOxide => product(&[(0, 0), (1, -1)], &[(0, 1, Single)]),
            Self::Recombine12 => product(&[(0, 0), (1, 0)], &[(0, 1, Triple)]),
        }
    }

    /// Whether the pattern matches only charged groups.
    const fn needs_charge(self) -> bool {
        !matches!(
            self,
            Self::Nitro | Self::PyridineOxide | Self::Azide | Self::Diazo | Self::Sulfoxide
        )
    }

    fn query(self) -> &'static QueryGraph {
        static QUERIES: OnceLock<Vec<QueryGraph>> = OnceLock::new();
        let queries = QUERIES.get_or_init(|| {
            Self::ALL
                .into_iter()
                .map(|rule| {
                    smarts::parse_str(rule.smarts(), Default::default())
                        .expect("built-in SMARTS is valid")
                })
                .collect()
        });
        &queries[self as usize]
    }

    /// The part after the rule is applied to one match, or `None` when it
    /// matches nowhere.
    fn apply(self, part: &Part) -> Result<Option<(Edited, Vec<AtomIndex>)>, StandardizationError> {
        let product = self.product();
        let matches = part.matches(self.query(), false)?;
        let mut products = Vec::with_capacity(matches.len());
        for atoms in matches {
            let edit = Edit {
                charges: (product.charges.iter())
                    .map(|&(atom, charge)| (atoms[atom], charge))
                    .collect(),
                orders: (product.orders.iter())
                    .map(|&(a, b, order)| {
                        let bond = part.molecule.bond_between(atoms[a], atoms[b]);
                        (bond.expect("matched atoms are bonded"), order)
                    })
                    .collect(),
                hydrogens: (product.hydrogens.iter())
                    .map(|&(atom, change)| (atoms[atom], change))
                    .collect(),
                quenched: Vec::new(),
                kekulize: product.kekulize,
            };
            if let Some(edited) = part.edited(&edit)? {
                products.push((edited, atoms));
            }
        }
        // As RDKit, the product whose SMILES comes first; the first match
        // where SMILES cannot state the molecule.
        if products.len() > 1 {
            products.sort_by_cached_key(|(edited, _)| edited.part.canonical_smiles());
        }
        Ok(products.into_iter().next())
    }
}

/// Applies the first rule that matches until none does.
pub(super) fn normalize(mixture: &mut Mixture) -> Result<(), StandardizationError> {
    for index in 0..mixture.parts.len() {
        let mut seen = HashSet::new();
        'rounds: for _ in 0..MAX_ROUNDS {
            let charged = mixture.parts[index].has_charges();
            for rule in NormalizationRule::ALL {
                if rule.needs_charge() && !charged {
                    continue;
                }
                let mut part = mixture.parts[index].clone();
                let mut changes = Vec::new();
                for _ in 0..MAX_REPEATS {
                    let Some((edited, atoms)) = rule.apply(&part)? else {
                        break;
                    };
                    changes.push(StandardizationChange::Normalized {
                        rule,
                        atoms: part.input_atoms(&atoms),
                    });
                    changes.extend(edited.cleared);
                    part = edited.part;
                }
                // Rules that undo each other stop at the first repetition.
                if !changes.is_empty() && seen.insert(form(&part)) {
                    mixture.parts[index] = part;
                    mixture.changes.extend(changes);
                    continue 'rounds;
                }
            }
            break;
        }
    }
    Ok(())
}

/// What the rules change, to tell whether a form came up before.
fn form(part: &Part) -> (Vec<i8>, Vec<BondOrder>) {
    let molecule = &part.molecule;
    (
        molecule
            .atoms()
            .map(|(_, atom)| atom.formal_charge())
            .collect(),
        molecule.bonds().map(|(_, bond)| bond.order()).collect(),
    )
}
