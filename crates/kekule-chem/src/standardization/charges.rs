//! Where charges sit, and removing them.
//!
//! The acids and their order, the charge corrections, the patterns and the
//! control flow are those of RDKit 2026.03.3
//! (`AcidBaseCatalog/acid_base_pairs.in`, Copyright (C) 2021 Greg Landrum, and
//! `Charge.cpp`, Copyright (C) 2018-2021 Susan H. Leung and other RDKit
//! contributors); BSD 3-Clause, see LICENSE-RDKit. RDKit takes the order from
//! the Substance Registration System manual of the Food and Drug
//! Administration.
use std::collections::BTreeSet;
use std::sync::OnceLock;

use super::mixture::{Edit, Mixture, Site, StandardizationChange};
use super::options::StandardizationOptions;
use crate::diagnostics::ChemistryError;
use crate::query::QueryGraph;
use crate::smarts;
use kekule_core::molecule::valence_model::is_rdkit_early_element;
use kekule_core::molecule::Element;
use kekule_core::topology::AtomIndex;

/// Name, acid and conjugate base, from the strongest acid to the weakest. The
/// last atom of either pattern carries the proton or the charge.
const ACIDS: [(&str, &str, &str); 33] = [
    ("-OSO3H", "OS(=O)(=O)[OH]", "OS(=O)(=O)[O-]"),
    ("-SO3H", "[!O]S(=O)(=O)[OH]", "[!O]S(=O)(=O)[O-]"),
    ("-OSO2H", "O[SD3](=O)[OH]", "O[SD3](=O)[O-]"),
    ("-SO2H", "[!O][SD3](=O)[OH]", "[!O][SD3](=O)[O-]"),
    ("-OPO3H2", "OP(=O)([OH])[OH]", "OP(=O)([OH])[O-]"),
    ("-PO3H2", "[!O]P(=O)([OH])[OH]", "[!O]P(=O)([OH])[O-]"),
    ("-CO2H", "C(=O)[OH]", "C(=O)[O-]"),
    ("thiophenol", "c[SH]", "c[S-]"),
    ("(-OPO3H)-", "OP(=O)([O-])[OH]", "OP(=O)([O-])[O-]"),
    ("(-PO3H)-", "[!O]P(=O)([O-])[OH]", "[!O]P(=O)([O-])[O-]"),
    (
        "phthalimide",
        "O=C2c1ccccc1C(=O)[NH]2",
        "O=C2c1ccccc1C(=O)[N-]2",
    ),
    ("CO3H (peracetyl)", "C(=O)O[OH]", "C(=O)O[O-]"),
    (
        "alpha-carbon-hydrogen-nitro group",
        "O=N(O)[CH]",
        "O=N(O)[C-]",
    ),
    ("-SO2NH2", "S(=O)(=O)[NH2]", "S(=O)(=O)[NH-]"),
    ("-OBO2H2", "OB([OH])[OH]", "OB([OH])[O-]"),
    ("-BO2H2", "[!O]B([OH])[OH]", "[!O]B([OH])[O-]"),
    ("phenol", "c[OH]", "c[O-]"),
    ("SH (aliphatic)", "C[SH]", "C[S-]"),
    ("(-OBO2H)-", "OB([O-])[OH]", "OB([O-])[O-]"),
    ("(-BO2H)-", "[!O]B([O-])[OH]", "[!O]B([O-])[O-]"),
    ("cyclopentadiene", "C1=CC=C[CH2]1", "c1ccc[cH-]1"),
    ("-CONH2", "C(=O)[NH2]", "C(=O)[NH-]"),
    ("imidazole", "c1cnc[nH]1", "c1cnc[n-]1"),
    ("-OH (aliphatic alcohol)", "[CX4][OH]", "[CX4][O-]"),
    (
        "alpha-carbon-hydrogen-keto group",
        "O=C([!O])[C!H0+0]",
        "O=C([!O])[C-]",
    ),
    (
        "alpha-carbon-hydrogen-acetyl ester group",
        "OC(=O)[C!H0+0]",
        "OC(=O)[C-]",
    ),
    ("sp carbon hydrogen", "C#[CH]", "C#[C-]"),
    (
        "alpha-carbon-hydrogen-sulfone group",
        "CS(=O)(=O)[C!H0+0]",
        "CS(=O)(=O)[C-]",
    ),
    (
        "alpha-carbon-hydrogen-sulfoxide group",
        "C[SD3](=O)[C!H0+0]",
        "C[SD3](=O)[C-]",
    ),
    ("-NH2", "[CX4][NH2]", "[CX4][NH-]"),
    ("benzyl hydrogen", "c[CX4H2]", "c[CX3H-]"),
    ("sp2-carbon hydrogen", "[CX3]=[CX3!H0+0]", "[CX3]=[CX2-]"),
    ("sp3-carbon hydrogen", "[CX4!H0+0]", "[CX3-]"),
];

/// Bare atoms and the charge they are given.
const CORRECTIONS: [(&str, i8); 3] = [
    ("[Li,Na,K;X0+0]", 1),
    ("[Mg,Ca;X0+0]", 2),
    ("[Cl;X0+0]", -1),
];

/// Cations with a hydrogen that balance no neighboring anion.
const PROTONATED: &str = "[+,+2,+3,+4;!H0;!$(*~[-]),$(*(~[-])~[-])]";
/// Cations without one.
const CATIONS: &str = "[+,+2,+3,+4;H0;!$(*~[-])]";
/// Anions next to no cation.
const ANIONS: &str = "[-!$(*~[+,+2,+3,+4])]";
/// Anions of acids: carboxylates, sulfates, phosphates, nitrates, perhalates
/// and tetrazolides among others, with their thio analogues.
const ACID_ANIONS: &str = "[$([O,S;-][C,S;+0]=[O,S]),$([O,S;-][N,P;+](=[O,S])[O,S;-]),\
    $([O-][Cl,Br,I;+,+2,+3][O-]),$([n-]1nnnc1),$([n-]1ncnn1)]";

struct Queries {
    acids: Vec<(QueryGraph, QueryGraph)>,
    corrections: Vec<(QueryGraph, i8)>,
    protonated: QueryGraph,
    cations: QueryGraph,
    anions: QueryGraph,
    acid_anions: QueryGraph,
}

fn queries() -> &'static Queries {
    static QUERIES: OnceLock<Queries> = OnceLock::new();
    QUERIES.get_or_init(|| {
        let parse =
            |text| smarts::parse_str(text, Default::default()).expect("built-in SMARTS is valid");
        Queries {
            acids: (ACIDS.iter())
                .map(|(_, acid, base)| (parse(acid), parse(base)))
                .collect(),
            corrections: (CORRECTIONS.iter())
                .map(|&(pattern, charge)| (parse(pattern), charge))
                .collect(),
            protonated: parse(PROTONATED),
            cations: parse(CATIONS),
            anions: parse(ANIONS),
            acid_anions: parse(ACID_ANIONS),
        }
    })
}

impl Mixture {
    /// The atoms the last atom of a query matches, in input order.
    fn sites(&self, query: &QueryGraph) -> Result<Vec<Site>, ChemistryError> {
        let mut sites = BTreeSet::new();
        for (index, part) in self.parts.iter().enumerate() {
            for atoms in part.matches(query, false)? {
                sites.insert((index, atoms[atoms.len() - 1]));
            }
        }
        Ok(sites.into_iter().collect())
    }

    /// The first of `queries` that matches, by position, and its site.
    fn first_site<'a>(
        &self,
        queries: impl Iterator<Item = (usize, &'a QueryGraph)>,
    ) -> Result<Option<(usize, Site)>, ChemistryError> {
        for (position, query) in queries {
            let mut sites = self.sites(query)?;
            self.sort_canonically(&mut sites);
            if let Some(&site) = sites.first() {
                return Ok(Some((position, site)));
            }
        }
        Ok(None)
    }

    fn strongest_protonated(&self) -> Result<Option<(usize, Site)>, ChemistryError> {
        let acids = queries().acids.iter().map(|(acid, _)| acid);
        self.first_site(acids.enumerate())
    }

    fn weakest_ionized(&self) -> Result<Option<(usize, Site)>, ChemistryError> {
        let bases = queries().acids.iter().map(|(_, base)| base);
        self.first_site(bases.enumerate().rev())
    }

    fn charge(&self, (part, atom): Site) -> i8 {
        self.parts[part].charge(atom)
    }

    fn total_charge(&self) -> i32 {
        (self.parts.iter())
            .flat_map(|part| part.molecule.atoms())
            .map(|(_, atom)| i32::from(atom.formal_charge()))
            .sum()
    }

    /// Takes a proton from an atom, or gives it one.
    fn transfer_proton(
        &mut self,
        (part, atom): Site,
        gained: i8,
        change: Option<StandardizationChange>,
    ) -> Result<(), ChemistryError> {
        let edit = Edit {
            charges: vec![(atom, self.charge((part, atom)) + gained)],
            hydrogens: vec![(atom, gained)],
            ..Edit::default()
        };
        self.apply(part, &edit, change)
    }
}

/// Charges bare atoms, then puts the protons on the weakest acids.
pub(super) fn reionize(mixture: &mut Mixture) -> Result<(), ChemistryError> {
    let start = mixture.total_charge();
    for (query, charge) in &queries().corrections {
        for (part, atom) in mixture.sites(query)? {
            let edit = Edit {
                charges: vec![(atom, *charge)],
                quenched: vec![atom],
                ..Edit::default()
            };
            let change = StandardizationChange::ChargeCorrected {
                atom: mixture.atom((part, atom)),
                charge: *charge,
            };
            mixture.apply(part, &edit, [change])?;
        }
    }
    let total = mixture.total_charge();
    if total != 0 {
        for _ in start..total {
            let Some((position, site)) = mixture.strongest_protonated()? else {
                break;
            };
            let change = StandardizationChange::Ionized {
                atom: mixture.atom(site),
                group: ACIDS[position].0,
            };
            mixture.transfer_proton(site, -1, Some(change))?;
        }
    }

    let mut moved = BTreeSet::new();
    while mixture.parts.iter().any(|part| part.has_charges()) {
        let Some((weakest, to)) = mixture.weakest_ionized()? else {
            break;
        };
        let Some((strongest, from)) = mixture.strongest_protonated()? else {
            break;
        };
        // An exchange that came up before would go on forever.
        let ends = [mixture.atom(from), mixture.atom(to)];
        if strongest >= weakest
            || from == to
            || !moved.insert([ends[0].min(ends[1]), ends[0].max(ends[1])])
        {
            break;
        }
        let change = StandardizationChange::ProtonMoved {
            from: ends[0],
            from_group: ACIDS[strongest].0,
            to: ends[1],
            to_group: ACIDS[weakest].0,
        };
        mixture.transfer_proton(from, -1, Some(change))?;
        // Removing a hydrogen atom renumbers the atoms after it.
        let to = mixture.site(ends[1]);
        mixture.transfer_proton(to, 1, None)?;
    }
    Ok(())
}

/// The charge and hydrogens of a charged atom while they are removed.
struct Charged {
    site: Site,
    element: Element,
    charge: i8,
    hydrogens: usize,
    change: i8,
}

impl Charged {
    fn new(mixture: &Mixture, site: Site) -> Self {
        let part = &mixture.parts[site.0];
        Self {
            site,
            element: part.molecule.atom(site.1).expect("live atom").element(),
            charge: part.charge(site.1),
            hydrogens: part.hydrogens(site.1),
            change: 0,
        }
    }

    /// The hydrogens to add to make the charge one less negative, or zero
    /// when that is not possible.
    fn against_negative(&self, protonation_only: bool) -> i8 {
        if !is_rdkit_early_element(self.element.atomic_number()) {
            1
        } else if self.hydrogens == 0 || protonation_only {
            0
        } else {
            -1
        }
    }

    /// As [`Self::against_negative`], to make it one less positive.
    fn against_positive(&self, protonation_only: bool) -> i8 {
        if self.element == Element::C || is_rdkit_early_element(self.element.atomic_number()) {
            i8::from(!protonation_only)
        } else {
            -i8::from(self.hydrogens > 0)
        }
    }

    fn shift(&mut self, charge: i8, hydrogens: i8) {
        self.charge += charge;
        self.change += hydrogens;
        self.hydrogens = self.hydrogens.saturating_add_signed(isize::from(hydrogens));
    }
}

/// Removes the charges hydrogens can remove, leaving anions that balance
/// cations without a hydrogen.
pub(super) fn neutralize(
    mixture: &mut Mixture,
    options: &StandardizationOptions,
) -> Result<(), ChemistryError> {
    if !mixture.parts.iter().any(|part| part.has_charges()) {
        return Ok(());
    }
    let (all, protonation_only) = (options.neutralize_all, options.protonation_only);
    let queries = queries();
    let mut protonated = (mixture.sites(&queries.protonated)?.into_iter())
        .map(|site| Charged::new(mixture, site))
        .collect::<Vec<_>>();
    let lasting = (mixture.sites(&queries.cations)?.into_iter())
        .map(|site| i32::from(mixture.charge(site)))
        .sum::<i32>()
        + (protonated.iter())
            .filter(|cation| cation.against_positive(protonation_only) == 0)
            .map(|cation| i32::from(cation.charge))
            .sum::<i32>();

    // Anions of weaker acids gain their hydrogens first.
    let mut acids = mixture.sites(&queries.acid_anions)?;
    let mut anions = mixture.sites(&queries.anions)?;
    anions.retain(|site| !acids.contains(site));
    mixture.sort_canonically(&mut anions);
    mixture.sort_canonically(&mut acids);
    let mut balanced = Vec::new();
    acids.retain(|&(part, atom)| !balances_neighbor(mixture, (part, atom), &mut balanced));
    let mut negative = (anions.into_iter().chain(acids))
        .map(|site| Charged::new(mixture, site))
        .collect::<Vec<_>>();
    let mut total = mixture.total_charge();
    // RDKit goes on when the lasting cations outnumber the anions, and removes
    // the charges that balance them.
    let mut surplus = negative.len() as i32 - if all { 0 } else { lasting };
    for anion in &mut negative {
        if surplus <= 0 {
            break;
        }
        let hydrogens = anion.against_negative(protonation_only);
        if hydrogens != 0 {
            anion.shift(1, hydrogens);
            total += 1;
            surplus -= 1;
        }
    }
    for cation in &mut protonated {
        while cation.charge > 0 && (all || total > 0) {
            let hydrogens = cation.against_positive(protonation_only);
            if hydrogens == 0 {
                break;
            }
            cation.shift(-1, hydrogens);
            total -= 1;
        }
    }

    // One edit per component, since edits may renumber atoms.
    for part in 0..mixture.parts.len() {
        let changed = (negative.iter().chain(&protonated))
            .filter(|atom| atom.site.0 == part && atom.change != 0)
            .collect::<Vec<_>>();
        if changed.is_empty() {
            continue;
        }
        let edit = Edit {
            charges: changed
                .iter()
                .map(|atom| (atom.site.1, atom.charge))
                .collect(),
            hydrogens: changed
                .iter()
                .map(|atom| (atom.site.1, atom.change))
                .collect(),
            ..Edit::default()
        };
        let changes = (changed.iter())
            .map(|atom| StandardizationChange::Neutralized {
                atom: mixture.atom(atom.site),
                from_charge: mixture.charge(atom.site),
                to_charge: atom.charge,
                hydrogens: atom.change,
            })
            .collect::<Vec<_>>();
        mixture.apply(part, &edit, changes)?;
    }
    Ok(())
}

/// Whether the anion of an acid balances a cation it is bonded to, as one
/// oxygen of a nitrate does. A cation of charge n balances n anions, counted
/// in `balanced`.
fn balances_neighbor(
    mixture: &Mixture,
    (part, atom): Site,
    balanced: &mut Vec<(usize, AtomIndex)>,
) -> bool {
    let molecule = &mixture.parts[part].molecule;
    let cation = (molecule.incident_bonds(atom).into_iter().flatten())
        .map(|(_, bond)| bond.other_atom(atom).expect("the bond joins the atom"))
        .find(|&neighbor| mixture.charge((part, neighbor)) > 0);
    let Some(cation) = cation else {
        return false;
    };
    let count = balanced
        .iter()
        .filter(|site| **site == (part, cation))
        .count();
    if count < usize::from(mixture.charge((part, cation)).unsigned_abs()) {
        balanced.push((part, cation));
        true
    } else {
        false
    }
}
