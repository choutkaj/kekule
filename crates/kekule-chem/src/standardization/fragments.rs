//! Which components of a record are kept.
//!
//! The salts and solvents and the choice of the largest component are those
//! of RDKit 2026.03.3 (`FragmentCatalog/fragmentPatterns.in`, Copyright (C)
//! 2021 Greg Landrum, and `Fragment.cpp`, Copyright (C) 2018-2021 Susan H.
//! Leung and other RDKit contributors); BSD 3-Clause, see LICENSE-RDKit.
//! RDKit's pattern for pyridine has localized bonds and matches nothing; the
//! one here has aromatic bonds. That for dimethyl sulfoxide also matches the
//! form with separated charges, which normalization writes.
use std::sync::OnceLock;

use super::mixture::{Mixture, Part, StandardizationChange};
use crate::diagnostics::ChemistryError;
use kekule_core::molecule::Element;
use crate::query::QueryGraph;
use crate::smarts;

/// Name and heavy atoms of the salts and solvents, in the order they are
/// removed.
const KNOWN: [(&str, &str); 61] = [
    ("hydrogen", "[H]"),
    ("fluorine", "[F]"),
    ("chlorine", "[Cl]"),
    ("bromine", "[Br]"),
    ("iodine", "[I]"),
    ("lithium", "[Li]"),
    ("sodium", "[Na]"),
    ("potassium", "[K]"),
    ("calcium", "[Ca]"),
    ("magnesium", "[Mg]"),
    ("aluminium", "[Al]"),
    ("barium", "[Ba]"),
    ("bismuth", "[Bi]"),
    ("silver", "[Ag]"),
    ("strontium", "[Sr]"),
    ("zinc", "[Zn]"),
    ("ammonia/ammonium", "[#7]"),
    ("water/hydroxide", "[#8]"),
    ("methyl amine", "[#6]-[#7]"),
    ("sulfide", "S"),
    ("nitrate", "[#7](=[#8])(-[#8])-[#8]"),
    ("phosphate", "[P](=[#8])(-[#8])(-[#8])-[#8]"),
    (
        "hexafluorophosphate",
        "[P](-[#9])(-[#9])(-[#9])(-[#9])(-[#9])-[#9]",
    ),
    ("sulfate", "[S](=[#8])(=[#8])(-[#8])-[#8]"),
    ("methyl sulfonate", "[#6]-[S](=[#8])(=[#8])(-[#8])"),
    (
        "trifluoromethanesulfonic acid",
        "[#8]-[S](=[#8])(=[#8])-[#6](-[#9])(-[#9])-[#9]",
    ),
    (
        "trifluoroacetic acid",
        "[#9]-[#6](-[#9])(-[#9])-[#6](=[#8])-[#8]",
    ),
    ("1,2-dichloroethane", "[Cl]-[#6]-[#6]-[Cl]"),
    ("1,2-dimethoxyethane", "[#6]-[#8]-[#6]-[#6]-[#8]-[#6]"),
    ("1,4-dioxane", "[#6]-1-[#6]-[#8]-[#6]-[#6]-[#8]-1"),
    (
        "1-methyl-2-pyrrolidinone",
        "[#6]-[#7]-1-[#6]-[#6]-[#6]-[#6]-1=[#8]",
    ),
    ("2-butanone", "[#6]-[#6]-[#6](-[#6])=[#8]"),
    ("acetate/acetic acid", "[#8]-[#6](-[#6])=[#8]"),
    ("acetone", "[#6]-[#6](-[#6])=[#8]"),
    ("acetonitrile", "[#6]-[#6]#[N]"),
    ("benzene", "[#6]1[#6][#6][#6][#6][#6]1"),
    ("butanol", "[#8]-[#6]-[#6]-[#6]-[#6]"),
    ("t-butanol", "[#8]-[#6](-[#6])(-[#6])-[#6]"),
    ("chloroform", "[Cl]-[#6](-[Cl])-[Cl]"),
    ("cycloheptane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
    ("cyclohexane", "[#6]-1-[#6]-[#6]-[#6]-[#6]-[#6]-1"),
    ("dichloromethane", "[Cl]-[#6]-[Cl]"),
    ("diethyl ether", "[#6]-[#6]-[#8]-[#6]-[#6]"),
    (
        "diisopropyl ether",
        "[#6]-[#6](-[#6])-[#8]-[#6](-[#6])-[#6]",
    ),
    ("dimethyl formamide", "[#6]-[#7](-[#6])-[#6]=[#8]"),
    ("dimethyl sulfoxide", "[#6]-[S](-[#6])-,=[#8]"),
    ("ethanol", "[#8]-[#6]-[#6]"),
    ("ethyl acetate", "[#6]-[#6]-[#8]-[#6](-[#6])=[#8]"),
    ("formic acid", "[#8]-[#6]=[#8]"),
    ("heptane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("hexane", "[#6]-[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("isopropanol", "[#8]-[#6](-[#6])-[#6]"),
    ("methanol", "[#8]-[#6]"),
    ("N,N-dimethylacetamide", "[#6]-[#7](-[#6])-[#6](-[#6])=[#8]"),
    ("pentane", "[#6]-[#6]-[#6]-[#6]-[#6]"),
    ("propanol", "[#8]-[#6]-[#6]-[#6]"),
    ("pyridine", "[#6]:1:[#6]:[#6]:[#7]:[#6]:[#6]:1"),
    ("t-butyl methyl ether", "[#6]-[#8]-[#6](-[#6])(-[#6])-[#6]"),
    ("tetrahydrofurane", "[#6]-1-[#6]-[#6]-[#8]-[#6]-1"),
    ("toluene", "[#6]-[#6]~1~[#6]~[#6]~[#6]~[#6]~[#6]~1"),
    ("xylene", "[#6]-[#6]~1~[#6](-[#6])~[#6]~[#6]~[#6]~[#6]~1"),
];

impl Part {
    fn hydrogen_atoms(&self) -> usize {
        (self.molecule.atom_ids())
            .filter(|&atom| self.is_attached_hydrogen(atom))
            .count()
    }

    /// The number of atoms, then a weight of 1000 per proton, 10 per mass
    /// number of a stated isotope and hydrogen, and -1 per unit of charge.
    fn size(&self) -> (usize, i64) {
        let mut atoms = 0;
        let mut weight = 0;
        for (id, atom) in self.molecule.atoms() {
            if self.is_attached_hydrogen(id) {
                continue;
            }
            let hydrogens = self.hydrogens(id);
            atoms += 1 + hydrogens;
            weight += 1000 * i64::from(atom.element().atomic_number())
                + 10 * i64::from(atom.isotope().map_or(0, std::num::NonZero::get))
                + 10 * hydrogens as i64
                - i64::from(atom.formal_charge());
        }
        (atoms, weight)
    }

    fn is_organic(&self) -> bool {
        self.molecule
            .atoms()
            .any(|(_, atom)| atom.element() == Element::C)
    }
}

/// Removes the known salts and solvents, one kind after another, and stops
/// before the kind that would remove everything left.
pub(super) fn remove_salts_and_solvents(mixture: &mut Mixture) -> Result<(), ChemistryError> {
    static QUERIES: OnceLock<Vec<QueryGraph>> = OnceLock::new();
    let queries = QUERIES.get_or_init(|| {
        (KNOWN.iter())
            .map(|(_, pattern)| {
                smarts::parse_str(pattern, Default::default()).expect("built-in SMARTS is valid")
            })
            .collect()
    });
    for (&(name, _), query) in KNOWN.iter().zip(queries) {
        if mixture.parts.len() < 2 {
            break;
        }
        let known = (mixture.parts.iter())
            .map(|part| {
                let hydrogens = part.hydrogen_atoms();
                let same_size = part.molecule.atom_count() - hydrogens == query.atom_count()
                    && part.molecule.bond_count() - hydrogens == query.bond_count();
                Ok(same_size && !part.matches(query, true)?.is_empty())
            })
            .collect::<Result<Vec<_>, ChemistryError>>()?;
        if known.iter().all(|known| *known) {
            break;
        }
        mixture.keep(|index| !known[index], Some(name));
    }
    Ok(())
}

pub(super) fn keep_largest_fragment(mixture: &mut Mixture, prefer_organic: bool) {
    if mixture.parts.len() < 2 {
        return;
    }
    let sizes = (mixture.parts.iter())
        .map(|part| (prefer_organic && part.is_organic(), part.size()))
        .collect::<Vec<_>>();
    let largest = sizes.iter().max().expect("several components");
    let best = (0..sizes.len())
        .filter(|&index| sizes[index] == *largest)
        .min_by_key(|&index| mixture.parts[index].canonical_smiles())
        .expect("one is the largest");
    mixture.keep(|index| index == best, None);
}

impl Mixture {
    /// Removes the components `kept` does not hold for.
    fn keep(&mut self, kept: impl Fn(usize) -> bool, name: Option<&'static str>) {
        let mut index = 0;
        let changes = &mut self.changes;
        self.parts.retain(|part| {
            let keep = kept(index);
            index += 1;
            if !keep {
                changes.push(StandardizationChange::Removed {
                    molecule: part.source,
                    name,
                });
            }
            keep
        });
    }
}
