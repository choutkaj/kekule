//! Atom types from elements, bonds, formal charges and MDL aromaticity.
//!
//! The rules are in the crate's `MODEL.md`. They read the
//! molecule as it is drawn: protonation states are never changed.

use std::sync::Arc;

use kekule_chem::perception::Perceived;
use kekule_core::molecule::BondOrder;

const HYDROGEN: u8 = 1;
const CARBON: u8 = 6;
const NITROGEN: u8 = 7;
const OXYGEN: u8 = 8;
const SULFUR: u8 = 16;

/// How a bond counts in the rules; an aromatic bond's order does not.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum BondClass {
    /// Every bond that is none of the others.
    Single,
    Double,
    Triple,
    Aromatic,
}

#[derive(Debug)]
struct Atom {
    element: u8,
    symbol: &'static str,
    formal_charge: i8,
    /// Indices of the bonded atoms, with the bonds to them.
    neighbors: Vec<(usize, BondClass)>,
}

impl Atom {
    fn has(&self, class: BondClass) -> bool {
        self.neighbors.iter().any(|&(_, c)| c == class)
    }

    fn unsaturated(&self) -> bool {
        self.neighbors.iter().any(|&(_, c)| c != BondClass::Single)
    }

    fn is_terminal(&self) -> bool {
        self.neighbors.len() == 1
    }
}

/// The atom type of every atom of `molecule`, by atom index. `molecule` has its
/// aromaticity perceived in the MDL model and no implicit hydrogens.
pub(crate) fn atom_types(molecule: Perceived<'_>) -> Vec<Arc<str>> {
    let graph = Graph::new(molecule);
    (0..graph.0.len())
        .map(|i| graph.atom_type(i).into())
        .collect()
}

/// The atoms by index.
#[derive(Debug)]
struct Graph(Vec<Atom>);

impl Graph {
    fn new(molecule: Perceived<'_>) -> Self {
        let aromaticity = molecule.perception().aromaticity();
        let mut atoms: Vec<Atom> = molecule
            .atoms()
            .map(|(_, atom)| Atom {
                element: atom.element().atomic_number(),
                symbol: atom.element().symbol(),
                formal_charge: atom.formal_charge(),
                neighbors: Vec::new(),
            })
            .collect();
        for (id, bond) in molecule.bonds() {
            let class = if aromaticity.is_some_and(|a| a.bond_is_aromatic(id)) {
                BondClass::Aromatic
            } else {
                match bond.order() {
                    BondOrder::Double => BondClass::Double,
                    BondOrder::Triple => BondClass::Triple,
                    _ => BondClass::Single,
                }
            };
            let (a, b) = bond.endpoints();
            let (a, b) = (a.index(), b.index());
            atoms[a].neighbors.push((b, class));
            atoms[b].neighbors.push((a, class));
        }
        Self(atoms)
    }

    /// The neighbors of atom `i` other than `except`, with their bonds.
    fn others(&self, i: usize, except: usize) -> impl Iterator<Item = (&Atom, BondClass)> {
        self.0[i]
            .neighbors
            .iter()
            .filter(move |&&(j, _)| j != except)
            .map(|&(j, class)| (&self.0[j], class))
    }

    fn atom_type(&self, i: usize) -> String {
        if self.0[i].element == HYDROGEN {
            self.hydrogen(i)
        } else {
            self.heavy(i)
        }
    }

    fn heavy(&self, i: usize) -> String {
        let atom = &self.0[i];
        let mut key = match atom.element {
            CARBON if atom.has(BondClass::Aromatic) => "C.ar",
            NITROGEN => self.nitrogen(i),
            OXYGEN => self.oxygen(i),
            _ => atom.symbol,
        }
        .to_owned();
        // Nitrogen's rules name its charge themselves, and oxygen's some.
        if atom.element != NITROGEN && charge_qualifier(&key).is_none() {
            match atom.formal_charge {
                1 => key.push_str(".plus"),
                -1 => key.push_str(".minus"),
                _ => {}
            }
        }
        key
    }

    /// A hydrogen on C, N, O or S takes the neighbor's charge qualifier.
    fn hydrogen(&self, i: usize) -> String {
        let [(neighbor, _)] = self.0[i].neighbors[..] else {
            return "H".to_owned();
        };
        let base = match self.0[neighbor].element {
            CARBON => "H.C",
            NITROGEN => "H.N",
            OXYGEN => "H.O",
            SULFUR => "H.S",
            _ => return "H".to_owned(),
        };
        match charge_qualifier(&self.heavy(neighbor)) {
            Some(qualifier) => format!("{base}{qualifier}"),
            None => base.to_owned(),
        }
    }

    fn nitrogen(&self, i: usize) -> &'static str {
        let atom = &self.0[i];
        if atom.formal_charge == 1 || self.shares_cation(i) {
            "N.plus"
        } else if atom.formal_charge == -1 {
            if self.is_amide_anion(i) {
                "N.minus.am"
            } else {
                "N.minus"
            }
        } else if atom.has(BondClass::Triple) {
            "N.sp1"
        } else if atom.has(BondClass::Aromatic) {
            "N.ar"
        } else if atom.has(BondClass::Double) {
            "N.dbl"
        } else if atom.neighbors.iter().any(|&(j, _)| self.0[j].unsaturated()) {
            "N.conj"
        } else {
            "N"
        }
    }

    /// A neutral nitrogen whose lone pair shares the charge of a cationic one
    /// across a carbon, as in amidinium, guanidinium and imidazolium.
    fn shares_cation(&self, i: usize) -> bool {
        let atom = &self.0[i];
        let pyridine_like = atom.has(BondClass::Aromatic) && atom.neighbors.len() == 2;
        if atom.formal_charge != 0
            || atom.has(BondClass::Double)
            || atom.has(BondClass::Triple)
            || pyridine_like
        {
            return false;
        }
        atom.neighbors.iter().any(|&(j, _)| {
            self.0[j].element == CARBON
                && self.others(j, i).any(|(other, class)| {
                    other.element == NITROGEN
                        && other.formal_charge == 1
                        && matches!(class, BondClass::Double | BondClass::Aromatic)
                })
        })
    }

    /// An anionic nitrogen whose charge spreads onto a C=O or S=O oxygen.
    fn is_amide_anion(&self, i: usize) -> bool {
        self.0[i].neighbors.iter().any(|&(j, _)| {
            matches!(self.0[j].element, CARBON | SULFUR)
                && self.others(j, i).any(|(other, class)| {
                    other.element == OXYGEN && other.is_terminal() && class == BondClass::Double
                })
        })
    }

    fn oxygen(&self, i: usize) -> &'static str {
        let atom = &self.0[i];
        if let [(center, class)] = atom.neighbors[..] {
            let double = class == BondClass::Double;
            let shares_anion = atom.formal_charge == 0
                && double
                && self
                    .terminal_oxygens(center, i)
                    .any(|(other, _)| other.formal_charge == -1);
            if atom.formal_charge == -1 || shares_anion {
                let shared = self
                    .terminal_oxygens(center, i)
                    .any(|(other, class)| other.formal_charge == -1 || class == BondClass::Double);
                return match self.0[center].formal_charge {
                    1 => "O.minus.zw",
                    0 if !shared => "O.minus.loc",
                    _ => "O.minus",
                };
            }
            if double {
                let on_amide_anion = atom.formal_charge == 0
                    && matches!(self.0[center].element, CARBON | SULFUR)
                    && self
                        .others(center, i)
                        .any(|(other, _)| other.element == NITROGEN && other.formal_charge == -1);
                return if on_amide_anion { "O.dbl.am" } else { "O.dbl" };
            }
        }
        let on_hydrogen = atom
            .neighbors
            .iter()
            .any(|&(j, _)| self.0[j].element == HYDROGEN);
        if atom.formal_charge == 0 && on_hydrogen {
            "O.oh"
        } else {
            "O"
        }
    }

    /// The oxygens bonded only to `center`, other than `except`.
    fn terminal_oxygens(
        &self,
        center: usize,
        except: usize,
    ) -> impl Iterator<Item = (&Atom, BondClass)> {
        self.others(center, except)
            .filter(|(other, _)| other.element == OXYGEN && other.is_terminal())
    }
}

/// The part of a type from its `.plus` or `.minus` on, if it has one.
fn charge_qualifier(key: &str) -> Option<&str> {
    key.find(".plus")
        .or_else(|| key.find(".minus"))
        .map(|start| &key[start..])
}

#[cfg(test)]
mod tests;
