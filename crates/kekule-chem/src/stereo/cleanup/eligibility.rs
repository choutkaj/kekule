use super::atom_hydrogen_count;
use crate::perception::Perceived;
use kekule_core::molecule::Atom;
use kekule_core::molecule::BondOrder;
use kekule_core::stereo::StereoCarrier;
use kekule_core::topology::AtomIndex;

/// Local tetrahedral carrier geometry. Bond multiplicity changes electron
/// counting, not the number of ligand directions (for example a phosphoryl O).
pub(super) fn tetrahedral_carriers(
    mol: Perceived<'_>,
    center: AtomIndex,
) -> Option<Vec<StereoCarrier>> {
    let atom = mol.atom(center)?;
    if atom.element().symbol() == "H" {
        return None;
    }
    let mut carriers = Vec::new();
    let mut valence = usize::from(atom_hydrogen_count(mol, center));
    for (_, bond) in mol.incident_bonds(center)? {
        valence += match bond.order() {
            BondOrder::Single => 1,
            BondOrder::Double => 2,
            // These coordination environments are outside this tetrahedral model.
            _ => return None,
        };
        carriers.push(StereoCarrier::Atom(
            bond.other_atom(center).expect("the bond joins the atom"),
        ));
    }
    let hydrogens = atom_hydrogen_count(mol, center);
    if hydrogens > 1 {
        return None;
    }
    carriers.sort_by_key(|carrier| carrier.canonical_order_key());
    if hydrogens == 1 {
        carriers.push(StereoCarrier::ImplicitHydrogen);
    }
    if carriers.len() == 3 {
        let lone_pair = match atom.element().symbol() {
            // Trigonal-pyramidal phosphines/arsines may have a hydrogen ligand.
            "P" | "As" => true,
            "N" => super::nitrogen::lone_pair_is_stereogenic(mol, center),
            "S" | "Se" => {
                hydrogens == 0 && (valence == 4 || (valence == 3 && atom.formal_charge() == 1))
            }
            _ => false,
        };
        if lone_pair {
            carriers.push(StereoCarrier::ImplicitLonePair);
        }
    }
    (carriers.len() == 4).then_some(carriers)
}

pub(super) fn unclassified_tetrahedral_geometry(mol: Perceived<'_>, center: AtomIndex) -> bool {
    tetrahedral_carriers(mol, center).is_none()
        && atom_hydrogen_count(mol, center) <= 1
        && !super::nitrogen::classified(&mol, center)
}

#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct AtomIdentity {
    element: u8,
    isotope: Option<u16>,
    charge: i8,
    radical: Option<(u8, Option<u8>)>,
}

impl AtomIdentity {
    pub(super) fn of(atom: &Atom) -> Self {
        Self {
            element: atom.element().atomic_number(),
            isotope: atom.isotope().map(std::num::NonZero::get),
            charge: atom.formal_charge(),
            radical: atom
                .radical()
                .map(|radical| (radical.electron_count(), radical.spin_multiplicity())),
        }
    }
    pub(super) fn hydrogen() -> Self {
        Self {
            element: 1,
            isotope: None,
            charge: 0,
            radical: None,
        }
    }
}

#[derive(PartialEq, Eq)]
struct TerminalLigand {
    atom: AtomIdentity,
    bond: BondOrder,
    hydrogens: Vec<AtomIdentity>,
}

/// Proves equivalence only for terminal atoms/groups whose other neighbors are
/// terminal hydrogens. General branch and ring equivalence needs a separate
/// symmetry analysis. Atom maps are annotations, not chemical distinctions.
pub(super) fn has_repeated_terminal_ligands(
    mol: Perceived<'_>,
    center: AtomIndex,
    carriers: &[StereoCarrier],
) -> bool {
    let mut known = Vec::new();
    for carrier in carriers {
        let identity = match carrier {
            StereoCarrier::ImplicitHydrogen => Some(TerminalLigand {
                atom: AtomIdentity::hydrogen(),
                bond: BondOrder::Single,
                hydrogens: Vec::new(),
            }),
            StereoCarrier::Atom(atom) => terminal_ligand(mol, center, *atom),
            StereoCarrier::ImplicitLonePair => None,
        };
        if let Some(identity) = identity {
            if known.contains(&identity) {
                return true;
            }
            known.push(identity);
        }
    }
    false
}

fn terminal_ligand(
    mol: Perceived<'_>,
    center: AtomIndex,
    carrier: AtomIndex,
) -> Option<TerminalLigand> {
    if let Some(atom) = interchangeable_chalcogen(mol, center, carrier) {
        return Some(TerminalLigand {
            atom,
            bond: BondOrder::Single,
            hydrogens: Vec::new(),
        });
    }
    let atom = mol.atom(carrier)?;
    let count = mol.implicit_hydrogens(carrier)?;
    let mut hydrogens: Vec<_> = (0..count).map(|_| AtomIdentity::hydrogen()).collect();
    let mut attachment = None;
    for (_, bond) in mol.incident_bonds(carrier)? {
        let neighbor = bond.other_atom(carrier).expect("the bond joins the atom");
        if neighbor == center {
            attachment = Some(bond.order());
            continue;
        }
        let hydrogen = mol.atom(neighbor)?;
        if hydrogen.element().symbol() != "H"
            || bond.order() != BondOrder::Single
            || mol.neighbors(neighbor)?.count() != 1
            || atom_hydrogen_count(mol, neighbor) != 0
        {
            return None;
        }
        hydrogens.push(AtomIdentity::of(hydrogen));
    }
    hydrogens.sort_unstable();
    // Isotopically distinct hydrogen ligands can make this terminal group
    // stereogenic itself. Its relationship to another such group then belongs
    // to the stereo dependency analysis, not this constitutional proof.
    if hydrogens.len() >= 2 && hydrogens.windows(2).all(|pair| pair[0] != pair[1]) {
        return None;
    }
    Some(TerminalLigand {
        atom: AtomIdentity::of(atom),
        bond: attachment?,
        hydrogens,
    })
}

/// The identity of a terminal chalcogen (O, S, Se, Te) on a phosphorus-group
/// or chalcogen center, when it differs from its siblings only by what
/// proton transfer and resonance move: `=O`, `-OH` and `-O⁻` of a phosphate
/// or a sulfinate are one ligand. A single or double bond, charge 0 or -1 and
/// at most one hydrogen (of any isotope) or metal are ignored, as the bond
/// of a phosphate oxygen to a metal is ionic or coordinative; the element,
/// the isotope and a radical are kept, so a phosphorothioate's O and S, or
/// an ¹⁸O label, still differ.
pub(super) fn interchangeable_chalcogen(
    mol: Perceived<'_>,
    center: AtomIndex,
    ligand: AtomIndex,
) -> Option<AtomIdentity> {
    let atom = mol.atom(ligand)?;
    if !matches!(atom.element().symbol(), "O" | "S" | "Se" | "Te")
        || !matches!(atom.formal_charge(), 0 | -1)
        || !matches!(
            mol.atom(center)?.element().symbol(),
            "P" | "As" | "Sb" | "S" | "Se" | "Te"
        )
    {
        return None;
    }
    let mut hydrogens = usize::from(atom_hydrogen_count(mol, ligand));
    let mut metals = 0;
    for (_, bond) in mol.incident_bonds(ligand)? {
        let neighbor = bond.other_atom(ligand).expect("the bond joins the atom");
        if neighbor == center {
            if !matches!(bond.order(), BondOrder::Single | BondOrder::Double) {
                return None;
            }
            continue;
        }
        let element = mol.atom(neighbor)?.element();
        if element.is_metal() {
            metals += 1;
        } else if bond.order() != BondOrder::Single
            || element.symbol() != "H"
            || mol.neighbors(neighbor)?.count() != 1
        {
            return None;
        } else {
            hydrogens += 1;
        }
    }
    (hydrogens + metals <= 1).then(|| AtomIdentity {
        charge: 0,
        ..AtomIdentity::of(atom)
    })
}
