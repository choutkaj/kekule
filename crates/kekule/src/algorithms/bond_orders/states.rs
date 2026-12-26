//! The states an atom may take, a formal charge and a hydrogen count for
//! each sum of its bond orders, and what each costs against the atom's
//! geometry, its explicit hydrogens and chemical plausibility.

use super::chemistry::allowed_valences;
use super::reference::saturated_floor;
use super::shape::Shape;

/// The penalty of an atom left in no valence its element allows.
pub(super) const UNRESOLVED: f64 = 40.0;
/// The standard error assumed for a bond length, in ångström, at a geometry
/// weight of one.
pub(super) const LENGTH_ERROR: f64 = 0.04;

/// The penalty of a hydrogen on the oxygen of an oxoacid that is assigned as
/// its anion.
const OXOACID_HYDROGEN: f64 = 6.0;

/// What is known about one atom before bond orders are chosen.
#[derive(Debug, Clone)]
pub(super) struct AtomContext {
    /// Atomic number.
    pub(super) z: u8,
    /// The valence its bonds give it when every free bond is single.
    pub(super) sigma: u8,
    /// Its geometry.
    pub(super) shape: Shape,
    /// Each free bond's other element and length.
    pub(super) free_bonds: Vec<(u8, f64)>,
    /// The number of metals it coordinates.
    pub(super) metals: u8,
    /// The number of its neighbours that are neither hydrogen nor metal.
    pub(super) heavy: u8,
    /// The penalty of each hydrogen it would take that the model lacks;
    /// infinite when its explicit hydrogens are all it has.
    pub(super) hydrogen_penalty: f64,
    /// The charge the caller states.
    pub(super) stated_charge: Option<i8>,
    /// Whether it is a terminal atom on an atom that makes its anion an
    /// acid's: a heteroatom, or a carbon that can hold a multiple bond.
    pub(super) acidic: bool,
    /// Whether a nitrogen may be drawn with five bonds: it has a terminal
    /// oxygen, sulfur or nitrogen neighbour, as in a nitro group or an amine
    /// oxide, or it is the linear middle atom of an azide or a diazo group.
    pub(super) oxide: bool,
    /// Whether it is an oxygen of an oxoacid of phosphorus, sulfur, arsenic
    /// or selenium, or of nitric acid, that is assigned as the acid's anion:
    /// the model has no hydrogens and the caller asked for it.
    pub(super) oxoacid: bool,
    /// Whether it is the carbon or the oxygen of a pair bonded to nothing
    /// else but metals, which may be carbon monoxide.
    pub(super) monoxide: bool,
    /// The number of its oxygen neighbours that have no other neighbour.
    pub(super) terminal_oxygens: u8,
    /// What its geometry weighs against valence and charge.
    pub(super) weight: f64,
}

/// One state of an atom for a given sum of bond orders.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct AtomState {
    /// The formal charge.
    pub(super) charge: i8,
    /// The implicit hydrogens.
    pub(super) hydrogens: u8,
    /// The penalty.
    pub(super) cost: f64,
    /// Whether the valence is one the element allows.
    pub(super) resolved: bool,
}

/// The valences of `z` at `charge` that assignment allows while it searches.
/// Nitrogen may hold five and chlorine, bromine and iodine up to seven, as
/// drawn nitro groups and perchlorates do; the result is then written with
/// separated charges, as the valence model requires.
pub(super) fn search_valences(z: u8, charge: i8) -> Option<&'static [u8]> {
    match (z, charge) {
        (7, 0) => Some(&[3, 5]),
        (17 | 35 | 53, 0) => Some(&[1, 3, 5, 7]),
        _ => allowed_valences(z, charge),
    }
}

/// Whether atoms of `z` take part in assignment at all.
pub(super) fn takes_part(z: u8) -> bool {
    matches!(
        z,
        5..=9 | 14..=17 | 32..=35 | 51..=53 | 85
    )
}

/// Whether atoms of `z` may hold a multiple bond.
pub(super) fn holds_multiple_bonds(z: u8) -> bool {
    !matches!(z, 5 | 9 | 14 | 32)
}

/// The most that multiple bonds can add to the valence of an atom.
pub(super) fn largest_excess(context: &AtomContext) -> u8 {
    if !holds_multiple_bonds(context.z) {
        return 0;
    }
    let charges: &[i8] = match context.stated_charge {
        Some(_) => &[],
        None => &[-1, 0, 1],
    };
    context
        .stated_charge
        .iter()
        .chain(charges)
        .filter_map(|&charge| search_valences(context.z, charge)?.last().copied())
        .max()
        .map_or(0, |largest| largest.saturating_sub(context.sigma))
}

/// The neutral atom's lowest valence less the valence its bonds give it:
/// the multiple bonds or hydrogens it lacks.
pub(super) fn deficit(context: &AtomContext) -> u8 {
    search_valences(context.z, 0)
        .and_then(|valences| valences.first().copied())
        .map_or(0, |lowest| lowest.saturating_sub(context.sigma))
}

fn squared_excess(value: f64, scale: f64) -> f64 {
    if value > 0.0 {
        (value / scale).powi(2)
    } else {
        0.0
    }
}

/// The penalty of the formal charge `charge` on an atom whose multiple
/// bonds add `excess` to its valence.
fn charge_cost(context: &AtomContext, excess: u8, charge: i8) -> f64 {
    if context.stated_charge == Some(charge) || charge == 0 {
        return 0.0;
    }
    let metal = context.metals > 0;
    let sigma = context.sigma;
    match (context.z, charge) {
        (8, -1) if context.oxoacid => 0.0,
        // Carbon monoxide is written with its charges.
        (6, -1) | (8, 1) if context.monoxide && excess == 2 => 0.0,
        // Ammonium, then iminium and pyridinium, then nitrilium.
        (7, 1) => match excess {
            0 => 2.0,
            1 => 3.0,
            _ => 4.0,
        },
        (7, -1) if metal => 1.5,
        (7, -1) => 10.0,
        (8 | 16 | 34, -1) if metal => 1.5,
        (8 | 16 | 34, -2) => 3.0,
        (8, -1) if context.acidic => 3.0,
        (8, -1) => 9.0,
        (16 | 34, -1) => 5.0,
        (8, 1) if sigma == 3 => 4.0,
        (8, 1) => 16.0,
        (16 | 34, 1) if excess == 0 || sigma == 4 => 3.0,
        (16 | 34, 1) => 13.0,
        (15 | 33, 1) => 3.0,
        // Hexafluorophosphate, then a phosphide.
        (15 | 33, -1) if sigma + excess == 6 => 3.0,
        (15 | 33, -1) if sigma + excess <= 2 => 8.0,
        (5, -1) => 2.0,
        (6, -1) if metal => 5.0,
        (6, -1) if excess == 2 => 6.0,
        (6, -1) => 20.0,
        (6, 1) => 22.0,
        (17 | 35 | 53, 1) => 6.0,
        // A halide: a ligand of a metal, or an ion of its own.
        (9 | 17 | 35 | 53, -1) if metal || sigma == 0 => 1.5,
        _ => 25.0,
    }
}

/// The penalty of an atom's geometry when its multiple bonds add `excess`
/// to its valence and it takes `hydrogens` implicit hydrogens.
fn geometry_cost(context: &AtomContext, excess: u8, hydrogens: u8) -> f64 {
    let shape = &context.shape;
    let mut cost = 0.0;
    let hybridizes = matches!(context.z, 5..=7);
    if let Some(pyramidality) = shape.pyramidality {
        let coordination = shape.neighbours + usize::from(hydrogens);
        if excess >= 1 && hybridizes {
            cost += (pyramidality / 0.3).powi(2);
        } else if coordination == 4 && matches!(context.z, 6 | 7) {
            cost += squared_excess(0.85 - pyramidality, 0.3);
        }
    }
    if let Some(angle) = shape.angle {
        if matches!(context.z, 6 | 7) {
            if excess >= 2 {
                cost += squared_excess(165.0 - angle, 10.0);
            } else {
                cost += squared_excess(angle - 150.0, 10.0);
                if context.z == 6 && excess == 0 {
                    cost += squared_excess(angle - 117.0, 6.0);
                }
                // A trigonal carbon outside a small ring opens no less
                // than a tetrahedral one does.
                if context.z == 6 && excess == 1 && !shape.small_ring {
                    cost += squared_excess(115.0 - angle, 5.0);
                }
            }
        }
    }
    // A saturated atom's bonds are no shorter than single bonds are. An
    // atom with a lone pair is only asked where it could hold a multiple
    // bond without a charge.
    let asked = match context.z {
        6 => true,
        7 => shape.neighbours <= 2,
        _ => shape.neighbours == 1,
    };
    if excess == 0 && asked {
        let scale = if context.z == 6 { LENGTH_ERROR } else { 0.03 };
        for &(other, length) in &context.free_bonds {
            if let Some(floor) = saturated_floor(context.z, other) {
                cost += squared_excess(floor - length, scale);
            }
        }
        // A carbon between two eclipsed bonds lies in a flat ring, as an
        // unsaturated one does. One eclipsed bond is any envelope's, and a
        // ring of five is nearly flat whatever it holds.
        if context.z == 6 && shape.neighbours == 2 && shape.eclipsed == 2 && !shape.small_ring {
            cost += 3.0;
        }
    }
    cost * context.weight + coordination_cost(context, excess)
}

/// The penalty of a valence that the atom's neighbours make implausible,
/// whatever the coordinates say: sulfur or selenium with four neighbours is
/// a sulfone's, not a sulfurane's, one with two neighbours holds two double
/// bonds as sulfur dioxide does, not as a thiophene drawn with four bonds at
/// its sulfur would, and a nitrogen with two terminal oxygens is a nitro
/// group's, not a dihydroxylamine's.
fn coordination_cost(context: &AtomContext, excess: u8) -> f64 {
    match context.z {
        16 | 34 if context.shape.neighbours == 4 && context.sigma + excess == 4 => 8.0,
        // The bonds of a thiophene's sulfur are as short as double bonds
        // to carbon are, so their lengths do not say this.
        16 | 34 if context.shape.neighbours == 2 && excess == 2 => {
            3.0 * f64::from(2 - context.terminal_oxygens.min(2))
        }
        7 if context.terminal_oxygens >= 2 && excess == 0 => 6.0,
        _ => 0.0,
    }
}

/// The states of an atom whose multiple bonds add `excess` to its valence,
/// cheapest first; never empty.
pub(super) fn states(context: &AtomContext, excess: u8) -> Vec<AtomState> {
    let valence = context.sigma + excess;
    // An oxygen, sulfur or selenium that only metals hold may be an oxide.
    let oxide = matches!(context.z, 8 | 16 | 34) && context.sigma == 0 && context.metals > 0;
    let charges: &[i8] = match &context.stated_charge {
        Some(charge) => std::slice::from_ref(charge),
        None if oxide => &[0, -1, 1, -2],
        None => &[0, -1, 1],
    };
    let mut states = Vec::new();
    for &charge in charges {
        let Some(allowed) = search_valences(context.z, charge) else {
            continue;
        };
        let Some(&target) = allowed.iter().find(|&&allowed| allowed >= valence) else {
            continue;
        };
        let hydrogens = target - valence;
        let mut cost = charge_cost(context, excess, charge);
        if hydrogens > 0 {
            if context.hydrogen_penalty.is_infinite() {
                continue;
            }
            // Hydrogens fill the lowest valence only, but for the hydrogen
            // of a phosphonate, on a phosphorus that holds its double bond.
            if target != allowed[0] {
                if !(matches!(context.z, 15 | 33) && excess >= 1 && hydrogens == 1) {
                    continue;
                }
                cost += 2.0;
            }
            // A halogen without a covalent bond is a halide, not a
            // hydrogen halide.
            if matches!(context.z, 9 | 17 | 35 | 53) && context.sigma == 0 {
                continue;
            }
            // An acid's oxygen, a sulfur or a selenium binds a metal as its
            // anion.
            if context.metals > 0
                && charge == 0
                && (matches!(context.z, 16 | 34) || (context.z == 8 && context.acidic))
            {
                cost += 2.0;
            }
            // A charged atom takes hydrogens only as an onium does, and a
            // carbanion whatever states its charge: the carbon of carbon
            // monoxide holds a triple bond, not a hydrogen.
            if charge != 0 && (context.stated_charge.is_none() || (context.z == 6 && charge < 0)) {
                cost += 1.0;
            }
            // A strong acid's oxygen is its anion's.
            if context.oxoacid {
                cost += OXOACID_HYDROGEN;
            }
            cost += context.hydrogen_penalty * f64::from(hydrogens);
        }
        // A drawn nitro group or amine oxide, written later with charges.
        if context.z == 7 && charge == 0 && target == 5 {
            if !context.oxide {
                continue;
            }
            cost += 1.0;
        }
        cost += geometry_cost(context, excess, hydrogens);
        states.push(AtomState {
            charge,
            hydrogens,
            cost,
            resolved: true,
        });
    }
    if states.is_empty() {
        let nearest = [-1, 0, 1]
            .into_iter()
            .filter_map(|charge| search_valences(context.z, charge))
            .flatten()
            .map(|&allowed| allowed.abs_diff(valence))
            .min()
            .unwrap_or(0);
        states.push(AtomState {
            charge: context.stated_charge.unwrap_or(0),
            hydrogens: 0,
            cost: UNRESOLVED + 6.0 * f64::from(nearest) + geometry_cost(context, excess, 0),
            resolved: false,
        });
    }
    states.sort_by(|a, b| a.cost.total_cmp(&b.cost));
    states
}
