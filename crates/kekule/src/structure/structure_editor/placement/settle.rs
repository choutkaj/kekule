//! Settling atoms and bonds of a structure draft after a chemistry edit:
//! builder hydrogen counts at ideal positions, the angles between an atom's
//! neighbors, and ideal bond lengths.
use super::stereo::{configuration, contradicts, neighbor_plane, reflect};
use super::{bond_length, draft_error, DomainChange, StructureEditor};
use crate::math::{Point3, Vector3};
use crate::molecule::valence_model::rdkit_hydrogens_at_valence;
use crate::molecule::{BondOrder, Element};
use crate::structure::placement::{
    builder_charges, builder_hydrogen_count, clearance, clearest_sites, fit_shape, free_sites,
    models_lone_pairs, perpendicular, smallest_angle, unit, AtomShape, NameAllocator,
    PlacementError, Rotation, SettledAtom, SettledAtomsReport, SettledBond, SettledBondsReport,
    SiteQuery,
};
use crate::topology::edit::{EditAtomId, EditBondId};
use crate::topology::StoredCenter;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

/// The tetrahedral angle in degrees, `acos(-1/3)`.
const TETRAHEDRAL: f64 = 109.471_220_634_490_7;
/// Angles within this many degrees of their shape's stay as they are, so a
/// measured geometry keeps its small deviations.
const ANGLE_TOLERANCE: f64 = 5.0;
/// Bond lengths within this, in nm, of their ideal ones stay as they are.
const LENGTH_TOLERANCE: f64 = 1.0e-4;
/// Where a ring holds an atom's angles, a neighbor within this many degrees
/// of its clearest direction stays.
const CLEAR_TOLERANCE: f64 = 1.0;
/// A position within this, in nm, of where an atom is does not move it.
const MOVE_TOLERANCE: f64 = 1.0e-9;

/// What settling one atom needs to know, perceived before anything changes.
#[derive(Debug)]
struct AtomPlan {
    atom: EditAtomId,
    /// Neighbors other than its hydrogens, in neighbor order.
    others: Vec<EditAtomId>,
    /// Its hydrogens: explicit hydrogens singly bonded to it alone.
    hydrogens: Vec<EditAtomId>,
    /// The hydrogens it takes.
    target: usize,
    shape: Option<AtomShape>,
    lone_pairs: usize,
    /// The length of a bond from it to a hydrogen, in nm.
    length: f64,
    /// Its stored configuration, which settling realizes.
    center: Option<StoredCenter>,
}

/// How one atom's neighbors settled before its hydrogens are placed.
#[derive(Debug, Default)]
struct AngleSettlement {
    /// The atoms of the sides that turned.
    turned: Vec<EditAtomId>,
    /// Whether a ring holds an angle off its shape's.
    in_ring: bool,
    /// The fit of its whole shape, when its neighbors settle together.
    fit: Option<FitOrder>,
}

/// The order in which an atom's neighbors fit its shape.
#[derive(Debug)]
struct FitOrder {
    /// Indices of its other neighbors: those that do not move first (the
    /// largest side's, then those of sides in a ring with the atom), then
    /// the others by side size, largest first.
    order: Vec<usize>,
    /// How many of `order` do not move.
    held: usize,
}

/// The atoms beyond one or more neighbors of an atom, reached without
/// crossing it; neighbors whose sides meet lie in a ring with it.
#[derive(Debug)]
struct Side {
    /// Indices of the neighbors, ascending.
    neighbors: Vec<usize>,
    atoms: Vec<EditAtomId>,
    /// Atoms whose neighbors are not searched yet; empty once complete.
    queue: VecDeque<EditAtomId>,
}

/// Where one atom's hydrogens go.
#[derive(Debug, Default)]
struct HydrogenPlan {
    /// Kept hydrogens and their new positions.
    kept: Vec<(EditAtomId, Point3)>,
    removed: Vec<EditAtomId>,
    /// Positions of the new hydrogens.
    new: Vec<Point3>,
    /// Every hydrogen's position, in order of the atom's sites.
    points: Vec<Point3>,
}

/// Planned positions over the draft's.
type Moves = BTreeMap<EditAtomId, Point3>;

impl StructureEditor {
    /// Settles each distinct atom in `atoms` after an edit changed its
    /// element, charge, or bonds, as a builder does:
    ///
    /// - It takes its builder hydrogen count, from its element, charge, and
    ///   the bond orders to its other neighbors
    ///   ([`builder_hydrogen_count`](crate::structure::placement::builder_hydrogen_count)),
    ///   so the hydrogens it has do not count: methane charged +1 loses one,
    ///   and back at 0 gains it again. Hydrogens are added or deleted to
    ///   reach it, those that stay keep their identity, and none stays
    ///   implicit. Outside the builder's states the valence model gives the
    ///   count from the same bonds.
    /// - When it has two other neighbors whose angle is more than 5° off the
    ///   one of its shape (180° linear, 120° trigonal, 109.47° tetrahedral),
    ///   the smaller side of the two, by atoms, turns about it to that angle:
    ///   a carbon made sp is straight, and a straight one made sp² or sp³
    ///   bends in a deterministic plane. When both sides lie in a ring with
    ///   it, nothing turns, and the entry reports it.
    /// - When an s- or p-block atom has three or more other neighbors, or
    ///   two on a trigonal bipyramid or an octahedron, its whole shape fits
    ///   them, its lone pairs on their own sites (equatorial on a trigonal
    ///   bipyramid, trans on an octahedron). The neighbor of the largest
    ///   side, by atoms, stays, and each other neighbor more than 5° off its
    ///   site turns onto it with its side: methanesulfenic acid's sulfur
    ///   that takes a chlorine and a hydrogen becomes a seesaw, and
    ///   trimethylphosphine with a chlorine a trigonal bipyramid. Neighbors
    ///   whose sides lie in a ring with it stay, and when one is off its
    ///   site the entry reports it; the other neighbors then turn to within
    ///   1° of the directions clearest of the held ones, of each other, and
    ///   of the hydrogens and lone pairs.
    /// - All its hydrogens move to the free sites of its shape, at the
    ///   element pair's bond length, from its other neighbors and lone pairs
    ///   alone ([`placement`](crate::structure::placement)): methyl anion
    ///   pyramidal, methyl cation and borane planar, ammonium tetrahedral.
    ///   No hydrogen comes nearer another neighbor or hydrogen than the
    ///   shape's smallest angle (90° on a trigonal bipyramid or an
    ///   octahedron) less 5°. When its sites would, as beside neighbors a
    ///   ring holds off them, the hydrogens move with the lone pairs to the
    ///   directions clearest of the neighbors and of each other, and past
    ///   what the lone pairs leave, of the neighbors alone; a ring may hold
    ///   the neighbors where no direction keeps that angle, and the
    ///   hydrogens then take the clearest there are. Three neighbors a ring
    ///   holds in a plane leave a hydrogen normal to it, and two leave two
    ///   hydrogens mirrored about it.
    /// - At a stored stereocenter, neighbors drawn flat turn, and its
    ///   hydrogen goes, the way the stored configuration requires; a
    ///   configuration the atoms already contradict is left as it is.
    ///
    /// The hydrogens of an atom are explicit hydrogens singly bonded to it
    /// alone; a hydrogen that is another atom's is left to it. New hydrogens
    /// join their atom's residue under the next free names. No other atom
    /// moves, and bond lengths stay; [`Self::settle_bonds`] sets them.
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] for an invalid
    /// handle, [`PlacementError::BuilderValence`] for a charge or valence
    /// outside the builder's states, [`PlacementError::InvalidValence`] for
    /// an atom outside them over its valence,
    /// [`PlacementError::UnsupportedGeometry`] for more than six domains,
    /// [`PlacementError::DegenerateGeometry`] when a neighbor coincides with
    /// the atom, [`PlacementError::NoFreePosition`] when its shape has fewer
    /// free sites than hydrogens or, with no ring holding its angles, a
    /// hydrogen would come nearer a neighbor than that,
    /// [`PlacementError::StereoHydrogen`] when its stereo names an
    /// implicit hydrogen that does not become exactly one new atom,
    /// [`PlacementError::StereoPlacement`] when its hydrogens cannot realize
    /// its stored configuration, and [`PlacementError::UnknownBondLength`].
    /// Stereo that the settled counts leave without a stereo focus is pruned
    /// and listed in [`TopologyEditor::pruned_stereo`](crate::topology::edit::TopologyEditor::pruned_stereo).
    pub fn settle_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = EditAtomId>,
    ) -> Result<SettledAtomsReport, PlacementError> {
        self.settle_atoms_holding(atoms, false)
    }

    /// Settles each distinct atom in `atoms` as [`Self::settle_atoms`] does,
    /// but no other atom moves: its other neighbors stay where they are, at
    /// whatever angles, and only its hydrogens are added, deleted, or placed.
    /// A stored configuration is realized through its hydrogens alone;
    /// neighbors drawn flat stay flat.
    /// The hydrogens take the free sites of its shape from those neighbors,
    /// or, where a site would come nearer a neighbor than the shape's
    /// smallest angle less 5°, the directions clearest of them, as beside
    /// neighbors a ring holds. A host bonds two atoms where they stand with
    /// it, as when it joins two molecules in place. The report's
    /// [`turned_atoms`](crate::structure::placement::SettledAtom::turned_atoms)
    /// are empty, and its
    /// [`angle_in_ring`](crate::structure::placement::SettledAtom::angle_in_ring)
    /// still reports angles a ring holds off its shape's.
    ///
    /// # Errors
    ///
    /// As [`Self::settle_atoms`], except that
    /// [`PlacementError::NoFreePosition`] comes only when the shape has
    /// fewer free sites than hydrogens.
    pub fn settle_atoms_in_place(
        &mut self,
        atoms: impl IntoIterator<Item = EditAtomId>,
    ) -> Result<SettledAtomsReport, PlacementError> {
        self.settle_atoms_holding(atoms, true)
    }

    /// [`Self::settle_atoms`], or with `hold` [`Self::settle_atoms_in_place`].
    fn settle_atoms_holding(
        &mut self,
        atoms: impl IntoIterator<Item = EditAtomId>,
        hold: bool,
    ) -> Result<SettledAtomsReport, PlacementError> {
        let mut seen = BTreeSet::new();
        let mut plans = Vec::new();
        for atom in atoms {
            if !seen.insert(atom) {
                continue;
            }
            self.topology.require_atom(atom)?;
            if self.is_hydrogen_of_neighbor(atom)? {
                continue;
            }
            plans.push(self.atom_plan(atom)?);
        }

        let mut moves = Moves::new();
        let mut angles = Vec::with_capacity(plans.len());
        for plan in &plans {
            angles.push(match self.whole_shape(plan) {
                Some(shape) => self.settle_shape(plan, shape, hold, &mut moves)?,
                None => self.settle_angle(plan, hold, &mut moves)?,
            });
        }
        let centers = plans.iter().map(|plan| plan.atom).collect::<BTreeSet<_>>();
        let mut placed = BTreeMap::new();
        let mut hydrogens = Vec::with_capacity(plans.len());
        for (plan, settlement) in plans.iter().zip(&angles) {
            let hydrogen_plan =
                self.hydrogen_plan(plan, settlement, hold, &moves, &centers, &placed)?;
            moves.extend(hydrogen_plan.kept.iter().copied());
            placed.insert(plan.atom, hydrogen_plan.points.clone());
            hydrogens.push(hydrogen_plan);
        }

        let total = hydrogens.iter().map(|plan| plan.new.len()).sum();
        if total > 0 {
            self.slots
                .try_reserve_atoms(total)
                .map_err(super::super::StructureEditError::from)?;
        }
        let components = self.components.clone();
        let mut names = NameAllocator::new(components.as_deref());
        let mut report = Vec::with_capacity(plans.len());
        for ((plan, hydrogen_plan), settlement) in plans.iter().zip(&hydrogens).zip(angles) {
            let atom = plan.atom;
            let declared = self.topology.materializable_hydrogens(atom)?.0 > 0
                || self.topology.owes_hydrogens(atom);
            let mut added = Vec::new();
            if declared || !hydrogen_plan.removed.is_empty() || !hydrogen_plan.new.is_empty() {
                added = self.structural(|topology| {
                    topology.settle_hydrogens(atom, &hydrogen_plan.removed, hydrogen_plan.new.len())
                })?;
                for (hydrogen, point) in added.iter().zip(&hydrogen_plan.new) {
                    self.place_row(*hydrogen, *point);
                    self.join_residue_of(atom, *hydrogen, &mut names)?;
                }
            }
            let moved = hydrogen_plan
                .kept
                .iter()
                .filter(|(hydrogen, point)| {
                    (self.point(*hydrogen) - *point).norm() > MOVE_TOLERANCE
                })
                .map(|(hydrogen, _)| *hydrogen)
                .collect();
            report.push(SettledAtom {
                atom,
                added,
                removed: hydrogen_plan.removed.clone(),
                moved,
                turned: settlement.turned,
                angle_in_ring: settlement.in_ring,
            });
        }
        // A side may hold hydrogens that a later atom deleted.
        for entry in &mut report {
            entry
                .turned
                .retain(|turned| self.topology.atom(*turned).is_some());
        }
        self.apply_moves(moves);
        self.topology.trade_stereo_carriers();
        Ok(SettledAtomsReport { atoms: report })
    }

    /// Gives each distinct bond in `bonds` the ideal length for its elements
    /// and order
    /// ([`ideal_bond_length`](crate::structure::placement::ideal_bond_length))
    /// by moving the smaller side of the bond, by atoms, along it, so a
    /// single bond made double shortens from 1.54 to 1.34 Å without moving
    /// the larger part of the molecule. A bond in a ring has no side that
    /// moves alone; it keeps its length, and its entry reports it. A length
    /// within 0.001 Å of the ideal one stays. Bonds are settled in order,
    /// each from the positions the earlier ones left. Angles stay;
    /// [`Self::settle_atoms`] sets them.
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] for an invalid
    /// handle, [`PlacementError::UnknownBondLength`], and
    /// [`PlacementError::DegenerateGeometry`] when the bond's atoms coincide.
    pub fn settle_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = EditBondId>,
    ) -> Result<SettledBondsReport, PlacementError> {
        let mut seen = BTreeSet::new();
        let mut moves = Moves::new();
        let mut report = Vec::new();
        for bond in bonds {
            if !seen.insert(bond) {
                continue;
            }
            let value = self.topology.require_bond(bond)?;
            let (a, b) = (value.a(), value.b());
            let ideal = bond_length(self.element(a), self.element(b), value.order)?;
            let along = at(self, &moves, b) - at(self, &moves, a);
            let direction = unit(along).ok_or(PlacementError::DegenerateGeometry { atom: a })?;
            let shift = ideal - along.norm();
            let mut settled = SettledBond {
                bond,
                moved: Vec::new(),
                in_ring: false,
            };
            if shift.abs() > LENGTH_TOLERANCE {
                match self.smaller_side([(a, b), (b, a)])? {
                    None => settled.in_ring = true,
                    Some((side, atoms)) => {
                        let shift = if side == 0 { direction } else { -direction } * shift;
                        for atom in &atoms {
                            let point = at(self, &moves, *atom) + shift;
                            moves.insert(*atom, point);
                        }
                        settled.moved = atoms;
                    }
                }
            }
            report.push(settled);
        }
        self.apply_moves(moves);
        Ok(SettledBondsReport { bonds: report })
    }

    /// Whether `atom` is a hydrogen of its one neighbor.
    fn is_hydrogen_of_neighbor(&self, atom: EditAtomId) -> Result<bool, PlacementError> {
        let neighbors = self.topology.neighbors(atom)?.collect::<Vec<_>>();
        match neighbors.as_slice() {
            [neighbor] => self.is_replaceable_hydrogen(*neighbor, atom),
            _ => Ok(false),
        }
    }

    /// Perceives how `atom` settles: its hydrogens and other neighbors, its
    /// builder hydrogen count, and its shape with that count.
    fn atom_plan(&self, atom: EditAtomId) -> Result<AtomPlan, PlacementError> {
        let value = self.topology.require_atom(atom)?.clone();
        let mut others = Vec::new();
        let mut hydrogens = Vec::new();
        let mut valence = 0;
        for bond in self.topology.incident_bonds(atom)?.collect::<Vec<_>>() {
            let bond = self.topology.require_bond(bond)?;
            let other = if bond.a() == atom { bond.b() } else { bond.a() };
            if self.is_replaceable_hydrogen(atom, other)? {
                hydrogens.push(other);
            } else {
                others.push(other);
                valence += usize::from(bond.order.valence());
            }
        }
        let radical = value
            .radical
            .map_or(0, |radical| usize::from(radical.electron_count()));
        let target = if builder_charges(value.element).is_some() {
            builder_hydrogen_count(value.element, value.formal_charge, valence + radical)
                .map_err(|error| PlacementError::BuilderValence { atom, error })?
        } else {
            usize::from(
                rdkit_hydrogens_at_valence(&value, valence, !others.is_empty())
                    .ok_or(PlacementError::InvalidValence { atom })?,
            )
        };
        let (domains, lone_pairs) = self.domains_with(
            atom,
            DomainChange {
                without: &hydrogens,
                substituents: target,
                valence: target,
                coordinate: 0,
                multiple: false,
            },
        )?;
        let shape = match domains {
            0 => None,
            _ => Some(
                AtomShape::from_domains(domains)
                    .ok_or(PlacementError::UnsupportedGeometry { atom, domains })?,
            ),
        };
        let length = match target {
            0 => 0.0,
            _ => bond_length(value.element, Element::H, BondOrder::Single)?,
        };
        self.topology
            .check_settled_stereo(atom, target.saturating_sub(hydrogens.len()))
            .map_err(|error| draft_error(error, atom))?;
        let center = self.center_to_realize(atom, |other| self.point(other))?;
        Ok(AtomPlan {
            atom,
            others,
            hydrogens,
            target,
            shape,
            lone_pairs,
            length,
            center,
        })
    }

    /// The shape of the atom of `plan` when its neighbors settle together:
    /// three or more other neighbors, or two of a trigonal bipyramid or an
    /// octahedron, on an atom whose shape follows its electrons.
    fn whole_shape(&self, plan: &AtomPlan) -> Option<AtomShape> {
        let shape = plan.shape?;
        let together = match plan.others.len() {
            0 | 1 => false,
            2 => shape.domains() > 4,
            _ => true,
        };
        (together && models_lone_pairs(self.element(plan.atom))).then_some(shape)
    }

    /// Fits the atom of `plan` to its `shape` and turns about it, in
    /// `moves`, the side of each neighbor that moves alone and is more than
    /// the tolerance off its site; the largest side and sides in a ring
    /// with the atom stay, and with `hold` every side does.
    fn settle_shape(
        &self,
        plan: &AtomPlan,
        shape: AtomShape,
        hold: bool,
        moves: &mut Moves,
    ) -> Result<AngleSettlement, PlacementError> {
        let atom = plan.atom;
        let center = at(self, moves, atom);
        let (sides, largest) = self.neighbor_sides(atom, &plan.others)?;
        let mut order = sides[largest].neighbors.clone();
        for (index, side) in sides.iter().enumerate() {
            if index != largest && side.neighbors.len() > 1 {
                order.extend(&side.neighbors);
            }
        }
        let held = order.len();
        let mut alone = sides
            .iter()
            .enumerate()
            .filter(|(index, side)| *index != largest && side.neighbors.len() == 1)
            .map(|(_, side)| side)
            .collect::<Vec<_>>();
        alone.sort_by(|a, b| {
            b.atoms
                .len()
                .cmp(&a.atoms.len())
                .then(a.neighbors.cmp(&b.neighbors))
        });
        order.extend(alone.iter().map(|side| side.neighbors[0]));
        let Some(directions) = order
            .iter()
            .map(|index| unit(at(self, moves, plan.others[*index]) - center))
            .collect::<Option<Vec<_>>>()
        else {
            // The hydrogen plan reports a neighbor on the atom.
            return Ok(AngleSettlement::default());
        };
        if hold {
            // Every neighbor holds still; only the sides in a ring with the
            // atom say whether a ring holds an angle off the shape's.
            let ring = sides
                .iter()
                .filter(|side| side.neighbors.len() > 1)
                .flat_map(|side| &side.neighbors)
                .filter_map(|index| unit(at(self, moves, plan.others[*index]) - center))
                .collect::<Vec<_>>();
            let in_ring = !ring.is_empty() && {
                let fit = fit_shape(shape, plan.lone_pairs, &ring, ring.len())
                    .map_err(|_| PlacementError::DegenerateGeometry { atom })?;
                (0..ring.len()).any(|position| {
                    angle_between(ring[position], fit.sites[fit.taken[position]]) > ANGLE_TOLERANCE
                })
            };
            return Ok(AngleSettlement {
                in_ring,
                fit: Some(FitOrder {
                    held: order.len(),
                    order,
                }),
                ..AngleSettlement::default()
            });
        }
        let fit = fit_shape(shape, plan.lone_pairs, &directions, held)
            .map_err(|_| PlacementError::DegenerateGeometry { atom })?;
        let site = |position: usize| fit.sites[fit.taken[position]];
        let mut settlement = AngleSettlement {
            in_ring: (0..held).any(|position| {
                angle_between(directions[position], site(position)) > ANGLE_TOLERANCE
            }),
            ..AngleSettlement::default()
        };
        // Held neighbors off their sites leave the others the directions
        // clearest of them and of each other, beside the free sites and
        // lone pairs.
        let (targets, tolerance) = if settlement.in_ring {
            let mut start = (held..directions.len()).map(site).collect::<Vec<_>>();
            start.extend(fit.free());
            start.extend(&fit.lone_pairs);
            let mut clearest = clearest_sites(&directions[..held], &start);
            clearest.truncate(directions.len() - held);
            (clearest, CLEAR_TOLERANCE)
        } else {
            (
                (held..directions.len()).map(site).collect(),
                ANGLE_TOLERANCE,
            )
        };
        // Neighbors drawn flat turn either way; they turn the way the stored
        // configuration requires, mirrored through a plane that holds the
        // held neighbors.
        let mut targets = targets;
        if let Some(stored) = &plan.center {
            let turned = |targets: &[Vector3]| {
                let mut points = BTreeMap::new();
                for (position, index) in order.iter().enumerate() {
                    let neighbor = plan.others[*index];
                    let now = at(self, moves, neighbor);
                    let target = position.checked_sub(held).map(|alone| targets[alone]);
                    let point = match target {
                        Some(target) if angle_between(directions[position], target) > tolerance => {
                            center + target * (now - center).norm()
                        }
                        _ => now,
                    };
                    points.insert(neighbor, point);
                }
                // A hydrogen takes the site the others leave, on the side
                // of the center.
                for hydrogen in &plan.hydrogens {
                    points.insert(*hydrogen, center);
                }
                configuration(
                    stored,
                    center,
                    |atom| {
                        points
                            .get(&atom)
                            .copied()
                            .unwrap_or_else(|| at(self, moves, atom))
                    },
                    None,
                )
            };
            if turned(&targets).is_some_and(|found| found != stored.orientation) {
                let mut plane = (0..held)
                    .map(|position| center + directions[position])
                    .collect::<Vec<_>>();
                if held == 1 {
                    plane.extend(targets.first().map(|target| center + *target));
                }
                if let Some(normal) = neighbor_plane(center, &plane) {
                    let mirrored = targets
                        .iter()
                        .map(|target| reflect(*target, normal))
                        .collect::<Vec<_>>();
                    if turned(&mirrored) == Some(stored.orientation) {
                        targets = mirrored;
                    }
                }
            }
        }
        for (side, (direction, target)) in alone.iter().zip(directions[held..].iter().zip(targets))
        {
            if angle_between(*direction, target) <= tolerance {
                continue;
            }
            let rotation = Rotation::between(*direction, target);
            for moved in &side.atoms {
                let point = center + rotation.apply(at(self, moves, *moved) - center);
                moves.insert(*moved, point);
            }
            settlement.turned.extend_from_slice(&side.atoms);
        }
        settlement.fit = Some(FitOrder { order, held });
        Ok(settlement)
    }

    /// Turns the smaller side of an atom with two other neighbors to the
    /// angle of its shape, in `moves`, unless `hold`; returns the side's
    /// atoms and whether the angle is off but in a ring.
    fn settle_angle(
        &self,
        plan: &AtomPlan,
        hold: bool,
        moves: &mut Moves,
    ) -> Result<AngleSettlement, PlacementError> {
        let &[first, second] = plan.others.as_slice() else {
            return Ok(AngleSettlement::default());
        };
        let ideal = match plan.shape {
            Some(AtomShape::Linear) => 180.0_f64,
            Some(AtomShape::TrigonalPlanar) => 120.0,
            Some(AtomShape::Tetrahedral) => TETRAHEDRAL,
            _ => return Ok(AngleSettlement::default()),
        };
        let center = at(self, moves, plan.atom);
        let (Some(towards_first), Some(towards_second)) = (
            unit(at(self, moves, first) - center),
            unit(at(self, moves, second) - center),
        ) else {
            return Ok(AngleSettlement::default());
        };
        let angle = angle_between(towards_first, towards_second);
        if (angle - ideal).abs() <= ANGLE_TOLERANCE {
            return Ok(AngleSettlement::default());
        }
        let Some((side, atoms)) = self.smaller_side([(plan.atom, first), (plan.atom, second)])?
        else {
            return Ok(AngleSettlement {
                in_ring: true,
                ..AngleSettlement::default()
            });
        };
        if hold {
            return Ok(AngleSettlement::default());
        }
        let (turning, fixed) = if side == 0 {
            (towards_first, towards_second)
        } else {
            (towards_second, towards_first)
        };
        let plane =
            unit(turning - fixed * turning.dot(fixed)).unwrap_or_else(|| perpendicular(fixed));
        let (sin, cos) = ideal.to_radians().sin_cos();
        let rotation = Rotation::between(turning, fixed * cos + plane * sin);
        for atom in &atoms {
            let point = center + rotation.apply(at(self, moves, *atom) - center);
            moves.insert(*atom, point);
        }
        Ok(AngleSettlement {
            turned: atoms,
            ..AngleSettlement::default()
        })
    }

    /// Where the hydrogens of the atom of `plan` go: the free sites of its
    /// shape from its other neighbors and lone pairs, kept hydrogens on the
    /// sites nearest them. No hydrogen comes nearer another neighbor than
    /// the shape's smallest angle less the tolerance, unless a ring or
    /// `hold` holds the atom's angles.
    fn hydrogen_plan(
        &self,
        plan: &AtomPlan,
        settlement: &AngleSettlement,
        hold: bool,
        moves: &Moves,
        centers: &BTreeSet<EditAtomId>,
        placed: &BTreeMap<EditAtomId, Vec<Point3>>,
    ) -> Result<HydrogenPlan, PlacementError> {
        let atom = plan.atom;
        let Some(shape) = plan.shape.filter(|_| plan.target > 0) else {
            return Ok(HydrogenPlan {
                removed: plan.hydrogens.clone(),
                ..HydrogenPlan::default()
            });
        };
        let center = at(self, moves, atom);
        let neighbors = plan
            .others
            .iter()
            .map(|other| at(self, moves, *other))
            .collect::<Vec<_>>();
        // Up to four domains, lone pairs and bonds take alike sites, so kept
        // hydrogens choose among all free sites and a pyramid keeps its
        // face; the lone pairs of a hypervalent atom keep their own sites,
        // as do those of a shape fitted whole.
        let alike = shape.domains() <= 4 && settlement.fit.is_none();
        let mut lone_pairs = Vec::new();
        let mut sites = match &settlement.fit {
            Some(fit) => {
                let directions = fit
                    .order
                    .iter()
                    .map(|index| unit(neighbors[*index] - center))
                    .collect::<Option<Vec<_>>>()
                    .ok_or(PlacementError::DegenerateGeometry { atom })?;
                let fit = fit_shape(shape, plan.lone_pairs, &directions, fit.held)
                    .map_err(|_| PlacementError::DegenerateGeometry { atom })?;
                lone_pairs.clone_from(&fit.lone_pairs);
                fit.free()
            }
            None => {
                // With no other neighbor, the first hydrogen orients the shape.
                let reference = match plan.others.as_slice() {
                    [neighbor] => {
                        self.settled_reference(*neighbor, atom, moves, centers, placed)?
                    }
                    _ => None,
                };
                let anchor = match neighbors.as_slice() {
                    [] => plan
                        .hydrogens
                        .first()
                        .and_then(|hydrogen| unit(at(self, moves, *hydrogen) - center)),
                    _ => None,
                };
                let mut frame = neighbors.clone();
                let mut sites = Vec::new();
                if let Some(direction) = anchor {
                    sites.push(direction);
                    frame.push(center + direction);
                }
                sites.extend(
                    free_sites(SiteQuery {
                        center,
                        neighbors: &frame,
                        reference: reference.filter(|_| anchor.is_none()),
                        shape,
                        lone_pairs: if alike { 0 } else { plan.lone_pairs },
                    })
                    .map_err(|_| PlacementError::DegenerateGeometry { atom })?,
                );
                sites
            }
        };
        if sites.len() < plan.target {
            return Err(PlacementError::NoFreePosition { atom });
        }
        if !alike {
            sites.truncate(plan.target);
        }

        let mut result = self.assign_hydrogens(plan, center, &sites, moves);

        // Held neighbors off their sites can leave a site too near one;
        // the hydrogens then go where they are clearest.
        let least = smallest_angle(shape) - ANGLE_TOLERANCE - 1.0e-6;
        let directions = neighbors
            .iter()
            .map(|neighbor| unit(*neighbor - center))
            .collect::<Option<Vec<_>>>()
            .ok_or(PlacementError::DegenerateGeometry { atom })?;
        let toward = |points: &[Point3]| {
            points
                .iter()
                .filter_map(|point| unit(*point - center))
                .collect::<Vec<_>>()
        };
        let placed = toward(&result.points);
        let mut best = (clearance(&directions, &placed), None);
        if best.0 < least {
            // The lone pairs move with the hydrogens and keep their room:
            // those of the fit, or the alike sites no hydrogen took.
            if alike {
                lone_pairs = sites
                    .iter()
                    .copied()
                    .filter(|site| placed.iter().all(|other| site.dot(*other) < 1.0 - 1.0e-9))
                    .collect();
            }
            let mut start = placed.clone();
            start.extend(&lone_pairs);
            let mut clearest = clearest_sites(&directions, &start);
            clearest.truncate(placed.len());
            let found = clearance(&directions, &clearest);
            if found > best.0 {
                best = (found, Some(clearest));
            }
            // Past what the lone pairs leave, the clearest of the hydrogens
            // alone.
            if best.0 < least && !lone_pairs.is_empty() {
                let clearest = clearest_sites(&directions, &placed);
                let found = clearance(&directions, &clearest);
                if found > best.0 {
                    best = (found, Some(clearest));
                }
            }
            if !settlement.in_ring && !hold && best.0 < least {
                return Err(PlacementError::NoFreePosition { atom });
            }
        }
        let used = match best {
            (_, Some(clearest)) => {
                result = self.assign_hydrogens(plan, center, &clearest, moves);
                clearest
            }
            (_, None) => sites,
        };
        // Hydrogens beside neighbors drawn flat take the side the stored
        // configuration requires.
        if let Some(stored) = &plan.center {
            if self.settled_contradicts(stored, center, moves, &result) {
                let normal = neighbor_plane(center, &neighbors)
                    .ok_or(PlacementError::StereoPlacement { atom })?;
                let mirrored = used
                    .iter()
                    .map(|site| reflect(*site, normal))
                    .collect::<Vec<_>>();
                result = self.assign_hydrogens(plan, center, &mirrored, moves);
                if self.settled_contradicts(stored, center, moves, &result) {
                    return Err(PlacementError::StereoPlacement { atom });
                }
            }
        }
        Ok(result)
    }

    /// Whether the hydrogens of `result`, with the other atoms where `moves`
    /// leaves them, contradict `stored` at `center`.
    fn settled_contradicts(
        &self,
        stored: &StoredCenter,
        center: Point3,
        moves: &Moves,
        result: &HydrogenPlan,
    ) -> bool {
        let kept = result.kept.iter().copied().collect::<BTreeMap<_, _>>();
        contradicts(
            stored,
            center,
            |atom| {
                kept.get(&atom)
                    .copied()
                    .unwrap_or_else(|| at(self, moves, atom))
            },
            result.new.first().copied(),
        )
    }

    /// The hydrogens of the atom of `plan` on `sites`, unit directions from
    /// `center`: kept hydrogens on the sites nearest them, best matches
    /// first, as many as the atom takes, and the rest deleted; new
    /// hydrogens on the sites left, in order of preference, and lone pairs
    /// on any beyond them.
    fn assign_hydrogens(
        &self,
        plan: &AtomPlan,
        center: Point3,
        sites: &[Vector3],
        moves: &Moves,
    ) -> HydrogenPlan {
        let mut pairs = Vec::with_capacity(plan.hydrogens.len() * sites.len());
        for (index, hydrogen) in plan.hydrogens.iter().enumerate() {
            let toward = unit(at(self, moves, *hydrogen) - center);
            for (site_index, site) in sites.iter().enumerate() {
                let alignment = toward.map_or(-2.0, |toward| toward.dot(*site));
                pairs.push((alignment, index, site_index));
            }
        }
        pairs.sort_by(|a, b| b.0.total_cmp(&a.0).then((a.1, a.2).cmp(&(b.1, b.2))));
        let mut hydrogen_site = vec![None; plan.hydrogens.len()];
        let mut site_taken = vec![false; sites.len()];
        let mut kept = 0;
        for (_, index, site_index) in pairs {
            if kept == plan.target {
                break;
            }
            if hydrogen_site[index].is_none() && !site_taken[site_index] {
                hydrogen_site[index] = Some(site_index);
                site_taken[site_index] = true;
                kept += 1;
            }
        }
        let point = |site: usize| center + sites[site] * plan.length;
        let mut result = HydrogenPlan::default();
        for (hydrogen, site) in plan.hydrogens.iter().zip(hydrogen_site) {
            match site {
                Some(site) => result.kept.push((*hydrogen, point(site))),
                None => result.removed.push(*hydrogen),
            }
        }
        let fresh = (0..sites.len())
            .filter(|site| !site_taken[*site])
            .take(plan.target - kept)
            .collect::<Vec<_>>();
        result.new = fresh.iter().map(|site| point(*site)).collect();
        result.points = (0..sites.len())
            .filter(|site| site_taken[*site] || fresh.contains(site))
            .map(point)
            .collect();
        result
    }

    /// The substituent of `neighbor` other than `atom` that the hydrogens of
    /// `atom` stagger against: a heavy atom with the most heavy neighbors,
    /// else a hydrogen where it settles or already is; `None` when a settled
    /// neighbor's hydrogens are not placed yet.
    fn settled_reference(
        &self,
        neighbor: EditAtomId,
        atom: EditAtomId,
        moves: &Moves,
        centers: &BTreeSet<EditAtomId>,
        placed: &BTreeMap<EditAtomId, Vec<Point3>>,
    ) -> Result<Option<Point3>, PlacementError> {
        let mut best: Option<(usize, EditAtomId)> = None;
        let mut hydrogen = None;
        for candidate in self.topology.neighbors(neighbor)?.collect::<Vec<_>>() {
            if candidate == atom {
                continue;
            }
            if self.element(candidate) == Element::H {
                hydrogen = hydrogen.or(Some(candidate));
                continue;
            }
            let rank = self
                .topology
                .neighbors(candidate)?
                .filter(|other| self.element(*other) != Element::H)
                .count();
            if best.is_none_or(|(score, _)| rank > score) {
                best = Some((rank, candidate));
            }
        }
        if let Some((_, heavy)) = best {
            return Ok(Some(at(self, moves, heavy)));
        }
        if centers.contains(&neighbor) {
            return Ok(placed
                .get(&neighbor)
                .and_then(|points| points.first().copied()));
        }
        Ok(hydrogen.map(|hydrogen| at(self, moves, hydrogen)))
    }

    /// The sides beyond the `others` neighbors of `center`, ordered by their
    /// first neighbor, and the index of the largest by atoms, the first on a
    /// tie. Neighbors whose sides meet share one. The search stops once at
    /// most one side is incomplete and it is larger than every other.
    fn neighbor_sides(
        &self,
        center: EditAtomId,
        others: &[EditAtomId],
    ) -> Result<(Vec<Side>, usize), PlacementError> {
        let mut sides = others
            .iter()
            .enumerate()
            .map(|(index, other)| {
                Some(Side {
                    neighbors: vec![index],
                    atoms: vec![*other],
                    queue: VecDeque::from([*other]),
                })
            })
            .collect::<Vec<_>>();
        let mut owner = others
            .iter()
            .enumerate()
            .map(|(index, other)| (*other, index))
            .collect::<BTreeMap<_, _>>();
        // Sides that met grow faster than one, so the search goes on until
        // a single incomplete side is larger than every complete one.
        let searching = |sides: &[Option<Side>]| {
            let mut open = sides.iter().flatten().filter(|side| !side.queue.is_empty());
            let complete = sides
                .iter()
                .flatten()
                .filter(|side| side.queue.is_empty())
                .map(|side| side.atoms.len())
                .max()
                .unwrap_or(0);
            match (open.next(), open.next()) {
                (None, _) => false,
                (Some(side), None) => side.atoms.len() <= complete,
                (Some(_), Some(_)) => true,
            }
        };
        while searching(&sides) {
            for index in 0..sides.len() {
                let Some(current) = sides[index]
                    .as_mut()
                    .and_then(|side| side.queue.pop_front())
                else {
                    continue;
                };
                for next in self.topology.neighbors(current)? {
                    if next == center {
                        continue;
                    }
                    match owner.get(&next).copied() {
                        None => {
                            owner.insert(next, index);
                            let side = sides[index].as_mut().expect("a searching side is live");
                            side.atoms.push(next);
                            side.queue.push_back(next);
                        }
                        Some(other) if other == index => {}
                        Some(other) => {
                            let met = sides[other].take().expect("an owning side is live");
                            for atom in &met.atoms {
                                owner.insert(*atom, index);
                            }
                            let side = sides[index].as_mut().expect("a searching side is live");
                            side.neighbors.extend(met.neighbors);
                            side.neighbors.sort_unstable();
                            side.atoms.extend(met.atoms);
                            side.queue.extend(met.queue);
                        }
                    }
                }
            }
        }
        let mut sides = sides.into_iter().flatten().collect::<Vec<_>>();
        sides.sort_by_key(|side| side.neighbors[0]);
        let largest = match sides.iter().position(|side| !side.queue.is_empty()) {
            Some(open) => open,
            None => {
                let mut largest = 0;
                for (index, side) in sides.iter().enumerate() {
                    if side.atoms.len() > sides[largest].atoms.len() {
                        largest = index;
                    }
                }
                largest
            }
        };
        Ok((sides, largest))
    }

    /// Of the sides beyond each `(near, far)` pair, the atoms reached from
    /// `far` without crossing its bond to `near`, the one with fewer atoms
    /// that does not reach `near`, with its index; the first on a tie.
    /// `None` when both reach `near`, both bonds lying in a ring. The search
    /// stops when the smaller side is complete.
    fn smaller_side(
        &self,
        pairs: [(EditAtomId, EditAtomId); 2],
    ) -> Result<Option<(usize, Vec<EditAtomId>)>, PlacementError> {
        struct Walk {
            near: EditAtomId,
            far: EditAtomId,
            seen: BTreeSet<EditAtomId>,
            atoms: Vec<EditAtomId>,
            queue: VecDeque<EditAtomId>,
            in_ring: bool,
        }
        let mut walks = pairs.map(|(near, far)| Walk {
            near,
            far,
            seen: BTreeSet::from([far]),
            atoms: vec![far],
            queue: VecDeque::from([far]),
            in_ring: false,
        });
        loop {
            for (index, walk) in walks.iter_mut().enumerate() {
                if walk.in_ring {
                    continue;
                }
                let Some(current) = walk.queue.pop_front() else {
                    return Ok(Some((index, std::mem::take(&mut walk.atoms))));
                };
                for next in self.topology.neighbors(current)? {
                    if current == walk.far && next == walk.near {
                        continue;
                    }
                    if next == walk.near {
                        walk.in_ring = true;
                        break;
                    }
                    if walk.seen.insert(next) {
                        walk.atoms.push(next);
                        walk.queue.push_back(next);
                    }
                }
            }
            if walks.iter().all(|walk| walk.in_ring) {
                return Ok(None);
            }
        }
    }

    /// Writes the planned positions of the live atoms that move.
    fn apply_moves(&mut self, moves: Moves) {
        for (atom, point) in moves {
            if self.topology.atom(atom).is_some()
                && (self.point(atom) - point).norm() > MOVE_TOLERANCE
            {
                self.place_row(atom, point);
            }
        }
    }
}

/// The planned position of `atom`, or its draft position.
fn at(editor: &StructureEditor, moves: &Moves, atom: EditAtomId) -> Point3 {
    moves
        .get(&atom)
        .copied()
        .unwrap_or_else(|| editor.point(atom))
}

/// The angle between two vectors, in degrees.
fn angle_between(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).norm().atan2(a.dot(b)).to_degrees()
}

#[cfg(test)]
mod tests;
