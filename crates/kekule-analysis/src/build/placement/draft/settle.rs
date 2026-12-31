//! Settling atoms and bonds of a structure draft after a chemistry edit:
//! builder hydrogen counts at ideal positions, the angles between an atom's
//! neighbors, and ideal bond lengths.
use super::stereo::{configuration, contradicts, neighbor_plane, reflect};
use super::{bond_length, draft_error, DomainChange, Placement};
use crate::build::placement::valences::about_atom;
use crate::build::placement::{
    builder_charges, builder_hydrogen_count, clearance, clearest_sites, fit_shape, free_sites,
    models_lone_pairs, perpendicular, smallest_angle, unit, AtomShape, NameAllocator, Rotation,
    SettledAtom, SettledAtomsReport, SettledBond, SettledBondsReport, SiteQuery,
};
use crate::build::placement::{
    degenerate_neighbors, invalid_valence, no_free_position, stereo_placement, unsupported_geometry,
};
use crate::diagnostics::AnalysisError;
use kekule_core::math::{Point3, Vector3};
use kekule_core::molecule::valence_model::rdkit_hydrogens_at_valence;
use kekule_core::molecule::{BondOrder, Element};
use kekule_core::topology::StoredCenter;
use kekule_core::topology::{AtomIndex, BondIndex};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

#[cfg(doc)]
use crate::diagnostics::AnalysisErrorKind;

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
    atom: AtomIndex,
    /// Neighbors other than its hydrogens, in neighbor order.
    others: Vec<AtomIndex>,
    /// Its hydrogens: explicit hydrogens singly bonded to it alone.
    hydrogens: Vec<AtomIndex>,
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
    turned: Vec<AtomIndex>,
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
    atoms: Vec<AtomIndex>,
    /// Atoms whose neighbors are not searched yet; empty once complete.
    queue: VecDeque<AtomIndex>,
}

/// Where one atom's hydrogens go.
#[derive(Debug, Default)]
struct HydrogenPlan {
    /// Kept hydrogens and their new positions.
    kept: Vec<(AtomIndex, Point3)>,
    removed: Vec<AtomIndex>,
    /// Positions of the new hydrogens.
    new: Vec<Point3>,
    /// Every hydrogen's position, in order of the atom's sites.
    points: Vec<Point3>,
}

/// Planned positions over the draft's.
type Moves = BTreeMap<AtomIndex, Point3>;

impl Placement<'_> {
    /// Settles each distinct atom in `atoms` after an edit changed its
    /// element, charge, or bonds, as a builder does:
    ///
    /// - It takes its builder hydrogen count from its element, charge, and
    ///   the bond orders to its other neighbors
    ///   ([`builder_hydrogen_count`](crate::build::placement::builder_hydrogen_count)),
    ///   not from the hydrogens it has: methane charged +1 loses one.
    ///   Hydrogens are added or deleted to reach it, those that stay keep
    ///   their identity, and none stays implicit. Outside the builder's
    ///   states the valence model gives the count from the same bonds.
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
    ///   site turns onto it with its side. Neighbors whose sides lie in a
    ///   ring with it stay, and when one is off its site the entry reports
    ///   it; the other neighbors then turn to within 1° of the directions
    ///   clearest of the held ones, of each other, and of the hydrogens and
    ///   lone pairs.
    /// - All its hydrogens move to the free sites of its shape
    ///   ([`placement`](crate::build::placement)), at the element pair's
    ///   bond length, from its other neighbors and lone pairs alone.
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
    /// Nothing changes on error: [`AnalysisErrorKind::Edit`] for an invalid
    /// handle, [`AnalysisErrorKind::ExcessBuilderValence`] for a charge or valence
    /// outside the builder's states, [`AnalysisErrorKind::InvalidValence`] for
    /// an atom outside them over its valence,
    /// [`AnalysisErrorKind::UnsupportedGeometry`] for more than six domains,
    /// [`AnalysisErrorKind::DegenerateNeighbors`] when a neighbor coincides with
    /// the atom, [`AnalysisErrorKind::NoFreePosition`] when its shape has fewer
    /// free sites than hydrogens or, with no ring holding its angles, a
    /// hydrogen would come nearer a neighbor than that,
    /// [`AnalysisErrorKind::StereoHydrogen`] when its stereo names an
    /// implicit hydrogen that does not become exactly one new atom,
    /// [`AnalysisErrorKind::StereoPlacement`] when its hydrogens cannot realize
    /// its stored configuration, and [`AnalysisErrorKind::UnknownBondLength`].
    /// Stereo that the settled counts leave without a stereo focus is pruned
    /// and listed in [`TopologyEditor::pruned_stereo`](kekule_core::topology::TopologyEditor::pruned_stereo).
    pub fn settle_atoms(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<SettledAtomsReport, AnalysisError> {
        self.settle_atoms_holding(atoms, false)
    }

    /// Settles each distinct atom in `atoms` as [`Self::settle_atoms`] does,
    /// but only its hydrogens are added, deleted, or placed; its other
    /// neighbors stay, at whatever angles. A stored configuration is
    /// realized through its hydrogens alone; neighbors drawn flat stay flat.
    /// The hydrogens take the free sites of its shape from those neighbors,
    /// or, where a site would come nearer a neighbor than the shape's
    /// smallest angle less 5°, the directions clearest of them, as beside
    /// neighbors a ring holds. Suits bonds made where atoms stand, as when
    /// joining two molecules in place. The report's
    /// [`turned_atoms`](crate::build::placement::SettledAtom::turned_atoms)
    /// are empty, and its
    /// [`angle_in_ring`](crate::build::placement::SettledAtom::angle_in_ring)
    /// still reports angles a ring holds off its shape's.
    ///
    /// # Errors
    ///
    /// As [`Self::settle_atoms`], except that
    /// [`AnalysisErrorKind::NoFreePosition`] comes only when the shape has
    /// fewer free sites than hydrogens.
    pub fn settle_atoms_in_place(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<SettledAtomsReport, AnalysisError> {
        self.settle_atoms_holding(atoms, true)
    }

    /// [`Self::settle_atoms`], or with `hold` [`Self::settle_atoms_in_place`].
    fn settle_atoms_holding(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
        hold: bool,
    ) -> Result<SettledAtomsReport, AnalysisError> {
        let mut seen = BTreeSet::new();
        let mut plans = Vec::new();
        for atom in atoms {
            if !seen.insert(atom) {
                continue;
            }
            self.topology
                .require_atom(atom)
                .map_err(AnalysisError::edit)?;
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
        self.topology
            .check_room(total, total)
            .map_err(AnalysisError::edit)?;
        let mut names = NameAllocator::new(self.components);
        let mut report = Vec::with_capacity(plans.len());
        for ((plan, hydrogen_plan), settlement) in plans.iter().zip(&hydrogens).zip(angles) {
            let atom = plan.atom;
            let declared = self
                .topology
                .materializable_hydrogens(atom)
                .map_err(AnalysisError::edit)?
                .0
                > 0
                || self.topology.owes_hydrogens(atom);
            let mut added = Vec::new();
            if declared || !hydrogen_plan.removed.is_empty() || !hydrogen_plan.new.is_empty() {
                added = self
                    .topology
                    .settle_hydrogens(atom, &hydrogen_plan.removed, hydrogen_plan.new.len())
                    .map_err(AnalysisError::edit)?;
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
                added_hydrogens: added,
                removed_hydrogens: hydrogen_plan.removed.clone(),
                moved_hydrogens: moved,
                turned_atoms: settlement.turned,
                angle_in_ring: settlement.in_ring,
            });
        }
        // A side may hold hydrogens that a later atom deleted.
        for entry in &mut report {
            entry
                .turned_atoms
                .retain(|turned| self.topology.atom(*turned).is_some());
        }
        self.apply_moves(moves);
        self.topology.trade_stereo_carriers();
        Ok(SettledAtomsReport { atoms: report })
    }

    /// Gives each distinct bond in `bonds` the ideal length for its elements
    /// and order
    /// ([`ideal_bond_length`](crate::build::placement::ideal_bond_length))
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
    /// Nothing changes on error: [`AnalysisErrorKind::Edit`] for an invalid
    /// handle, [`AnalysisErrorKind::UnknownBondLength`], and
    /// [`AnalysisErrorKind::DegenerateNeighbors`] when the bond's atoms coincide.
    pub fn settle_bonds(
        &mut self,
        bonds: impl IntoIterator<Item = BondIndex>,
    ) -> Result<SettledBondsReport, AnalysisError> {
        let mut seen = BTreeSet::new();
        let mut moves = Moves::new();
        let mut report = Vec::new();
        for bond in bonds {
            if !seen.insert(bond) {
                continue;
            }
            let value = self
                .topology
                .require_bond(bond)
                .map_err(AnalysisError::edit)?;
            let (a, b) = (value.a(), value.b());
            let ideal = bond_length(self.element(a), self.element(b), value.order())?;
            let along = at(self, &moves, b) - at(self, &moves, a);
            let direction = unit(along).ok_or_else(|| degenerate_neighbors(a))?;
            let shift = ideal - along.norm();
            let mut settled = SettledBond {
                bond,
                moved_atoms: Vec::new(),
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
                        settled.moved_atoms = atoms;
                    }
                }
            }
            report.push(settled);
        }
        self.apply_moves(moves);
        Ok(SettledBondsReport { bonds: report })
    }

    /// Whether `atom` is a hydrogen of its one neighbor.
    fn is_hydrogen_of_neighbor(&self, atom: AtomIndex) -> Result<bool, AnalysisError> {
        let neighbors = self
            .topology
            .require_neighbors(atom)
            .map_err(AnalysisError::edit)?
            .collect::<Vec<_>>();
        match neighbors.as_slice() {
            [neighbor] => self.is_replaceable_hydrogen(*neighbor, atom),
            _ => Ok(false),
        }
    }

    /// Perceives how `atom` settles: its hydrogens and other neighbors, its
    /// builder hydrogen count, and its shape with that count.
    fn atom_plan(&self, atom: AtomIndex) -> Result<AtomPlan, AnalysisError> {
        let value = self
            .topology
            .require_atom(atom)
            .map_err(AnalysisError::edit)?
            .clone();
        let mut others = Vec::new();
        let mut hydrogens = Vec::new();
        let mut valence = 0;
        for bond in self
            .topology
            .require_incident_bonds(atom)
            .map_err(AnalysisError::edit)?
            .map(|(bond, _)| bond)
            .collect::<Vec<_>>()
        {
            let bond = self
                .topology
                .require_bond(bond)
                .map_err(AnalysisError::edit)?;
            let other = if bond.a() == atom { bond.b() } else { bond.a() };
            if self.is_replaceable_hydrogen(atom, other)? {
                hydrogens.push(other);
            } else {
                others.push(other);
                valence += usize::from(bond.order().valence());
            }
        }
        let radical = value
            .radical()
            .map_or(0, |radical| usize::from(radical.electron_count()));
        let target = if builder_charges(value.element()).is_some() {
            builder_hydrogen_count(value.element(), value.formal_charge(), valence + radical)
                .map_err(|error| about_atom(error, atom))?
        } else {
            usize::from(
                rdkit_hydrogens_at_valence(&value, valence, !others.is_empty())
                    .ok_or_else(|| invalid_valence(atom))?,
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
                    .ok_or_else(|| unsupported_geometry(atom, domains))?,
            ),
        };
        let length = match target {
            0 => 0.0,
            _ => bond_length(value.element(), Element::H, BondOrder::Single)?,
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
    ) -> Result<AngleSettlement, AnalysisError> {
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
                    .map_err(|_| degenerate_neighbors(atom))?;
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
            .map_err(|_| degenerate_neighbors(atom))?;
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
    ) -> Result<AngleSettlement, AnalysisError> {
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
        centers: &BTreeSet<AtomIndex>,
        placed: &BTreeMap<AtomIndex, Vec<Point3>>,
    ) -> Result<HydrogenPlan, AnalysisError> {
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
                    .ok_or_else(|| degenerate_neighbors(atom))?;
                let fit = fit_shape(shape, plan.lone_pairs, &directions, fit.held)
                    .map_err(|_| degenerate_neighbors(atom))?;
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
                    .map_err(|_| degenerate_neighbors(atom))?,
                );
                sites
            }
        };
        if sites.len() < plan.target {
            return Err(no_free_position(atom));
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
            .ok_or_else(|| degenerate_neighbors(atom))?;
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
                return Err(no_free_position(atom));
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
                let normal =
                    neighbor_plane(center, &neighbors).ok_or_else(|| stereo_placement(atom))?;
                let mirrored = used
                    .iter()
                    .map(|site| reflect(*site, normal))
                    .collect::<Vec<_>>();
                result = self.assign_hydrogens(plan, center, &mirrored, moves);
                if self.settled_contradicts(stored, center, moves, &result) {
                    return Err(stereo_placement(atom));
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
        neighbor: AtomIndex,
        atom: AtomIndex,
        moves: &Moves,
        centers: &BTreeSet<AtomIndex>,
        placed: &BTreeMap<AtomIndex, Vec<Point3>>,
    ) -> Result<Option<Point3>, AnalysisError> {
        let mut best: Option<(usize, AtomIndex)> = None;
        let mut hydrogen = None;
        for candidate in self
            .topology
            .require_neighbors(neighbor)
            .map_err(AnalysisError::edit)?
            .collect::<Vec<_>>()
        {
            if candidate == atom {
                continue;
            }
            if self.element(candidate) == Element::H {
                hydrogen = hydrogen.or(Some(candidate));
                continue;
            }
            let rank = self
                .topology
                .require_neighbors(candidate)
                .map_err(AnalysisError::edit)?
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
        center: AtomIndex,
        others: &[AtomIndex],
    ) -> Result<(Vec<Side>, usize), AnalysisError> {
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
                for next in self
                    .topology
                    .require_neighbors(current)
                    .map_err(AnalysisError::edit)?
                {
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
        pairs: [(AtomIndex, AtomIndex); 2],
    ) -> Result<Option<(usize, Vec<AtomIndex>)>, AnalysisError> {
        struct Walk {
            near: AtomIndex,
            far: AtomIndex,
            seen: BTreeSet<AtomIndex>,
            atoms: Vec<AtomIndex>,
            queue: VecDeque<AtomIndex>,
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
                for next in self
                    .topology
                    .require_neighbors(current)
                    .map_err(AnalysisError::edit)?
                {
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
fn at(editor: &Placement<'_>, moves: &Moves, atom: AtomIndex) -> Point3 {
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
