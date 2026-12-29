//! Builder placement on a topology draft and its positions; see
//! [`crate::build::placement`].
use crate::algorithms::{
    AddHydrogensOptions, AddHydrogensReport, AddHydrogensScope, AddedHydrogen, AddedHydrogenOrigin,
    RemoveHydrogensReport, RetainedHydrogenReason,
};
use crate::build::placement::{
    builder_max_valence, fragment_names, free_sites, ideal_bond_length, perceive_domains,
    residue_names, unit, AtomDomains, AtomShape, AttachedAtom, AttachedFragment, AttachmentSite,
    DomainInput, Fragment, NameAllocator, PlacedFragment, PlacementError, Rotation, SiteQuery,
};
use crate::ccd::{ComponentLibrary, TemplateSources};
use crate::diagnostics::{Countable, LengthMismatch, LimitExceeded, Resource};
use crate::fixed_u32_id::FixedId;
use crate::math::{Point3, Vector3};
use crate::molecule::valence_model::rdkit_hydrogens_at_valence;
use crate::molecule::{Atom, BondOrder, Element, StereoCarrier};
use crate::structure::{DenseArrayError, GeometryProperties, Structure, StructureError};
use crate::topology::editor::placement::DraftHydrogenError;
use crate::topology::{
    AtomIndex, BondIndex, EditMap, ResidueIndex, Topology, TopologyEditError, TopologyEditor,
};
use crate::units::Length;
use std::collections::{BTreeMap, BTreeSet};

mod fusion;
mod inversion;
mod settle;
mod stereo;

/// The residue a new molecule's atoms join.
const NEW_RESIDUE: &str = "UNL";

/// Builder placement over a topology draft and the positions of its atoms,
/// in nm, indexed by draft atom index: the operations of
/// [`crate::build::placement`] edit the draft and give every atom they add
/// a position, and move existing atoms only where they say so and report
/// it. Positions of deleted atoms are left in place and mean nothing.
///
/// [`finish`] publishes the draft and builds the edited structure's
/// geometry from the positions.
#[derive(Debug)]
pub struct Placement<'a> {
    topology: &'a mut TopologyEditor,
    positions: &'a mut Vec<Point3>,
    components: Option<&'a ComponentLibrary>,
    annotations: Option<&'a GeometryProperties>,
}

impl<'a> Placement<'a> {
    /// Placement over `topology` and `positions`, one finite point per draft
    /// atom slot (deleted slots included), in nm.
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] when the positions do not number the draft's
    /// atom slots or one is not finite.
    pub fn new(
        topology: &'a mut TopologyEditor,
        positions: &'a mut Vec<Point3>,
    ) -> Result<Self, PlacementError> {
        let slots = topology.graph().atom_slot_count();
        if positions.len() != slots {
            return Err(
                StructureError::from(DenseArrayError::CountMismatch(LengthMismatch::new(
                    Countable::Position,
                    slots,
                    positions.len(),
                )))
                .into(),
            );
        }
        if let Some(index) = positions.iter().position(|point| !point.is_finite()) {
            return Err(StructureError::from(DenseArrayError::NonFinite { index }).into());
        }
        Ok(Self {
            topology,
            positions,
            components: None,
            annotations: None,
        })
    }

    /// Names new atoms from the templates of `components` before the
    /// bundled ones; see the [module](crate::build::placement).
    #[must_use]
    pub fn with_components(mut self, components: &'a ComponentLibrary) -> Self {
        self.components = Some(components);
        self
    }

    /// Keeps, in [`Self::remove_hydrogens`], the hydrogens whose rows hold
    /// data in `properties`, the geometry properties of the structure the
    /// draft started from, as it keeps those with topology properties.
    #[must_use]
    pub fn with_geometry_properties(mut self, properties: &'a GeometryProperties) -> Self {
        self.annotations = Some(properties);
        self
    }

    /// The draft.
    pub fn topology(&self) -> &TopologyEditor {
        self.topology
    }

    /// The positions, in nm, by draft atom index.
    pub fn positions(&self) -> &[Point3] {
        self.positions
    }

    /// The position of a live draft atom, in nm.
    pub fn position(&self, atom: AtomIndex) -> Option<Point3> {
        self.topology.atom(atom)?;
        self.positions.get(atom.index()).copied()
    }

    /// The position of a live atom.
    fn point(&self, atom: AtomIndex) -> Point3 {
        self.position(atom).expect("live atoms have positions")
    }

    /// Sets the position of `atom`, growing the rows to the draft's slots.
    fn place_row(&mut self, atom: AtomIndex, point: Point3) {
        let slots = self.topology.graph().atom_slot_count();
        if self.positions.len() < slots {
            self.positions.resize(slots, Point3::origin());
        }
        self.positions[atom.index()] = point;
    }
}

/// Starts placement on `structure`: a draft of its topology and its
/// positions, in nm.
pub fn start(structure: &Structure) -> (TopologyEditor, Vec<Point3>) {
    (
        structure.topology().edit(),
        structure.positions().values().to_vec(),
    )
}

/// Publishes `topology`, a draft of `structure`'s topology, and gives the
/// edited structure the geometry of `structure` remapped
/// ([`Geometry::remap`](crate::structure::Geometry::remap)), with `positions` for every atom, added or
/// surviving. Returns it with the map from `structure`'s atoms.
///
/// # Errors
///
/// [`PlacementError::Edit`] when the draft does not publish, when
/// `positions` do not number its atom slots, or when the geometry does not
/// remap, as when it has velocities or forces and atoms were added.
pub fn finish(
    structure: &Structure,
    topology: TopologyEditor,
    positions: &[Point3],
) -> Result<(Structure, EditMap), PlacementError> {
    let slots = topology.graph().atom_slot_count();
    if positions.len() != slots {
        return Err(
            StructureError::from(DenseArrayError::CountMismatch(LengthMismatch::new(
                Countable::Position,
                slots,
                positions.len(),
            )))
            .into(),
        );
    }
    let (published, map) = topology.publish().map_err(StructureError::from)?;
    // Draft atoms in the order of the published topology's.
    let draft = map
        .inverse_atoms()
        .into_iter()
        .map(|atom| atom.expect("every published atom has a draft atom"))
        .collect::<Vec<_>>();
    let source = map.source_atom_count();
    let added = draft
        .iter()
        .filter(|atom| atom.index() >= source)
        .map(|atom| positions[atom.index()])
        .collect::<Vec<_>>();
    let mut edited = structure.edited(published, &map, &added)?;
    let points = draft
        .iter()
        .map(|atom| positions[atom.index()])
        .collect::<Vec<_>>();
    edited.geometry_mut().set_positions(&points)?;
    Ok((edited, map))
}

impl Placement<'_> {
    /// The ideal geometry of `atom` in the draft, from its element, formal
    /// charge, radical electrons, bond orders, neighbors, and implicit
    /// hydrogens; see [`placement`](crate::build::placement).
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] when `atom` names no live atom, and
    /// [`PlacementError::UnsupportedGeometry`] for more than six domains.
    pub fn atom_domains(&self, atom: AtomIndex) -> Result<AtomDomains, PlacementError> {
        let (domains, lone_pairs, neighbors, implicit) = self.domains(atom)?;
        let shape = match domains {
            0 => None,
            _ => Some(
                AtomShape::from_domains(domains)
                    .ok_or(PlacementError::UnsupportedGeometry { atom, domains })?,
            ),
        };
        Ok(AtomDomains {
            domains,
            shape,
            neighbors,
            implicit_hydrogens: implicit,
            lone_pairs,
        })
    }

    /// Unit directions from `atom` to where a new substituent bonded with
    /// `order` goes, in order of preference (anti to its neighbor's main
    /// substituent first). Domains are counted as they would be with the new
    /// bond: it takes the place of as many implicit hydrogens as its order
    /// has, and beyond them of a lone pair, so a sulfide's sulfur has a free
    /// position for a double-bonded oxygen. With a single bond on an atom
    /// with implicit hydrogens, these are the free sites of its
    /// [`AtomDomains`], those of its implicit hydrogens included. Explicit
    /// hydrogens keep their sites, and an atom has no free position when the
    /// new bond would take it past its largest valence: its largest
    /// [builder valence](crate::build::placement::builder_valences), or
    /// the valence model's outside the builder's states.
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] for an invalid handle,
    /// [`PlacementError::UnsupportedGeometry`] for more than six domains, and
    /// [`PlacementError::DegenerateGeometry`] when its neighbors coincide with
    /// it.
    pub fn free_directions(
        &self,
        atom: AtomIndex,
        order: BondOrder,
    ) -> Result<Vec<Vector3>, PlacementError> {
        let value = self.topology.require_atom(atom)?;
        let (implicit, _) = self.topology.materializable_hydrogens(atom)?;
        let units = usize::from(order.valence());
        let left = implicit - units.min(implicit);
        if units > implicit {
            let mut valence = left + units;
            for bond in self
                .topology
                .require_incident_bonds(atom)?
                .map(|(bond, _)| bond)
            {
                valence += usize::from(self.topology.require_bond(bond)?.order.valence());
            }
            if !has_valence_room(value, valence) {
                return Ok(Vec::new());
            }
        }
        let (domains, lone_pairs) = self.domains_with(
            atom,
            DomainChange {
                without: &[],
                substituents: 1 + left,
                valence: units + left,
                coordinate: usize::from(units == 0),
                multiple: units > 1,
            },
        )?;
        let shape = AtomShape::from_domains(domains)
            .ok_or(PlacementError::UnsupportedGeometry { atom, domains })?;
        let neighbors = self.topology.require_neighbors(atom)?.collect::<Vec<_>>();
        let points = neighbors
            .iter()
            .map(|neighbor| self.point(*neighbor))
            .collect::<Vec<_>>();
        let reference = match neighbors.as_slice() {
            [neighbor] => self.stagger_reference(*neighbor, atom)?,
            _ => None,
        };
        free_sites(SiteQuery {
            center: self.point(atom),
            neighbors: &points,
            reference,
            shape,
            lone_pairs,
        })
        .map_err(|_| PlacementError::DegenerateGeometry { atom })
    }

    /// Makes the implicit hydrogens of each distinct atom in `atoms` explicit,
    /// bonded at the ideal length along its free directions, as
    /// [`Topology::add_hydrogens`](crate::topology::Topology::add_hydrogens)
    /// does for a molecule. Inferred counts come from the valence model on
    /// the draft's current graph, so a bond order or charge changed earlier in
    /// the same draft counts; no perception is needed. A fixed count becomes
    /// zero. Represented stereo naming an implicit hydrogen names the new atom,
    /// which stands where the stored configuration puts it: at a center drawn
    /// flat, on the side the configuration requires. New hydrogens join their
    /// atom's residue under the next free names. The report lists the new
    /// hydrogens atom by atom, in request order, and each atom's in the order
    /// of its free sites.
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] for an invalid
    /// handle, [`PlacementError::InvalidValence`] for an atom over its valence,
    /// [`PlacementError::NoFreePosition`] when its sites cannot hold its
    /// hydrogens, [`PlacementError::StereoHydrogen`],
    /// [`PlacementError::StereoPlacement`],
    /// [`PlacementError::LimitExceeded`] beyond
    /// [`AddHydrogensOptions::max_added_hydrogens`], and the geometry errors
    /// of [`Self::free_directions`].
    pub fn add_hydrogens(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
        options: AddHydrogensOptions,
    ) -> Result<AddHydrogensReport, PlacementError> {
        let hydrogen = Element::from_atomic_number(1).expect("hydrogen is an element");
        let mut seen = BTreeSet::new();
        let mut plans = Vec::new();
        let mut total = 0usize;
        for atom in atoms {
            if !seen.insert(atom) {
                continue;
            }
            if self.topology.exceeds_valence(atom)? {
                return Err(PlacementError::InvalidValence { atom });
            }
            let (mut count, origin) = self.topology.materializable_hydrogens(atom)?;
            if origin == AddedHydrogenOrigin::Inferred
                && options.scope() == AddHydrogensScope::FixedOnly
            {
                count = 0;
            }
            self.topology
                .check_hydrogen_stereo(atom, count)
                .map_err(|error| draft_error(error, atom))?;
            let mut points = Vec::with_capacity(count);
            if count > 0 {
                let mut directions = self.free_directions(atom, BondOrder::Single)?;
                if directions.len() < count {
                    return Err(PlacementError::NoFreePosition { atom });
                }
                if count == 1 {
                    directions = self.realizing_directions(
                        atom,
                        directions,
                        StereoCarrier::ImplicitHydrogen,
                    )?;
                }
                let length = bond_length(self.element(atom), hydrogen, BondOrder::Single)?;
                let center = self.point(atom);
                points.extend(directions[..count].iter().map(|d| center + *d * length));
            }
            total = total.saturating_add(count);
            plans.push((atom, origin, points));
        }
        if total > options.max_added_hydrogens() {
            return Err(PlacementError::LimitExceeded(LimitExceeded::new(
                Resource::Hydrogens,
                options.max_added_hydrogens(),
                total,
            )));
        }
        let mut names = NameAllocator::new(self.components);
        let mut report = AddHydrogensReport {
            added: Vec::with_capacity(total),
        };
        for (atom, origin, points) in plans {
            let added = self
                .topology
                .materialize_hydrogens(atom, points.len(), origin)?;
            let hydrogens = added
                .iter()
                .map(|(hydrogen, _)| *hydrogen)
                .collect::<Vec<_>>();
            for (hydrogen, point) in hydrogens.iter().zip(points) {
                self.place_row(*hydrogen, point);
                self.join_residue_of(atom, *hydrogen, &mut names)?;
            }
            report
                .added
                .extend(hydrogens.into_iter().map(|hydrogen| AddedHydrogen {
                    hydrogen,
                    parent: atom,
                    origin,
                }));
        }
        Ok(report)
    }

    /// Collapses the ordinary explicit hydrogens bonded to each distinct atom
    /// in `atoms` into its implicit count, as
    /// [`Topology::remove_hydrogens`](crate::topology::Topology::remove_hydrogens)
    /// does: hydrogens with information a count cannot hold (isotopes, maps,
    /// charges, topology or structure atom properties, stereo roles that
    /// cannot become implicit) are kept and reported. The atom keeps inference
    /// when it reproduces the complete count and is fixed otherwise; no
    /// perception is needed. Collapse changes representation, not
    /// protonation: an atom over its valence keeps its total as a fixed
    /// count, and changing that count is a separate edit (delete the
    /// hydrogens and set the count, for example to inferred). The report
    /// lists removed and retained hydrogens atom by atom, in request order,
    /// and an adjustment for each atom that lost a hydrogen; a hydrogen asked
    /// for that collapsed into another atom asked for is reported only as
    /// removed.
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] for an invalid
    /// handle and [`PlacementError::HydrogenCountOverflow`].
    pub fn remove_hydrogens(
        &mut self,
        atoms: impl IntoIterator<Item = AtomIndex>,
    ) -> Result<RemoveHydrogensReport, PlacementError> {
        let atoms = atoms.into_iter().collect::<Vec<_>>();
        let annotations = self.annotations;
        let collapsed = self
            .topology
            .collapse_hydrogens(&atoms, |atom, bond| {
                // Draft indices of source atoms and bonds are their rows;
                // added ones have none.
                let annotations = annotations?;
                let has_data = |table: &crate::properties::RawPropertyTable, row: usize| {
                    table.row_has_data(row).unwrap_or(false)
                };
                if has_data(annotations.atoms().raw(), atom.index()) {
                    Some(RetainedHydrogenReason::AtomProperties)
                } else if has_data(annotations.bonds().raw(), bond.index()) {
                    Some(RetainedHydrogenReason::BondProperties)
                } else {
                    None
                }
            })
            .map_err(|error| match error {
                DraftHydrogenError::Topology(error) => error.into(),
                DraftHydrogenError::Stereo(atom) => PlacementError::StereoHydrogen { atom },
                DraftHydrogenError::Overflow(atom, count) => {
                    PlacementError::HydrogenCountOverflow { atom, count }
                }
            })?;
        Ok(collapsed)
    }

    /// Bonds a new atom to `parent` with `order`, at the ideal length for
    /// their elements and that order, at `site`: in place of one of the
    /// parent's explicit hydrogens, which is deleted, or at the parent's free
    /// position nearest a direction ([`Self::free_directions`] for `order`);
    /// a single bond that takes the implicit hydrogen of a stored
    /// stereocenter goes to a position that realizes its configuration, so
    /// at a center drawn flat it takes the side the configuration requires
    /// whatever the direction.
    /// A multiple bond in place of a hydrogen takes as many hydrogens as its
    /// order has: implicit ones first, then the explicit hydrogens nearest
    /// the replaced one, so an oxygen double-bonded to methane gives
    /// formaldehyde; what the parent lacks comes from its lone pairs, within
    /// its largest valence as for [`Self::free_directions`]. The new
    /// atom takes the replaced hydrogen's place in the parent's represented
    /// stereo, as a single bond takes an implicit hydrogen's; a fixed implicit
    /// count on the parent follows the bond as [`TopologyEditor::add_bond`] makes it
    /// follow. The atom joins the parent's residue under the next free name.
    /// Its own hydrogens are not added, and the parent's stay where they are;
    /// [`Self::settle_atoms`] gives both their builder count at ideal
    /// positions. Closing a ring is a plain [`TopologyEditor::add_bond`].
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] for an invalid
    /// handle, [`PlacementError::NotReplaceableHydrogen`],
    /// [`PlacementError::InvalidDirection`],
    /// [`PlacementError::NoFreePosition`],
    /// [`PlacementError::StereoPlacement`],
    /// [`PlacementError::UnknownBondLength`], and the geometry errors of
    /// [`Self::free_directions`].
    pub fn attach_atom(
        &mut self,
        parent: AtomIndex,
        atom: Atom,
        order: BondOrder,
        site: AttachmentSite,
    ) -> Result<AttachedAtom, PlacementError> {
        let parent_atom = self.topology.require_atom(parent)?.clone();
        let length = bond_length(parent_atom.element, atom.element, order)?;
        let center = self.point(parent);
        let (direction, replaced) = self.attachment_direction(parent, site, order)?;
        let (new, bond) = self.attach_first(parent, atom, order, &replaced)?;
        self.place_row(new, center + direction * length);
        let mut names = NameAllocator::new(self.components);
        self.join_residue_of(parent, new, &mut names)?;
        Ok(AttachedAtom {
            atom: new,
            bond,
            replaced,
        })
    }

    /// Adds `atom` at `position` (in nm) as a new molecule, with a
    /// chain and a residue `UNL` of its own; the atom is named by its element
    /// and `1` (`C1`). [`Self::add_hydrogens`] then completes it, so a carbon
    /// becomes methane. The chain's label is the first of `A`, `B`, …, `Z`,
    /// `AA`, … that no draft chain uses as a label or author identifier.
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] when the position is
    /// not a finite length or capacity is exhausted.
    pub fn place_atom(
        &mut self,
        atom: Atom,
        position: Point3,
    ) -> Result<AtomIndex, PlacementError> {
        let position = checked_point(position, self.topology.graph().atom_slot_count())?;
        let id = self.topology.add_atom(atom)?;
        self.place_row(id, position);
        let residue = self.new_residue()?;
        // No template names the atoms of a `UNL` residue.
        self.name_in(residue, id, &mut NameAllocator::new(None))?;
        Ok(id)
    }

    /// The next free name for an atom of `element` in `residue`, by the rule
    /// placement names new heavy atoms with: the element's uppercase symbol
    /// and one more than the largest number following it in a label or
    /// author atom name of the residue, skipping the names its component's
    /// template places (see [`crate::build::placement`]).
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] when `residue` names no live residue.
    pub fn next_atom_name(
        &self,
        residue: ResidueIndex,
        element: Element,
    ) -> Result<String, PlacementError> {
        self.require_residue(residue)?;
        let templates = TemplateSources::of_caller(self.components);
        Ok(residue_names(self.topology, residue, templates).numbered_name(element))
    }

    /// Renames `atom` by the placement rule for its current element, as after
    /// changing its element: its label and author atom names become
    /// [`Self::next_atom_name`] in its residue. Returns the new name, or
    /// `None` when the atom has no residue.
    ///
    /// # Errors
    ///
    /// [`PlacementError::Edit`] when `atom` names no live atom.
    pub fn rename_atom(&mut self, atom: AtomIndex) -> Result<Option<String>, PlacementError> {
        let element = self.element_checked(atom)?;
        let Some(residue) = self.topology.atom_residue(atom) else {
            return Ok(None);
        };
        let name = self.next_atom_name(residue, element)?;
        self.set_names(atom, &name)?;
        Ok(Some(name))
    }

    /// Attaches `fragment` to `parent` at `site`, bonding its attachment atom
    /// at the ideal length for their elements and the order of the fragment's
    /// bond to its leaving atom, which is left out with any branch beyond it.
    /// The fragment keeps its own ideal coordinates; its torsion about the new
    /// bond is, of a few staggered torsions, the one that keeps it clearest
    /// of the atoms around it: three 120° steps between tetrahedral ends,
    /// four 90° steps between trigonal ends (coplanar and perpendicular), and
    /// six 60° steps between a trigonal and a tetrahedral end (a substituent
    /// in the plane, or two straddling it) and on a linear parent, none on a
    /// linear fragment, starting with the fragment's main
    /// substituent anti to the parent's. When none keeps every atom 2 Å from
    /// the atoms around it, the clearest of 15° steps is taken instead. Sites, stereo, fixed counts, and names follow
    /// [`Self::attach_atom`]; every atom of the fragment joins the parent's
    /// residue. Choosing the torsion reads the draft's position rows once and
    /// checks the liveness of nearby rows only.
    ///
    /// # Errors
    ///
    /// Nothing changes on error; the errors of [`Self::attach_atom`].
    pub fn attach_fragment(
        &mut self,
        parent: AtomIndex,
        fragment: &Fragment,
        site: AttachmentSite,
    ) -> Result<AttachedFragment, PlacementError> {
        let parent_atom = self.topology.require_atom(parent)?.clone();
        let molecule = fragment.topology();
        let attachment = fragment.attachment_atom();
        let attachment_atom = molecule.atom(attachment).expect("live").clone();
        let order = fragment.attachment_order();
        let length = bond_length(parent_atom.element, attachment_atom.element, order)?;
        let (direction, replaced) = self.attachment_direction(parent, site, order)?;
        let center = self.point(parent);
        let anchor = center + direction * length;
        let origin = fragment_point(fragment, attachment);
        let toward_parent = unit(fragment_point(fragment, fragment.leaving_atom()) - origin)
            .ok_or(PlacementError::DegenerateGeometry { atom: parent })?;
        let align = Rotation::between(toward_parent, -direction);
        let kept = fragment.kept_atoms();

        // Turn the fragment's main substituent anti to the parent's, then
        // try the staggered torsions from there.
        let parent_reference = self.main_substituent(parent, &replaced)?;
        let fragment_reference = main_fragment_substituent(fragment, &kept);
        let base = match (parent_reference, fragment_reference) {
            (Some(parent_reference), Some(fragment_reference)) => {
                let ours = align.apply(fragment_point(fragment, fragment_reference) - origin);
                let theirs = parent_reference - center;
                signed_angle(
                    perpendicular_part(ours, direction),
                    -perpendicular_part(theirs, direction),
                    direction,
                )
            }
            _ => 0.0,
        };
        let parent_shape = self.atom_domains(parent)?.shape();
        let fragment_shape = fragment_attachment_shape(molecule, attachment);
        let steps: &[f64] = match (parent_shape, fragment_shape) {
            // A linear fragment turns into itself; a linear parent has no
            // substituents to stagger against, so the fragment turns freely.
            (_, Some(AtomShape::Linear | AtomShape::Terminal)) => &[0.0],
            (Some(AtomShape::Linear | AtomShape::Terminal), _) => {
                &[0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
            }
            (Some(AtomShape::TrigonalPlanar), Some(AtomShape::TrigonalPlanar)) => {
                &[0.0, 90.0, 180.0, 270.0]
            }
            (Some(AtomShape::TrigonalPlanar), _) | (_, Some(AtomShape::TrigonalPlanar)) => {
                &[0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
            }
            _ => &[0.0, 120.0, 240.0],
        };
        let reach = kept
            .iter()
            .map(|(_, point)| (*point - origin).norm())
            .fold(0.0, f64::max)
            + CLEARANCE_REACH;
        let mut excluded = replaced.clone();
        excluded.push(parent);
        let environment = self.environment(anchor, reach, &excluded);
        let clearance = |rotation: &Rotation| {
            kept.iter()
                .filter(|(atom, _)| *atom != attachment)
                .map(|(_, point)| anchor + rotation.apply(*point - origin))
                .flat_map(|point| environment.iter().map(move |other| (point - *other).norm()))
                .fold(f64::INFINITY, f64::min)
        };
        let clearest = |angles: &mut dyn Iterator<Item = f64>| {
            let mut best: Option<(f64, Rotation)> = None;
            for angle in angles {
                let rotation = Rotation::about(direction, base + angle.to_radians()).after(&align);
                let score = clearance(&rotation);
                if best
                    .as_ref()
                    .is_none_or(|(clearest, _)| score > *clearest + CLEARANCE_TIE)
                {
                    best = Some((score, rotation));
                }
            }
            best.expect("at least one torsion")
        };
        let mut best = clearest(&mut steps.iter().copied());
        // When no staggered torsion keeps clear, a finer turn may.
        if best.0 < CLEAR_CONTACT && steps.len() > 1 {
            let finer = clearest(&mut (0..24).map(|step| f64::from(step) * 15.0));
            if finer.0 > best.0 + CLEARANCE_TIE {
                best = finer;
            }
        }
        let rotation = best.1;
        self.topology
            .check_room(kept.len(), molecule.bond_count())?;
        let (first, bond) = self.attach_first(parent, attachment_atom, order, &replaced)?;
        let mut atoms = Vec::with_capacity(kept.len());
        for (local, point) in &kept {
            let id = if *local == attachment {
                first
            } else {
                let atom = molecule.atom(*local).expect("live").clone();
                self.topology.add_atom(atom)?
            };
            atoms.push((*local, id));
            self.place_row(id, anchor + rotation.apply(*point - origin));
        }
        let handles = atoms.iter().copied().collect::<BTreeMap<_, _>>();
        for (_, bond) in molecule.bonds() {
            if let (Some(a), Some(b)) = (handles.get(&bond.a()), handles.get(&bond.b())) {
                // The fragment's counts already describe its own bonds.
                self.topology.add_bond_unpruned(*a, *b, bond.order)?;
            }
        }
        let mut names = NameAllocator::new(self.components);
        for (_, atom) in &atoms {
            self.join_residue_of(parent, *atom, &mut names)?;
        }
        Ok(AttachedFragment {
            atoms,
            attachment: first,
            bond,
            replaced,
        })
    }

    /// Adds `fragment`'s whole capped molecule as a new molecule, its atoms
    /// centered on `position` (in nm) in the library's orientation,
    /// with a chain and a residue `UNL` of its own. Its ring atoms are named
    /// by element and locant (pyridine `N1`, `C2`, …, `C6`; naphthalene
    /// `C4A`), other heavy atoms by element and number, and hydrogens after
    /// the atom carrying them (`H2`; `H21`, `H22`); see [`Fragment`].
    ///
    /// # Errors
    ///
    /// Nothing changes on error: [`PlacementError::Edit`] when the position is
    /// not a finite length or capacity is exhausted.
    pub fn place_fragment(
        &mut self,
        fragment: &Fragment,
        position: Point3,
    ) -> Result<PlacedFragment, PlacementError> {
        let target = checked_point(position, self.topology.graph().atom_slot_count())?;
        let points = fragment.points();
        let count = points.len() as f64;
        let centroid = points.iter().fold(Vector3::zero(), |sum, point| {
            sum + (*point - Point3::origin())
        }) / count;
        let shift = target - (Point3::origin() + centroid);
        let added = self.topology.append(fragment.topology())?;
        let atoms = fragment
            .topology()
            .atom_ids()
            .filter_map(|local| Some((local, added.atom(local)?)))
            .collect::<Vec<_>>();
        for ((_, atom), point) in atoms.iter().zip(points) {
            self.place_row(*atom, *point + shift);
        }
        let residue = self.new_residue()?;
        let names = fragment_names(fragment);
        for (local, atom) in &atoms {
            self.site_in(residue, *atom, &names[local.index()])?;
        }
        Ok(PlacedFragment { atoms })
    }

    /// The positions of live draft atoms within `reach` of `center`, except
    /// `excluded`. Reads the position rows once, without allocating per row;
    /// liveness is checked only for nearby rows, against the draft's deleted
    /// slots.
    fn environment(&self, center: Point3, reach: f64, excluded: &[AtomIndex]) -> Vec<Point3> {
        let excluded = excluded.iter().map(|atom| atom.index()).collect::<Vec<_>>();
        self.positions
            .iter()
            .enumerate()
            .take(self.topology.graph().atom_slot_count())
            .filter(|(slot, point)| {
                (**point - center).norm_squared() <= reach * reach
                    && !excluded.contains(slot)
                    && self.topology.atom(AtomIndex::from_index(*slot)).is_some()
            })
            .map(|(_, point)| *point)
            .collect()
    }

    /// The direction from `parent` to a new substituent bonded with `order`
    /// at `site`, and the explicit hydrogens it takes: the one it replaces
    /// first, then those its order takes beyond the parent's implicit ones,
    /// nearest the replaced one first.
    fn attachment_direction(
        &self,
        parent: AtomIndex,
        site: AttachmentSite,
        order: BondOrder,
    ) -> Result<(Vector3, Vec<AtomIndex>), PlacementError> {
        let center = self.point(parent);
        match site {
            AttachmentSite::Hydrogen(hydrogen) => {
                if !self.is_replaceable_hydrogen(parent, hydrogen)? {
                    return Err(PlacementError::NotReplaceableHydrogen {
                        atom: parent,
                        hydrogen,
                    });
                }
                let direction = unit(self.point(hydrogen) - center)
                    .ok_or(PlacementError::DegenerateGeometry { atom: parent })?;
                let (implicit, _) = self.topology.materializable_hydrogens(parent)?;
                let further = usize::from(order.valence())
                    .saturating_sub(1)
                    .saturating_sub(implicit);
                let mut others = Vec::new();
                for other in self.topology.require_neighbors(parent)?.collect::<Vec<_>>() {
                    if other != hydrogen && self.is_replaceable_hydrogen(parent, other)? {
                        let alignment = unit(self.point(other) - center)
                            .map_or(-2.0, |toward| toward.dot(direction));
                        others.push((alignment, other));
                    }
                }
                others.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
                let mut replaced = vec![hydrogen];
                replaced.extend(others.into_iter().take(further).map(|(_, other)| other));
                // What the hydrogens do not cover comes from lone pairs, as
                // far as the parent's valence allows.
                let units = usize::from(order.valence());
                if units > replaced.len() + implicit {
                    let mut valence = units - replaced.len();
                    for bond in self
                        .topology
                        .require_incident_bonds(parent)?
                        .map(|(bond, _)| bond)
                    {
                        valence += usize::from(self.topology.require_bond(bond)?.order.valence());
                    }
                    let value = self.topology.require_atom(parent)?;
                    if !has_valence_room(value, valence) {
                        return Err(PlacementError::NoFreePosition { atom: parent });
                    }
                }
                Ok((direction, replaced))
            }
            AttachmentSite::Toward(toward) => {
                let toward = unit(toward)
                    .filter(|toward| toward.is_finite())
                    .ok_or(PlacementError::InvalidDirection)?;
                let mut directions = self.free_directions(parent, order)?;
                // A single bond takes the place of an implicit hydrogen, or
                // else of a lone pair.
                if order == BondOrder::Single && !directions.is_empty() {
                    let taken = if self.topology.materializable_hydrogens(parent)?.0 > 0 {
                        StereoCarrier::ImplicitHydrogen
                    } else {
                        StereoCarrier::ImplicitLonePair
                    };
                    directions = self.realizing_directions(parent, directions, taken)?;
                }
                let direction = directions
                    .into_iter()
                    .max_by(|a, b| a.dot(toward).total_cmp(&b.dot(toward)))
                    .ok_or(PlacementError::NoFreePosition { atom: parent })?;
                Ok((direction, Vec::new()))
            }
        }
    }

    /// Bonds `atom` to `parent`, replacing the first of
    /// `replaced` and deleting the rest; the parent's fixed count follows the
    /// bonds as edits make it. Its position is the caller's.
    fn attach_first(
        &mut self,
        parent: AtomIndex,
        atom: Atom,
        order: BondOrder,
        replaced: &[AtomIndex],
    ) -> Result<(AtomIndex, BondIndex), PlacementError> {
        let (first, removed) = match replaced {
            [first, removed @ ..] => (Some(*first), removed),
            [] => (None, replaced),
        };
        Ok(self
            .topology
            .attach_in_place(parent, atom, order, first, removed)?)
    }

    /// The position of `atom`'s main substituent other than those in
    /// `except`: a heavy atom with the most heavy neighbors first.
    fn main_substituent(
        &self,
        atom: AtomIndex,
        except: &[AtomIndex],
    ) -> Result<Option<Point3>, PlacementError> {
        let mut best: Option<(usize, AtomIndex)> = None;
        for candidate in self.topology.require_neighbors(atom)? {
            if except.contains(&candidate) {
                continue;
            }
            let rank = if self.element(candidate).atomic_number() == 1 {
                0
            } else {
                1 + self
                    .topology
                    .require_neighbors(candidate)?
                    .filter(|other| self.element(*other).atomic_number() != 1)
                    .count()
            };
            if best.is_none_or(|(score, _)| rank > score) {
                best = Some((rank, candidate));
            }
        }
        Ok(best.map(|(_, candidate)| self.point(candidate)))
    }

    /// The domain count, site-taking lone pairs, neighbor count, and implicit
    /// hydrogens of `atom`.
    fn domains(&self, atom: AtomIndex) -> Result<(usize, usize, usize, usize), PlacementError> {
        let (implicit, _) = self.topology.materializable_hydrogens(atom)?;
        let neighbors = self.topology.require_neighbors(atom)?.count();
        let (domains, lone_pairs) = self.domains_with(
            atom,
            DomainChange {
                without: &[],
                substituents: implicit,
                valence: implicit,
                coordinate: 0,
                multiple: false,
            },
        )?;
        Ok((domains, lone_pairs, neighbors, implicit))
    }

    /// The domain count and site-taking lone pairs of `atom` with its bonds
    /// changed by `change`.
    fn domains_with(
        &self,
        atom: AtomIndex,
        change: DomainChange<'_>,
    ) -> Result<(usize, usize), PlacementError> {
        let value = self.topology.require_atom(atom)?;
        let mut substituents = change.substituents;
        let mut bond_valence = change.valence;
        let mut coordinate_bonds = change.coordinate;
        let mut multiple = change.multiple;
        let mut conjugated = false;
        for bond in self
            .topology
            .require_incident_bonds(atom)?
            .map(|(bond, _)| bond)
        {
            let bond = self.topology.require_bond(bond)?;
            let other = if bond.a() == atom { bond.b() } else { bond.a() };
            if change.without.contains(&other) {
                continue;
            }
            substituents += 1;
            bond_valence += bond_valence_of(bond.order);
            if matches!(bond.order, BondOrder::Zero | BondOrder::Dative) {
                coordinate_bonds += 1;
            }
            multiple |= bond_valence_of(bond.order) > 1;
            if !conjugated
                && value.element.atomic_number() == 7
                && (5..=8).contains(&self.element(other).atomic_number())
            {
                conjugated = self
                    .topology
                    .require_incident_bonds(other)?
                    .any(|(_, bond)| bond_valence_of(bond.order) > 1);
            }
        }
        Ok(perceive_domains(DomainInput {
            element: value.element,
            formal_charge: value.formal_charge,
            radical_electrons: value
                .radical
                .map_or(0, |radical| usize::from(radical.electron_count())),
            substituents,
            bond_valence,
            coordinate_bonds,
            conjugated_nitrogen: conjugated && !multiple && value.formal_charge == 0,
        }))
    }

    /// The substituent of `neighbor` (other than `atom`) that new sites of
    /// `atom` stagger against.
    fn stagger_reference(
        &self,
        neighbor: AtomIndex,
        atom: AtomIndex,
    ) -> Result<Option<Point3>, PlacementError> {
        self.main_substituent(neighbor, &[atom])
    }

    fn is_replaceable_hydrogen(
        &self,
        parent: AtomIndex,
        hydrogen: AtomIndex,
    ) -> Result<bool, PlacementError> {
        let Some(atom) = self.topology.atom(hydrogen) else {
            return Ok(false);
        };
        if atom.element.atomic_number() != 1 {
            return Ok(false);
        }
        let bonds = self
            .topology
            .require_incident_bonds(hydrogen)?
            .map(|(bond, _)| bond)
            .collect::<Vec<_>>();
        Ok(match bonds.as_slice() {
            [bond] => self.topology.require_bond(*bond).is_ok_and(|bond| {
                bond.order == BondOrder::Single && (bond.a() == parent || bond.b() == parent)
            }),
            _ => false,
        })
    }

    /// Places `atom` in the residue of `parent`, if any, under the next free
    /// name for its element.
    fn join_residue_of(
        &mut self,
        parent: AtomIndex,
        atom: AtomIndex,
        names: &mut NameAllocator<'_>,
    ) -> Result<(), PlacementError> {
        self.topology.require_atom(parent)?;
        match self.topology.atom_residue(parent) {
            Some(residue) => self.join_residue(residue, atom, names),
            None => Ok(()),
        }
    }

    /// Places `atom` in `residue` under the next free name for its element.
    fn join_residue(
        &mut self,
        residue: ResidueIndex,
        atom: AtomIndex,
        names: &mut NameAllocator<'_>,
    ) -> Result<(), PlacementError> {
        let element = self.element(atom);
        let name = names.allocate(self.topology, residue, atom, element);
        self.site_in(residue, atom, &name)
    }

    /// A new chain with a `UNL` residue, for a new molecule.
    fn new_residue(&mut self) -> Result<ResidueIndex, PlacementError> {
        let label = self.free_chain_label();
        let chain = self.topology.add_chain(label.clone(), Some(label))?;
        Ok(self
            .topology
            .add_residue(chain, NEW_RESIDUE, Some(1), Some("1".to_owned()), None)?)
    }

    /// Places `atom` in `residue` under the next free name for its element.
    fn name_in(
        &mut self,
        residue: ResidueIndex,
        atom: AtomIndex,
        names: &mut NameAllocator<'_>,
    ) -> Result<(), PlacementError> {
        self.join_residue(residue, atom, names)
    }

    /// Places `atom` in `residue` under `name`, as its label and author atom
    /// name.
    fn site_in(
        &mut self,
        residue: ResidueIndex,
        atom: AtomIndex,
        name: &str,
    ) -> Result<(), PlacementError> {
        self.topology.set_atom_residue(atom, Some(residue))?;
        self.set_names(atom, name)
    }

    /// Sets the label and author atom names of `atom` to `name`.
    fn set_names(&mut self, atom: AtomIndex, name: &str) -> Result<(), PlacementError> {
        self.topology.set_label_atom_name(atom, Some(name))?;
        self.topology.set_author_atom_name(atom, Some(name))?;
        Ok(())
    }

    /// Checks that `residue` names a live draft residue.
    fn require_residue(&self, residue: ResidueIndex) -> Result<(), PlacementError> {
        match self.topology.residue_name(residue) {
            Some(_) => Ok(()),
            None => Err(TopologyEditError::InvalidResidue(residue).into()),
        }
    }

    /// The first chain label of `A`…`Z`, `AA`… unused as a label or author
    /// identifier.
    fn free_chain_label(&self) -> String {
        let used = self
            .topology
            .chain_indices()
            .flat_map(|chain| {
                [
                    self.topology.chain_label_id(chain).map(str::to_owned),
                    self.topology.chain_author_id(chain).map(str::to_owned),
                ]
            })
            .flatten()
            .collect::<BTreeSet<_>>();
        (0usize..)
            .map(|mut index| {
                let mut label = Vec::new();
                loop {
                    label.push(b'A' + u8::try_from(index % 26).expect("below 26"));
                    if index < 26 {
                        break;
                    }
                    index = index / 26 - 1;
                }
                label.reverse();
                String::from_utf8(label).expect("ASCII letters")
            })
            .find(|label| !used.contains(label))
            .expect("finitely many chains")
    }

    fn element_checked(&self, atom: AtomIndex) -> Result<Element, PlacementError> {
        Ok(self.topology.require_atom(atom)?.element)
    }

    fn element(&self, atom: AtomIndex) -> Element {
        self.topology.atom(atom).expect("live atom").element
    }
}

/// How an atom's bonds change for perceiving its domains: neighbors left
/// out, and substituents, bond valence, coordinate bonds, and a multiple
/// bond added.
#[derive(Debug, Clone, Copy)]
struct DomainChange<'a> {
    without: &'a [AtomIndex],
    substituents: usize,
    valence: usize,
    coordinate: usize,
    multiple: bool,
}

/// Whether `atom` takes `valence`, from bonds and hydrogens: at most its
/// largest builder valence in a builder state, and otherwise within the
/// valence model's strict rules. Radical electrons count against it.
fn has_valence_room(atom: &Atom, valence: usize) -> bool {
    let radical = atom
        .radical
        .map_or(0, |radical| usize::from(radical.electron_count()));
    match builder_max_valence(atom.element, atom.formal_charge) {
        Some(largest) => valence + radical <= largest,
        None => rdkit_hydrogens_at_valence(atom, valence, true).is_some(),
    }
}

/// How far beyond a fragment's extent, in nm, atoms count toward choosing
/// its torsion.
const CLEARANCE_REACH: f64 = 0.4;
/// The clearance, in nm, below which a fragment's staggered torsions give
/// way to finer ones.
const CLEAR_CONTACT: f64 = 0.2;
/// Torsions whose clearances differ by less than this, in nm, tie; the
/// earlier wins.
const CLEARANCE_TIE: f64 = 1.0e-4;

fn fragment_point(fragment: &Fragment, atom: AtomIndex) -> Point3 {
    fragment.position(atom).expect("a fragment atom")
}

/// The fragment's main substituent on its attachment atom among `kept`: a
/// heavy atom with the most heavy neighbors first.
fn main_fragment_substituent(
    fragment: &Fragment,
    kept: &[(AtomIndex, Point3)],
) -> Option<AtomIndex> {
    let molecule = fragment.topology();
    let heavy = |atom: AtomIndex| {
        molecule
            .atom(atom)
            .is_some_and(|a| a.element.atomic_number() != 1)
    };
    let mut best: Option<(usize, AtomIndex)> = None;
    for candidate in molecule
        .neighbors(fragment.attachment_atom())
        .into_iter()
        .flatten()
    {
        if !kept.iter().any(|(atom, _)| *atom == candidate) {
            continue;
        }
        let rank = if heavy(candidate) {
            1 + molecule
                .neighbors(candidate)
                .into_iter()
                .flatten()
                .filter(|other| heavy(*other))
                .count()
        } else {
            0
        };
        if best.is_none_or(|(score, _)| rank > score) {
            best = Some((rank, candidate));
        }
    }
    best.map(|(_, atom)| atom)
}

/// The shape of a fragment's attachment atom in its capped molecule.
fn fragment_attachment_shape(molecule: &Topology, atom: AtomIndex) -> Option<AtomShape> {
    let value = molecule.atom(atom)?;
    let mut neighbors = 0;
    let mut bond_valence = 0;
    let mut coordinate_bonds = 0;
    let mut multiple = false;
    let mut conjugated = false;
    for (_, bond) in molecule.incident_bonds(atom).into_iter().flatten() {
        neighbors += 1;
        bond_valence += bond_valence_of(bond.order);
        coordinate_bonds += usize::from(matches!(bond.order, BondOrder::Zero | BondOrder::Dative));
        multiple |= bond_valence_of(bond.order) > 1;
        let other = bond.other_atom(atom);
        if value.element.atomic_number() == 7
            && molecule
                .atom(other)
                .is_some_and(|a| (5..=8).contains(&a.element.atomic_number()))
        {
            conjugated |= molecule
                .incident_bonds(other)
                .into_iter()
                .flatten()
                .any(|(_, bond)| bond_valence_of(bond.order) > 1);
        }
    }
    let (domains, _) = perceive_domains(DomainInput {
        element: value.element,
        formal_charge: value.formal_charge,
        radical_electrons: value
            .radical
            .map_or(0, |radical| usize::from(radical.electron_count())),
        substituents: neighbors,
        bond_valence,
        coordinate_bonds,
        conjugated_nitrogen: conjugated && !multiple && value.formal_charge == 0,
    });
    AtomShape::from_domains(domains)
}

/// The part of `v` perpendicular to the unit vector `axis`.
fn perpendicular_part(v: Vector3, axis: Vector3) -> Vector3 {
    v - axis * v.dot(axis)
}

/// The angle turning `from` onto `to` about the unit vector `axis`, both
/// perpendicular to it; zero when either vanishes.
fn signed_angle(from: Vector3, to: Vector3, axis: Vector3) -> f64 {
    if from.norm() < 1.0e-9 || to.norm() < 1.0e-9 {
        return 0.0;
    }
    from.cross(to).dot(axis).atan2(from.dot(to))
}

fn draft_error(error: DraftHydrogenError, atom: AtomIndex) -> PlacementError {
    match error {
        DraftHydrogenError::Topology(error) => error.into(),
        DraftHydrogenError::Stereo(_) => PlacementError::StereoHydrogen { atom },
        DraftHydrogenError::Overflow(atom, count) => {
            PlacementError::HydrogenCountOverflow { atom, count }
        }
    }
}

/// `position`, for the atom about to take draft index `index`, when it is
/// finite.
fn checked_point(position: Point3, index: usize) -> Result<Point3, PlacementError> {
    if !position.is_finite() {
        return Err(StructureError::from(DenseArrayError::NonFinite { index }).into());
    }
    Ok(position)
}

/// The ideal bond length in nm.
fn bond_length(a: Element, b: Element, order: BondOrder) -> Result<f64, PlacementError> {
    ideal_bond_length(a, b, order)
        .map(Length::as_nm)
        .ok_or(PlacementError::UnknownBondLength {
            first: a,
            second: b,
        })
}

fn bond_valence_of(order: BondOrder) -> usize {
    match order {
        BondOrder::Zero | BondOrder::Dative => 0,
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
        BondOrder::Quadruple => 4,
    }
}
