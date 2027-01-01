use super::neighbors::Neighbors;
use super::*;
use kekule_core::diagnostics::Countable;
use kekule_core::topology::ResidueLabels;
use kekule_core::{
    math::{Lattice, PeriodicCell, Vector3},
    molecule::{Atom, BondOrder, Element, VanDerWaalsRadiusSource},
    topology::{ChainIndex, MoleculeClass, Topology, TopologyEditor},
};

// TIP3P oxygen LJ sigma * 2^(1/6)/2, matching OpenMM's exclusion convention.
const WATER_RADIUS: f64 = 0.315_075_240_657_512_4 * 0.5612310241546865;
const SEED_WIDTH: f64 = 3.0;
/// The largest shift, in nm along each axis, that moves each placed water off
/// the seed lattice.
const DISPLACEMENT: f64 = 0.000_5;
const DATA: &[u8; 895 * 36] = include_bytes!("data/tip3p.bin");

fn template(index: usize) -> [Point3; 3] {
    std::array::from_fn(|atom| {
        let values: [f64; 3] = std::array::from_fn(|axis| {
            let start = index * 36 + atom * 12 + axis * 4;
            f64::from(i32::from_le_bytes(
                DATA[start..start + 4]
                    .try_into()
                    .expect("fixed asset layout"),
            )) / 10_000.0
        });
        Point3::new(values[0], values[1], values[2])
    })
}
#[derive(Clone, Copy)]
struct Water {
    oxygen: Point3,
    template: usize,
}

pub(super) fn solvate(
    structure: &mut Structure,
    options: &SolventOptions,
) -> Result<SolventReport, AnalysisError> {
    let cell = *structure.cell().ok_or_else(|| {
        AnalysisError::new(
            AnalysisErrorKind::MissingCell,
            "The structure has no periodic cell.",
        )
    })?;
    if cell.periodic_axes() != [true; 3] {
        return Err(not_fully_periodic());
    }
    let geometry = Lattice::new(cell).map_err(AnalysisError::geometry)?;
    let shortest = geometry
        .shortest_translation()
        .map_err(AnalysisError::geometry)?
        .norm();
    if shortest < WATER_RADIUS {
        return Err(AnalysisError::new(
            AnalysisErrorKind::NoSolventSpace,
            "No water fits in the cell without clashing with the solute.",
        ));
    }
    let ionic_strength = options.ionic_strength;
    if !ionic_strength.is_finite() || ionic_strength < 0.0 {
        return Err(AnalysisError::new(
            AnalysisErrorKind::InvalidOption,
            "The ionic strength is negative or not finite.",
        ));
    }
    let ion_separation = options.ion_separation.as_nm();
    if !ion_separation.is_finite() || ion_separation <= 0.0 {
        return Err(AnalysisError::new(
            AnalysisErrorKind::InvalidOption,
            "The ion separation is not finite and positive.",
        ));
    }
    let radii = match &options.solute_radii {
        Some(radii) => {
            if !radii.topology.shares_layout(structure.topology()) {
                return Err(AnalysisError::topology_mismatch(
                    TopologyMismatch::SoluteRadii,
                ));
            }
            radii.radii.clone()
        }
        None => structure
            .topology()
            .atoms()
            .map(|(index, atom)| {
                atom.element()
                    .van_der_waals_radius_angstrom(VanDerWaalsRadiusSource::Reference)
                    .map(|r| r * 0.1)
                    .ok_or_else(|| {
                        AnalysisError::new(
                            AnalysisErrorKind::MissingElementRadius { atom: index },
                            format!(
                                "No van der Waals radius is known for the element of {index}. Supply explicit radii."
                            ),
                        )
                    })
            })
            .collect::<Result<Vec<_>, _>>()?,
    };
    let charge = options.net_charge.unwrap_or_else(|| {
        structure
            .topology()
            .atoms()
            .map(|(_, atom)| i64::from(atom.formal_charge()))
            .sum()
    });
    let origin = cell.center();
    let solute: Vec<_> = structure
        .positions()
        .values()
        .iter()
        .map(|p| Point3::origin() + (*p - origin))
        .collect();
    let cutoffs: Vec<_> = radii.iter().map(|r| r + WATER_RADIUS).collect();
    let max_cutoff = cutoffs.iter().copied().fold(WATER_RADIUS, f64::max);
    let mut solute_search =
        Neighbors::new(&geometry, max_cutoff).map_err(AnalysisError::geometry)?;
    for &point in &solute {
        solute_search
            .insert(point)
            .map_err(AnalysisError::geometry)?;
    }
    let waters = pack(
        cell,
        &geometry,
        &solute_search,
        &cutoffs,
        options.max_candidates,
    )?;
    if waters.is_empty() {
        return Err(AnalysisError::new(
            AnalysisErrorKind::NoSolventSpace,
            "No water fits in the cell without clashing with the solute.",
        ));
    }
    let counterions = if options.neutralize {
        usize::try_from(charge.unsigned_abs()).map_err(|_| capacity(Countable::Ion))?
    } else {
        0
    };
    if counterions > waters.len() {
        return Err(insufficient_ion_sites(counterions, waters.len()));
    }
    let pairs = ((waters.len() - counterions) as f64 * ionic_strength / 55.4 + 0.5).floor();
    if !pairs.is_finite() || pairs >= usize::MAX as f64 {
        return Err(capacity(Countable::Ion));
    }
    let pairs = pairs as usize;
    let positive = pairs
        .checked_add(if charge < 0 { counterions } else { 0 })
        .ok_or_else(|| capacity(Countable::Ion))?;
    let negative = pairs
        .checked_add(if charge > 0 { counterions } else { 0 })
        .ok_or_else(|| capacity(Countable::Ion))?;
    let ion_count = positive
        .checked_add(negative)
        .ok_or_else(|| capacity(Countable::Ion))?;
    if ion_count > waters.len() {
        return Err(insufficient_ion_sites(ion_count, waters.len()));
    }
    if ion_count > 0 && shortest <= ion_separation {
        return Err(insufficient_ion_sites(ion_count, 0));
    }
    let mut ion_sites =
        Neighbors::new(&geometry, ion_separation).map_err(AnalysisError::geometry)?;
    // Existing monatomic ions participate in separation checks, but are never replaced.
    let topology = structure.topology();
    for molecule in topology.molecules() {
        let &[atom] = molecule.atom_indices() else {
            continue;
        };
        let charged = topology
            .atom(atom)
            .is_some_and(|value| value.formal_charge() != 0);
        if charged || molecule.class() == MoleculeClass::Ion {
            ion_sites
                .insert(solute[atom.index()])
                .map_err(AnalysisError::geometry)?;
        }
    }
    let mut order: Vec<_> = (0..waters.len()).collect();
    shuffle(&mut order, options.seed);
    let mut selected = Vec::new();
    selected
        .try_reserve(ion_count)
        .map_err(|_| capacity(Countable::Ion))?;
    for index in order {
        if selected.len() == ion_count {
            break;
        }
        let point = waters[index].oxygen;
        if !ion_sites
            .any(point, |_, d| d <= ion_separation)
            .map_err(AnalysisError::geometry)?
        {
            ion_sites.insert(point).map_err(AnalysisError::geometry)?;
            selected.push(index);
        }
    }
    if selected.len() != ion_count {
        return Err(insufficient_ion_sites(ion_count, selected.len()));
    }
    let mut is_ion = vec![false; waters.len()];
    for &index in &selected {
        is_ion[index] = true;
    }
    let report = SolventReport {
        waters_added: waters.len() - ion_count,
        positive_ions_added: positive,
        negative_ions_added: negative,
        solute_charge: charge,
        charge_basis: if options.net_charge.is_some() {
            SoluteChargeBasis::Override
        } else {
            SoluteChargeBasis::FormalCharges
        },
        seed: options.seed,
        cleared_topology_properties: structure
            .topology()
            .properties()
            .owner()
            .keys()
            .map(str::to_owned)
            .collect(),
        cleared_geometry_properties: structure
            .properties()
            .owner()
            .keys()
            .map(str::to_owned)
            .collect(),
    };
    let mut editor = structure.topology().edit();
    // Appending clears owner values, as the report lists.
    editor.properties_mut().owner_mut().clear();
    let mut added = Vec::new();
    if report.waters_added > 0 {
        let water = definition("O", 0, true);
        let chain = new_chain(&mut editor, "SOL")?;
        for (index, water_site) in waters.iter().enumerate().filter(|(i, _)| !is_ion[*i]) {
            let source = template(water_site.template);
            let mut points = source.map(|p| water_site.oxygen + (p - source[0]));
            for point in &mut points {
                *point = translated(origin, *point)?;
            }
            append(&mut editor, &water, chain, "HOH", &["O", "H1", "H2"], index)?;
            added.extend(points);
        }
    }
    // Ions are the Chemical Component Dictionary's residues, as PDB and
    // mmCIF readers check them.
    for (symbol, (component, name), charge, indices) in [
        (
            options.positive_ion.symbol(),
            options.positive_ion.component(),
            1,
            &selected[..positive],
        ),
        (
            options.negative_ion.symbol(),
            options.negative_ion.component(),
            -1,
            &selected[positive..],
        ),
    ] {
        if indices.is_empty() {
            continue;
        }
        let ion = definition(symbol, charge, false);
        let chain = new_chain(&mut editor, "ION")?;
        for (index, &site) in indices.iter().enumerate() {
            added.push(translated(origin, waters[site].oxygen)?);
            append(&mut editor, &ion, chain, component, &[name], index)?;
        }
    }
    let (topology, map) = finish_pruned(editor).map_err(build_failure)?;
    // Added atoms clear velocities and forces, which cover the solute only,
    // and owner values, as the report lists.
    let mut source = structure.clone();
    let mut geometry = source.geometry_mut();
    geometry.take_velocities();
    geometry.take_forces();
    geometry.properties_mut().owner_mut().clear();
    *structure = source
        .edited(topology, &map, &added)
        .map_err(build_failure)?;
    Ok(report)
}

fn pack(
    cell: PeriodicCell,
    geometry: &Lattice,
    solute: &Neighbors<'_>,
    cutoffs: &[f64],
    limit: usize,
) -> Result<Vec<Water>, AnalysisError> {
    // AABB of the centered fundamental parallelepiped. Cropping is fractional,
    // so explicit rotated and skewed cells require no restricted vector convention.
    let vectors = cell.vectors();
    let half = Vector3::new(
        vectors.iter().map(|v| v.x.abs()).sum::<f64>() * 0.5,
        vectors.iter().map(|v| v.y.abs()).sum::<f64>() * 0.5,
        vectors.iter().map(|v| v.z.abs()).sum::<f64>() * 0.5,
    );
    let extents = [half.x, half.y, half.z];
    let mut ranges = [(0_i64, 0_i64); 3];
    // Unrepresentable tilings examine more candidates than any limit allows.
    let exceeded = |observed: usize| {
        let limit = LimitExceeded::new(
            Resource::Positions,
            limit,
            observed.max(limit.saturating_add(1)),
        );
        AnalysisError::new(
            AnalysisErrorKind::Limit(limit),
            format!("Solvent tiling exceeded its {}.", limit.describe()),
        )
    };
    let mut count = 895_usize;
    for i in 0..3 {
        let low = (-extents[i] / SEED_WIDTH).floor();
        let high = (extents[i] / SEED_WIDTH).floor();
        if !low.is_finite() || !high.is_finite() || low.abs().max(high.abs()) >= 2.0_f64.powi(48) {
            return Err(exceeded(usize::MAX));
        }
        ranges[i] = (low as i64, high as i64);
        count = count
            .checked_mul(
                usize::try_from(ranges[i].1 - ranges[i].0 + 1).map_err(|_| exceeded(usize::MAX))?,
            )
            .ok_or_else(|| exceeded(usize::MAX))?;
    }
    if count > limit {
        return Err(exceeded(count));
    }
    let mut waters = Vec::new();
    let mut water_search =
        Neighbors::new(geometry, WATER_RADIUS).map_err(AnalysisError::geometry)?;
    for x in ranges[0].0..=ranges[0].1 {
        for y in ranges[1].0..=ranges[1].1 {
            for z in ranges[2].0..=ranges[2].1 {
                let shift = Vector3::new(
                    x as f64 * SEED_WIDTH,
                    y as f64 * SEED_WIDTH,
                    z as f64 * SEED_WIDTH,
                );
                for index in 0..895 {
                    let oxygen = template(index)[0] + shift + displacement([x, y, z], index);
                    let fractional = geometry
                        .fractional(oxygen - Point3::origin())
                        .map_err(AnalysisError::geometry)?;
                    if fractional.iter().any(|v| *v < -0.5 || *v >= 0.5) {
                        continue;
                    }
                    if solute
                        .any(oxygen, |i, d| d < cutoffs[i])
                        .map_err(AnalysisError::geometry)?
                        || water_search
                            .any(oxygen, |_, d| d < WATER_RADIUS)
                            .map_err(AnalysisError::geometry)?
                    {
                        continue;
                    }
                    waters
                        .try_reserve(1)
                        .map_err(|_| capacity(Countable::Water))?;
                    water_search
                        .insert(oxygen)
                        .map_err(AnalysisError::geometry)?;
                    waters.push(Water {
                        oxygen,
                        template: index,
                    });
                }
            }
        }
    }
    Ok(waters)
}

/// A water with its hydrogens, or a monatomic ion. Its implicit-hydrogen
/// counts (zero) stay inferred, as PDB and mmCIF readers infer them, so a
/// solvated structure reads back as written.
fn definition(symbol: &str, charge: i8, water: bool) -> Topology {
    let mut editor = TopologyEditor::new();
    let mut atom = Atom::new(Element::from_symbol(symbol).expect("built-in element"));
    atom = atom.with_formal_charge(charge);
    let center = editor.add_atom(atom).expect("small built-in graph");
    if water {
        for _ in 0..2 {
            let hydrogen = Atom::new(Element::from_symbol("H").expect("hydrogen"));
            let h = editor.add_atom(hydrogen).expect("small built-in graph");
            editor
                .add_bond(center, h, BondOrder::Single)
                .expect("built-in water bond");
        }
    }
    let (topology, _) = editor.finish().expect("connected built-in species");
    topology
}

/// A new chain labeled `prefix` and the first number no chain's label has.
fn new_chain(editor: &mut TopologyEditor, prefix: &str) -> Result<ChainIndex, AnalysisError> {
    let mut suffix = 1_u64;
    loop {
        let label = format!("{prefix}{suffix}");
        if !editor
            .chain_indices()
            .any(|chain| editor.chain_label_id(chain) == Some(label.as_str()))
        {
            return editor.add_chain(label, None).map_err(build_failure);
        }
        suffix += 1;
    }
}

/// Appends a copy of `species` as residue `index + 1`, named
/// `residue_name`, of `chain`, its atoms named `names`.
fn append(
    editor: &mut TopologyEditor,
    species: &Topology,
    chain: ChainIndex,
    residue_name: &str,
    names: &[&str],
    index: usize,
) -> Result<(), AnalysisError> {
    let residue = editor
        .add_residue(
            chain,
            ResidueLabels::new(residue_name).with_author_seq_id((index + 1).to_string()),
        )
        .map_err(build_failure)?;
    let map = editor.append(species).map_err(build_failure)?;
    for (atom, &name) in species.atom_indices().zip(names) {
        let atom = map.atom(atom).expect("appended atoms survive");
        editor
            .set_atom_residue(atom, Some(residue))
            .map_err(build_failure)?;
        editor
            .set_label_atom_name(atom, Some(name))
            .map_err(build_failure)?;
    }
    Ok(())
}

/// A rigid shift of the seed water `index` in tile `tile`, each axis in
/// [-DISPLACEMENT, DISPLACEMENT), the same in every run.
///
/// Copies of one seed water lie a lattice vector apart, so without it every
/// copy pair across a cell boundary is at one distance: the cell width less
/// the seed width, such as exactly 0.9 nm in a 3.9 nm cube, where hundreds of
/// pairs would sit on a common cutoff. The shift spreads those distances.
fn displacement(tile: [i64; 3], index: usize) -> Vector3 {
    let mut state = (index as u64).wrapping_mul(0x9e3779b97f4a7c15);
    for coordinate in tile {
        state = splitmix64(state ^ coordinate as u64);
    }
    let [x, y, z] = std::array::from_fn(|_| {
        state = splitmix64(state);
        // The top 53 bits as a uniform value in [-1, 1).
        (state >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    });
    Vector3::new(x, y, z) * DISPLACEMENT
}

/// The SplitMix64 output for `state`, whose next state adds the golden
/// gamma.
fn splitmix64(state: u64) -> u64 {
    let mut z = state.wrapping_add(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

// SplitMix64 and unbiased bounded draws; independent of external RNG versions.
fn shuffle<T>(values: &mut [T], mut state: u64) {
    for i in (1..values.len()).rev() {
        let bound = i as u64 + 1;
        let threshold = bound.wrapping_neg() % bound;
        let draw = loop {
            let z = splitmix64(state);
            state = state.wrapping_add(0x9e3779b97f4a7c15);
            if z >= threshold {
                break (z % bound) as usize;
            }
        };
        values.swap(i, draw);
    }
}

// Reject offsets that cannot retain the local placement to 1e-8 nm. Checking
// every atom also protects internal water geometry from cancellation on translation.
fn translated(origin: Point3, local: Point3) -> Result<Point3, AnalysisError> {
    let delta = local - Point3::origin();
    let placed = origin + delta;
    if !placed.is_finite() || ((placed - origin) - delta).norm() > 1e-8 {
        return Err(AnalysisError::geometry(
            GeometryError::cell_numerical_failure(),
        ));
    }
    Ok(placed)
}

/// The error of a cell that is not periodic along all three axes.
pub(super) fn not_fully_periodic() -> AnalysisError {
    AnalysisError::new(
        AnalysisErrorKind::NotFullyPeriodic,
        "The cell is not periodic along all three axes.",
    )
}

/// Publishes a draft, after removing the stereo its chemistry edits left
/// non-stereogenic.
fn finish_pruned(
    mut editor: kekule_core::topology::TopologyEditor,
) -> Result<
    (
        kekule_core::topology::Topology,
        kekule_core::topology::EditMap,
    ),
    kekule_core::diagnostics::EditError,
> {
    kekule_chem::stereo::cleanup::prune_ineligible_stereo(&mut editor);
    editor.finish().map_err(|error| error.into_parts().0)
}
