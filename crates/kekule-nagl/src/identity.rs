//! Lookup selection and whole-molecule lookup correspondence.
//!
//! Upstream keys its lookup table by fixed-H InChI. Native selection matches
//! an input only when it is exactly an entry's own molecule: the same
//! elements, connectivity, formal charges, bond orders and stereo. Ordinary
//! inputs are written like their entries; other resonance or charge-placement
//! forms that upstream's identifier merges fall back to inference.
use crate::{Error, ErrorKind, Result};

use kekule::diagnostics::{LimitExceeded, Resource};

use kekule::perception::{Perceived, Perception};
use kekule::stereo::{StereoCarrier, StereoElementKind};
use kekule::topology::{AtomIndex, Topology};
use std::collections::{BTreeMap, HashMap};

fn error(detail: impl std::fmt::Display) -> Error {
    Error::new(ErrorKind::Identity, detail)
}

/// Net charge and every atom's (element, degree), sorted: equal for any two
/// identical graphs.
type Signature = (i64, Vec<(u8, usize)>);

fn signature(molecule: &Topology) -> Result<Signature> {
    let mut atoms = molecule
        .atoms()
        .map(|(id, atom)| {
            Ok((
                atom.element().atomic_number(),
                molecule
                    .neighbors(id)
                    .expect("atom indices come from this topology")
                    .count(),
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    atoms.sort_unstable();
    Ok((molecule.formal_charge(), atoms))
}

/// Prepared lookup entry graphs with their perceptions, indexed for exact
/// selection.
#[derive(Debug, Default)]
pub(crate) struct LookupIndex {
    entries: HashMap<Signature, Vec<(Topology, Perception, usize)>>,
}

impl LookupIndex {
    /// Prepared entry graphs and their perceptions with their table
    /// positions; the first of identical graphs wins.
    pub(crate) fn new(
        entries: impl IntoIterator<Item = (Topology, Perception, usize)>,
    ) -> Result<Self> {
        let mut index = Self::default();
        for (graph, perception, position) in entries {
            index
                .entries
                .entry(signature(&graph)?)
                .or_default()
                .push((graph, perception, position));
        }
        Ok(index)
    }

    /// The table position of the entry whose molecule the prepared input is.
    pub(crate) fn select(&self, molecule: Perceived<'_>) -> Result<Option<usize>> {
        let Some(bucket) = self.entries.get(&signature(&molecule)?) else {
            return Ok(None);
        };
        for (graph, perception, position) in bucket {
            let graph = Perceived::new(graph, perception)
                .expect("entry perceptions come from preparing their graphs");
            if find(molecule, graph, 0)?.is_some() {
                return Ok(Some(*position));
            }
        }
        Ok(None)
    }
}

/// The input-to-entry atom correspondence for a lookup hit, with upstream's
/// relaxations: exact, then without charges and bond orders, then also
/// without stereo.
pub(crate) fn mapping(query: Perceived<'_>, entry: Perceived<'_>) -> Result<Vec<AtomIndex>> {
    if query.atom_count() != entry.atom_count() || query.bond_count() != entry.bond_count() {
        return Err(error(
            "The lookup entry has a different number of atoms or bonds than the molecule.",
        ));
    }
    for mode in 0..3 {
        if let Some(map) = find(query, entry, mode)? {
            return Ok(map);
        }
    }
    Err(error("The lookup entry does not map onto the molecule."))
}

/// The first correspondence for one relaxation mode, in query atom order.
fn find(query: Perceived<'_>, entry: Perceived<'_>, mode: u8) -> Result<Option<Vec<AtomIndex>>> {
    if query.atom_count() != entry.atom_count() || query.bond_count() != entry.bond_count() {
        return Ok(None);
    }
    let ids: Vec<_> = query.atom_ids().collect();
    let targets: Vec<_> = entry.atom_ids().collect();
    let mut candidates = Vec::new();
    for &a in &ids {
        let qa = query.atom(a).expect("atom indices come from this topology");
        let degree = query
            .neighbors(a)
            .expect("atom indices come from this topology")
            .count();
        let mut row = Vec::new();
        for &b in &targets {
            let eb = entry.atom(b).expect("atom indices come from this topology");
            if qa.element() == eb.element()
                && qa.isotope() == eb.isotope()
                && degree
                    == entry
                        .neighbors(b)
                        .expect("atom indices come from this topology")
                        .count()
                && (mode > 0 || qa.formal_charge() == eb.formal_charge())
                && query.atom_is_aromatic(a) == entry.atom_is_aromatic(b)
            {
                row.push(b);
            }
        }
        candidates.push(row);
    }
    let mut order: Vec<_> = (0..ids.len()).collect();
    order.sort_by_key(|&i| {
        (
            candidates[i].len(),
            std::cmp::Reverse(
                (query.neighbors(ids[i]))
                    .expect("atom indices come from this topology")
                    .count(),
            ),
            i,
        )
    });
    let mut assigned = BTreeMap::new();
    let mut states = 0;
    let search = Search {
        query,
        entry,
        ids: &ids,
        order: &order,
        candidates: &candidates,
        mode,
        state_limit: 1_000_000_usize.max(ids.len().saturating_mul(1_000)),
    };
    Ok(search
        .visit(0, &mut assigned, &mut states)?
        .then(|| ids.iter().map(|id| assigned[id]).collect()))
}
struct Search<'a> {
    query: Perceived<'a>,
    entry: Perceived<'a>,
    ids: &'a [AtomIndex],
    order: &'a [usize],
    candidates: &'a [Vec<AtomIndex>],
    mode: u8,
    state_limit: usize,
}
impl Search<'_> {
    fn visit(
        &self,
        depth: usize,
        map: &mut BTreeMap<AtomIndex, AtomIndex>,
        states: &mut usize,
    ) -> Result<bool> {
        *states += 1;
        // Bounds pathological symmetry, not molecule size.
        if *states > self.state_limit {
            return Err(Error::limit(
                format!(
                    "Mapping a lookup entry onto the molecule exceeded its {}.",
                    LimitExceeded::new(Resource::SearchStates, self.state_limit, *states)
                        .describe()
                ),
                LimitExceeded::new(Resource::SearchStates, self.state_limit, *states),
            ));
        }
        if depth == self.ids.len() {
            return Ok(self.mode == 2 || stereo_matches(&self.query, &self.entry, map));
        }
        let i = self.order[depth];
        let a = self.ids[i];
        for &b in &self.candidates[i] {
            if map.values().any(|v| *v == b) {
                continue;
            }
            let mut compatible = true;
            for (&x, &y) in map.iter() {
                let qb = self.query.bond_between(a, x);
                let eb = self.entry.bond_between(b, y);
                match (qb, eb) {
                    (None, None) => {}
                    (Some(q), Some(e)) => {
                        if self.query.bond_is_aromatic(q) != self.entry.bond_is_aromatic(e) {
                            compatible = false;
                            break;
                        }
                        if self.mode == 0
                            && self
                                .query
                                .bond(q)
                                .expect("bond indices come from this topology")
                                .order()
                                != self
                                    .entry
                                    .bond(e)
                                    .expect("bond indices come from this topology")
                                    .order()
                        {
                            compatible = false;
                            break;
                        }
                    }
                    _ => {
                        compatible = false;
                        break;
                    }
                }
            }
            if compatible {
                map.insert(a, b);
                if self.visit(depth + 1, map, states)? {
                    return Ok(true);
                }
                map.remove(&a);
            }
        }
        Ok(false)
    }
}
fn stereo_matches(
    query: &Topology,
    entry: &Topology,
    map: &BTreeMap<AtomIndex, AtomIndex>,
) -> bool {
    if query.stereo_elements().count() != entry.stereo_elements().count() {
        return false;
    }
    let carrier = |c: StereoCarrier| match c {
        StereoCarrier::Atom(a) => StereoCarrier::Atom(map[&a]),
        x => x,
    };
    for (_, element) in query.stereo_elements() {
        let matched =
            entry
                .stereo_elements()
                .any(|(_, other)| match (&element.kind, &other.kind) {
                    (StereoElementKind::Tetrahedral(a), StereoElementKind::Tetrahedral(b))
                        if map[&a.center] == b.center =>
                    {
                        let mut permutation = Vec::new();
                        for c in &a.carriers {
                            match b.carriers.iter().position(|x| *x == carrier(*c)) {
                                Some(i) => permutation.push(i),
                                None => return false,
                            }
                        }
                        let odd = (0..permutation.len())
                            .flat_map(|i| (i + 1..permutation.len()).map(move |j| (i, j)))
                            .filter(|&(i, j)| permutation[i] > permutation[j])
                            .count()
                            % 2
                            == 1;
                        match (a.orientation, b.orientation) {
                            (Some(x), Some(y)) => (x == y) != odd,
                            (None, None) => true,
                            _ => false,
                        }
                    }
                    (StereoElementKind::DoubleBond(a), StereoElementKind::DoubleBond(b)) => {
                        let (left, right) = if map[&a.left] == b.left && map[&a.right] == b.right {
                            (b.left_carrier, b.right_carrier)
                        } else if map[&a.left] == b.right && map[&a.right] == b.left {
                            (b.right_carrier, b.left_carrier)
                        } else {
                            return false;
                        };
                        let odd =
                            (carrier(a.left_carrier) != left) ^ (carrier(a.right_carrier) != right);
                        match (a.orientation, b.orientation) {
                            (Some(x), Some(y)) => (x == y) != odd,
                            (None, None) => true,
                            _ => false,
                        }
                    }
                    // Swapping the ends keeps an allene's handedness; a
                    // reference on the other substituent of one end
                    // inverts it.
                    (StereoElementKind::Allene(a), StereoElementKind::Allene(b))
                        if map[&a.center] == b.center =>
                    {
                        let (left, right) = if map[&a.left] == b.left && map[&a.right] == b.right {
                            (b.left_carrier, b.right_carrier)
                        } else if map[&a.left] == b.right && map[&a.right] == b.left {
                            (b.right_carrier, b.left_carrier)
                        } else {
                            return false;
                        };
                        let odd =
                            (carrier(a.left_carrier) != left) ^ (carrier(a.right_carrier) != right);
                        match (a.orientation, b.orientation) {
                            (Some(x), Some(y)) => (x == y) != odd,
                            (None, None) => true,
                            _ => false,
                        }
                    }
                    _ => false,
                });
        if !matched {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests;
