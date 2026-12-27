//! UFF parameters, energies and gradients, in RDKit's units.
//!
//! All components of the input form one structure, so pairs in different
//! components interact. Values are reported in kcal/mol and Å, the units the
//! reference reports natively, so that neither side rescales the other.

use std::sync::Arc;

use kekule::diagnostics::ErrorChain;
use kekule::structure::{Positions, Structure};
use kekule::topology::{InstanceAtomId, Topology, TopologyBuilder};
use kekule::units::{Quantity, NANOMETER};
use kekule_mm::MmPotential;
use kekule_potentials::ComponentKey;
use serde_json::json;

use crate::input::Component;
use crate::{Facts, Failure};

const KCAL: f64 = 4.184;
const ANGSTROMS_PER_NM: f64 = 10.0;

pub(super) fn facts(components: &[Component], facts: &mut Facts) -> Result<(), Failure> {
    let mut builder = TopologyBuilder::new();
    let mut coordinates = Vec::with_capacity(components.len());
    for component in components {
        let positions = component
            .positions
            .as_ref()
            .ok_or_else(|| Failure::new("request", "UFF needs coordinates"))?;
        // Positions are stored in nm.
        coordinates.push(positions.values().into_value());
        let definition = builder
            .add_molecule_definition(component.molecule.clone())
            .map_err(|e| Failure::new("topology", e))?;
        builder
            .add_instance(definition)
            .map_err(|e| Failure::new("topology", e))?;
    }
    let topology: Arc<Topology> =
        Arc::new(builder.build().map_err(|e| Failure::new("topology", e))?);
    // Instances were added in component order.
    let source = |atom: InstanceAtomId| components[atom.instance().index()].atom(atom.atom());
    let points = topology
        .atom_ids()
        .iter()
        .map(|atom| coordinates[atom.instance().index()][atom.atom().index()])
        .collect::<Vec<_>>();
    let structure = Structure::new(
        Arc::clone(&topology),
        Positions::new(Quantity::new(points, NANOMETER))
            .map_err(|e| Failure::new("topology", e))?,
    )
    .map_err(|e| Failure::new("topology", e))?;

    let parameters = kekule_mm::uff::parameterize(structure.as_structure_view())
        .map_err(|e| Failure::new("uff", ErrorChain::new(&e)))?;
    for (atom, kind) in topology.atom_ids().iter().zip(parameters.atom_types()) {
        facts.push(json!([
            "atom",
            source(*atom),
            "uff.vdw",
            [
                kind.vdw_distance().into_value() * ANGSTROMS_PER_NM,
                kind.vdw_depth().into_value() / KCAL
            ]
        ]));
    }
    for bond in parameters.bonds() {
        let mut ends = bond.atoms().map(source);
        ends.sort_unstable();
        facts.push(json!([
            "bond",
            ends[0],
            ends[1],
            "uff.stretch",
            [
                bond.length().into_value() * ANGSTROMS_PER_NM,
                bond.k().into_value() / KCAL / (ANGSTROMS_PER_NM * ANGSTROMS_PER_NM)
            ]
        ]));
    }

    let system = parameters
        .to_mm_system()
        .map_err(|e| Failure::new("uff", ErrorChain::new(&e)))?;
    let potential = MmPotential::new(system);
    let evaluation =
        kekule_potentials::Potential::evaluate(&potential, structure.as_structure_view())
            .map_err(|e| Failure::new("uff", ErrorChain::new(&e)))?;
    let energy = evaluation.energy();
    // Summed by component: a total dominated by a huge van der Waals energy
    // would leave no precision for the bonded energy in a difference.
    let (mut bonded, mut vdw) = (0.0, 0.0);
    for component in energy.components() {
        if *component.key() == ComponentKey::VAN_DER_WAALS {
            vdw += component.energy().into_value();
        } else {
            bonded += component.energy().into_value();
        }
    }
    facts.push(json!(["uff", "bonded", bonded / KCAL]));
    facts.push(json!(["uff", "vdw", vdw / KCAL]));
    let gradient = evaluation.gradient().into_value();
    for (atom, g) in topology.atom_ids().iter().zip(gradient) {
        let scale = KCAL * ANGSTROMS_PER_NM;
        facts.push(json!([
            "atom",
            source(*atom),
            "uff.gradient",
            [g.x / scale, g.y / scale, g.z / scale]
        ]));
    }
    Ok(())
}
