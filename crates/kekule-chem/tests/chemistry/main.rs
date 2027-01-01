//! Molecular graph construction, editing, and identity; chemical perception,
//! hydrogens, and stereochemistry.

#[path = "../support/mod.rs"]
mod support;

mod aromaticity;
mod cip;
mod coordinate_stereo;
mod cumulated_chains;
mod cumulene_stereo;
mod descriptors;
mod editor;
mod eeq_graph;
mod enhanced_stereo;
mod gasteiger;
mod hybridization;
mod hydrogen_round_trips;
mod hydrogens;
mod identity;
mod perception;
mod preparation;
mod resonance;
mod rings;
mod rotatable_bonds;
mod standardization;
mod stereo_cleanup;
mod stereo_edits;
mod stereo_marks;
mod tautomers;
mod valence;
