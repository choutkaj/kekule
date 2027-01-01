// The provenance fixtures are shared with the formats integration binary,
// which reads the same file as `support::provenance`.
#[path = "../../tests/support/provenance.rs"]
mod provenance_fixtures;

mod provenance;
mod restore;
mod versions;
