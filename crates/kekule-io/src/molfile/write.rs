//! Molfile CTAB writing: prepare one record, then render it as V2000 or V3000.
use std::io::Write;

use kekule_core::structure::{AsStructureView, Structure, StructureView};
use kekule_core::topology::Topology;

use crate::formats::write_policy::{
    check_geometry_state, check_topology_properties, MOLFILE_WRITE,
};
use crate::molfile::MolfileVersion;
use kekule_core::diagnostics::{Carries, StatePolicies};
use kekule_core::diagnostics::{
    DiagnosticKind, Format, FormatError, UnrepresentablePolicy, WriteReport,
};

mod record;
mod stereo;
mod v2000;
mod v3000;

use record::MolfileRecord;

/// Connection-table version a Molfile or SDF writer emits.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum MolfileWriteVersion {
    /// V2000 when it can represent the content, otherwise V3000. Only a
    /// [`DiagnosticKind::Unsupported`] failure promotes; any other failure is
    /// returned as is.
    #[default]
    Auto,
    /// Fixed-width V2000, failing on content it cannot represent.
    V2000,
    /// Free-format V3000, with records continued past 80 columns.
    V3000,
}

/// Options of Molfile writing; the default writes
/// [`MolfileWriteVersion::Auto`], leaves out occupancies, B factors, times,
/// and MD steps, and fails on other content a Molfile cannot carry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MolfileWriteOptions {
    /// Connection-table version to emit.
    pub version: MolfileWriteVersion,
    /// A structure's periodic cell, which a Molfile cannot carry; by default a
    /// structure with a cell fails to write.
    pub cell: UnrepresentablePolicy,
    /// The velocities and forces of a geometry or structure, which a Molfile
    /// cannot carry. By default writing a structure with either fails.
    pub geometry_metadata: UnrepresentablePolicy,
    /// Occupancies, B factors, and a geometry's time and MD step, which a Molfile
    /// cannot carry: records of where a geometry comes from that leave its
    /// atoms and positions as they are. By default the writer leaves them out
    /// and the report names each; [`UnrepresentablePolicy::Fail`] refuses
    /// them.
    pub annotations: UnrepresentablePolicy,
    /// A structure's per-atom and own properties, its topology's
    /// properties, and the properties and columns of a geometry's set, which
    /// a Molfile cannot carry; by default a structure with any fails to
    /// write.
    pub properties: UnrepresentablePolicy,
}

impl Default for MolfileWriteOptions {
    fn default() -> Self {
        Self {
            version: MolfileWriteVersion::Auto,
            cell: UnrepresentablePolicy::Fail,
            geometry_metadata: UnrepresentablePolicy::Fail,
            annotations: UnrepresentablePolicy::Omit,
            properties: UnrepresentablePolicy::Fail,
        }
    }
}

impl MolfileWriteOptions {
    /// The policies of a record whose format carries `carries`.
    pub(crate) const fn state_policies(&self, carries: Carries) -> StatePolicies {
        StatePolicies {
            carries,
            geometry_metadata: self.geometry_metadata,
            annotations: self.annotations,
            properties: self.properties,
            cell: self.cell,
        }
    }
}

/// What one Molfile CTAB describes: a coordinate-free topology written with
/// zero coordinates, or a structure, with the title written on its first
/// header line.
///
/// Convert from `&Topology` or `&Structure`, or build one with
/// [`Self::topology`] or [`Self::structure`], which accepts any borrowed
/// structure view. Specified stereo requires coordinates. The writer never
/// invents stereo from an unasserted drawing and never hides a conflict
/// between coordinates and assertions.
///
/// ```
/// use kekule::molfile::{self, MolfileSource};
/// let ethanol = kekule::smiles::read("CCO")?;
/// let source = MolfileSource::topology(&ethanol).with_title("ethanol");
/// let (text, _) = molfile::write(source)?;
/// assert_eq!(molfile::read_record(&text)?.title, "ethanol");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone, Copy)]
pub struct MolfileSource<'a> {
    content: MolfileContent<'a>,
    pub(crate) title: &'a str,
}

#[derive(Debug, Clone, Copy)]
enum MolfileContent<'a> {
    Topology(&'a Topology),
    /// A structure snapshot, written with its coordinates in angstroms.
    Structure(StructureView<'a>),
}

impl<'a> MolfileSource<'a> {
    /// A coordinate-free topology, written with zero coordinates.
    pub const fn topology(topology: &'a Topology) -> Self {
        Self {
            content: MolfileContent::Topology(topology),
            title: "",
        }
    }

    /// A structure, geometry of a structure set, or trajectory frame.
    pub fn structure(structure: &'a (impl AsStructureView + ?Sized)) -> Self {
        Self {
            content: MolfileContent::Structure(structure.as_structure_view()),
            title: "",
        }
    }

    /// This source with a title.
    ///
    /// The text written on the first header line. Writing fails for a title
    /// spanning lines.
    #[must_use]
    pub const fn with_title(mut self, title: &'a str) -> Self {
        self.title = title;
        self
    }
}

impl<'a> From<&'a Topology> for MolfileSource<'a> {
    fn from(topology: &'a Topology) -> Self {
        Self::topology(topology)
    }
}

impl<'a> From<StructureView<'a>> for MolfileSource<'a> {
    fn from(view: StructureView<'a>) -> Self {
        Self {
            content: MolfileContent::Structure(view),
            title: "",
        }
    }
}

impl<'a> From<&'a Structure> for MolfileSource<'a> {
    fn from(structure: &'a Structure) -> Self {
        Self::structure(structure)
    }
}

/// See [`crate::molfile::write`].
pub(crate) fn write_molfile<'a>(
    source: impl Into<MolfileSource<'a>>,
    options: MolfileWriteOptions,
) -> Result<(String, WriteReport), FormatError> {
    let source = source.into();
    if source.title.contains(['\r', '\n']) {
        return Err(MOLFILE_WRITE
            .unsupported("The title contains a line break.")
            .with_detail(kekule_core::diagnostics::FormatErrorDetail::Title));
    }
    match source.content {
        MolfileContent::Topology(topology) => {
            let omitted = check_topology_properties(Format::Molfile, topology, options.properties)?;
            let text = render_topology(
                &MolfileRecord::topology(topology)?,
                source.title,
                options.version,
            )?;
            Ok((text, omitted.into_iter().collect()))
        }
        MolfileContent::Structure(structure) => {
            let omitted = check_geometry_state(
                Format::Molfile,
                structure,
                options.state_policies(Carries::POSITIONS),
            )?;
            let text = render_structure(structure, source.title, options.version)?;
            Ok((text, omitted.into_iter().collect()))
        }
    }
}

pub(crate) fn write_molfile_to<'a>(
    writer: &mut impl Write,
    source: impl Into<MolfileSource<'a>>,
    options: MolfileWriteOptions,
) -> Result<WriteReport, FormatError> {
    let (text, report) = write_molfile(source, options)?;
    writer
        .write_all(text.as_bytes())
        .map_err(|error| MOLFILE_WRITE.io(error))?;
    Ok(report)
}

fn render_topology(
    record: &MolfileRecord<'_>,
    title: &str,
    version: MolfileWriteVersion,
) -> Result<String, FormatError> {
    match version {
        MolfileWriteVersion::V2000 => v2000::render(record, title),
        MolfileWriteVersion::V3000 => v3000::render(record, title),
        MolfileWriteVersion::Auto => match v2000::render(record, title) {
            Err(error) if is_representational(&error) => v3000::render(record, title),
            rendered => rendered,
        },
    }
}

/// Renders one structure CTAB with an SDF or Molfile title.
pub(crate) fn render_structure(
    structure: StructureView<'_>,
    title: &str,
    version: MolfileWriteVersion,
) -> Result<String, FormatError> {
    match version {
        MolfileWriteVersion::V2000 => v2000::render(
            &MolfileRecord::structure(structure, MolfileVersion::V2000)?,
            title,
        ),
        MolfileWriteVersion::V3000 => v3000::render(
            &MolfileRecord::structure(structure, MolfileVersion::V3000)?,
            title,
        ),
        MolfileWriteVersion::Auto => {
            // Size and enhanced stereo are known before any stereo projection,
            // so content V2000 cannot hold skips the V2000 attempt entirely.
            let topology = structure.topology();
            let fits = v2000::check_capacity(
                topology.atom_count(),
                topology.bond_count(),
                topology.stereo_groups().next().is_some(),
            );
            if fits.is_ok() {
                match render_structure(structure, title, MolfileWriteVersion::V2000) {
                    Err(error) if is_representational(&error) => {}
                    rendered => return rendered,
                }
            }
            // The fallback rebuilds its stereo projection from the V3000
            // coordinates rather than reusing a rounded V2000 drawing.
            render_structure(structure, title, MolfileWriteVersion::V3000)
        }
    }
}

/// Only a format limit promotes Auto to V3000; any other failure would
/// recur in V3000 and is reported as V2000 found it.
fn is_representational(error: &FormatError) -> bool {
    error.kind() == DiagnosticKind::Unsupported
}
