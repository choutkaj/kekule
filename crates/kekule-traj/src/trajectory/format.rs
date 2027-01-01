use kekule_core::named_enum;

/// Stable identity for a trajectory file format.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum TrajectoryFormat {
    /// Multi-frame extended XYZ text.
    Xyz,
    /// CHARMM/NAMD/LAMMPS binary DCD.
    Dcd,
    /// GROMACS compressed XTC.
    Xtc,
    /// GROMACS full-precision TRR.
    Trr,
}

named_enum! {
    /// The conventional upper-case format name, such as `XYZ`.
    TrajectoryFormat, "trajectory format", {
        Xyz => "XYZ",
        Dcd => "DCD",
        Xtc => "XTC",
        Trr => "TRR",
    }
}
