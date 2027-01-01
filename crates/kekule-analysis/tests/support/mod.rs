//! Fixture access shared by the integration test binaries.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

use kekule_core::topology::AtomIndex;

/// Absolute path of a file under `tests/fixtures`.
pub(crate) fn fixture(relative: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../kekule/tests/fixtures")
        .join(relative)
}

/// One chain as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ChainRecord {
    pub(crate) id: kekule_core::topology::ChainIndex,
    pub(crate) label_id: String,
    pub(crate) author_id: Option<String>,
    pub(crate) residues: Vec<kekule_core::topology::ResidueIndex>,
}

/// One residue as its topology view reports it.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct ResidueRecord {
    pub(crate) id: kekule_core::topology::ResidueIndex,
    pub(crate) chain: kekule_core::topology::ChainIndex,
    pub(crate) name: String,
    pub(crate) class: kekule_core::topology::ResidueClass,
    pub(crate) label_comp_id: Option<String>,
    pub(crate) author_comp_id: Option<String>,
    pub(crate) label_seq_id: Option<i32>,
    pub(crate) author_seq_id: Option<String>,
    pub(crate) insertion_code: Option<String>,
    pub(crate) atoms: Vec<AtomIndex>,
}

pub(crate) fn chain_record(chain: kekule_core::topology::ChainView<'_>) -> ChainRecord {
    ChainRecord {
        id: chain.index(),
        label_id: chain.label_id().to_owned(),
        author_id: chain.author_id().map(str::to_owned),
        residues: chain.residues().map(|residue| residue.index()).collect(),
    }
}

pub(crate) fn residue_record(residue: kekule_core::topology::ResidueView<'_>) -> ResidueRecord {
    ResidueRecord {
        id: residue.index(),
        chain: residue.chain().index(),
        name: residue.name().to_owned(),
        class: residue.class(),
        label_comp_id: residue.label_comp_id().map(str::to_owned),
        author_comp_id: residue.author_comp_id().map(str::to_owned),
        label_seq_id: residue.label_seq_id(),
        author_seq_id: residue.author_seq_id().map(str::to_owned),
        insertion_code: residue.insertion_code().map(str::to_owned),
        atoms: residue.atom_indices().to_vec(),
    }
}

/// The thread counts a determinism test compares: one, and several.
pub(crate) const THREAD_COUNTS: [usize; 2] = [1, 4];

/// `work` on a rayon pool of `threads` threads. Without the `parallel`
/// feature the library ignores the pool and runs on the calling thread.
pub(crate) fn on_threads<T: Send>(threads: usize, work: impl FnOnce() -> T + Send) -> T {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a rayon pool")
        .install(work)
}

/// `work` on each of [`THREAD_COUNTS`], checked to give one result, which
/// it returns.
pub(crate) fn same_on_every_thread_count<T: Send + PartialEq + std::fmt::Debug>(
    work: impl Fn() -> T + Send + Sync,
) -> T {
    let [first, rest @ ..] = THREAD_COUNTS;
    let expected = on_threads(first, &work);
    for threads in rest {
        assert_eq!(on_threads(threads, &work), expected, "{threads} threads");
    }
    expected
}

// Test-only re-encoding of focused source fixtures. No chemistry is generated.

/// The messages of `issues`, in order.
pub(crate) fn issue_messages(issues: &[kekule_core::diagnostics::Issue]) -> Vec<String> {
    issues
        .iter()
        .map(|issue| issue.message().to_owned())
        .collect()
}
