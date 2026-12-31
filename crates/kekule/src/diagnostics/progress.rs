use std::fmt;
use std::sync::Arc;

/// How far one long operation has come: [`Self::completed`] units of
/// [`Self::total`], in the unit the operation names, such as tautomers found
/// or bytes scanned, and the [`Self::items`] done so far where that unit is
/// not the items themselves, such as frames indexed.
///
/// An operation whose work is not known in advance, such as an iteration
/// that may converge early, states a bound it may end below. Its counts
/// never decrease and `completed` never exceeds `total`.
///
/// ```
/// use kekule::diagnostics::Progress;
///
/// // 4096 of 16384 bytes scanned, 12 frames indexed.
/// let progress = Progress { items: Some(12), ..Progress::new(4096, 16384) };
/// assert_eq!(progress.completed * 4, progress.total);
/// assert_eq!(Progress::new(3, 2).total, 3);
/// ```
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct Progress {
    /// Units done so far.
    pub completed: u64,
    /// Units in all, never below [`Self::completed`].
    pub total: u64,
    /// Whole items done so far, when the operation counts units of
    /// something else; `None` otherwise.
    pub items: Option<u64>,
}

impl Progress {
    /// `completed` units of `total`, without items; a `total` below
    /// `completed` is raised to it.
    pub const fn new(completed: u64, total: u64) -> Self {
        Self {
            completed,
            total: if total < completed { completed } else { total },
            items: None,
        }
    }

    /// The progress of `completed` units of `total`, counted as `usize`.
    #[doc(hidden)]
    pub fn of(completed: usize, total: usize) -> Self {
        let wide = |count: usize| u64::try_from(count).unwrap_or(u64::MAX);
        Self::new(wide(completed), wide(total))
    }
}

/// A host's callback that follows a long operation's [`Progress`].
///
/// An operation that takes one in its options calls it before its first
/// unit of work and as units complete, one call at a time, possibly from
/// the threads doing the work. It should be cheap, such as storing atomics a
/// progress bar reads.
///
/// Clones share one callback. Equality is identity: clones are equal, while
/// two separately constructed callbacks are not, whatever they do.
///
/// ```
/// use std::sync::atomic::{AtomicU64, Ordering};
/// use std::sync::Arc;
/// use kekule::diagnostics::{Progress, ProgressCallback};
///
/// let completed = Arc::new(AtomicU64::new(0));
/// let seen = Arc::clone(&completed);
/// let callback = ProgressCallback::new(move |progress: Progress| {
///     seen.store(progress.completed, Ordering::Relaxed);
/// });
/// callback.report(Progress::new(3, 10));
/// assert_eq!(completed.load(Ordering::Relaxed), 3);
/// ```
#[derive(Clone)]
pub struct ProgressCallback {
    callback: Arc<dyn Fn(Progress) + Send + Sync>,
}

impl ProgressCallback {
    /// A callback that passes each [`Progress`] to `callback`.
    pub fn new(callback: impl Fn(Progress) + Send + Sync + 'static) -> Self {
        Self {
            callback: Arc::new(callback),
        }
    }

    /// Passes `progress` to the callback; for long operations outside this
    /// crate, which keep the calls one at a time and their counts
    /// nondecreasing.
    pub fn report(&self, progress: Progress) {
        (self.callback)(progress);
    }

    /// Reports `progress` to `callback`, which is `None` for an operation
    /// whose caller follows no progress.
    #[inline]
    #[doc(hidden)]
    pub fn report_to(callback: Option<&Self>, progress: Progress) {
        if let Some(callback) = callback {
            callback.report(progress);
        }
    }
}

impl fmt::Debug for ProgressCallback {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str("ProgressCallback")
    }
}

impl PartialEq for ProgressCallback {
    fn eq(&self, other: &Self) -> bool {
        Arc::ptr_eq(&self.callback, &other.callback)
    }
}

impl Eq for ProgressCallback {}

// Kekule only calls the callback, so a panic inside it cannot leave Kekule
// state broken, and options holding one stay unwind safe as they were
// without one.
impl std::panic::UnwindSafe for ProgressCallback {}
impl std::panic::RefUnwindSafe for ProgressCallback {}
