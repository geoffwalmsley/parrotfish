//! Parallel evaluation, with the `parallel` feature on native targets: rayon's thread pool. On
//! wasm32, or without the feature, the same functions run in order on the calling thread.
//!
//! Only pure evaluations run in parallel (the GA's fitness, `ELEFAN`'s cells): they draw no
//! random numbers and share nothing mutable, and their results are put back in their order, so
//! a parallel run gives the sequential run's results bit for bit (TECHNICAL.md, "Performance").

/// How a fit evaluates its independent parts: in order, or in batches through [`map`]. The
/// public functions take [`Evaluation::default`]; the tests compare the two.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Evaluation {
    Sequential,
    Parallel,
}

impl Default for Evaluation {
    /// `Parallel` where [`map`] runs in parallel, `Sequential` otherwise.
    fn default() -> Self {
        if PARALLEL {
            Self::Parallel
        } else {
            Self::Sequential
        }
    }
}

/// Whether [`map`] runs on rayon's thread pool: the `parallel` feature on a native target.
pub(crate) const PARALLEL: bool = cfg!(all(feature = "parallel", not(target_arch = "wasm32")));

/// `items.iter().map(f).collect()`, on rayon's thread pool when [`PARALLEL`]: the results are
/// in the order of `items` either way.
pub(crate) fn map<T, R, F>(items: &[T], f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync + Send,
{
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        use rayon::prelude::*;
        items.par_iter().map(f).collect()
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        items.iter().map(f).collect()
    }
}

/// How many items [`map`] should get at a time to keep the pool busy: a few per thread (1
/// without [`PARALLEL`]).
pub(crate) fn batch_size() -> usize {
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    {
        4 * rayon::current_num_threads()
    }
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    {
        1
    }
}
