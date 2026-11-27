use anyhow::{Context, Result};

pub(super) fn with_workers<T: Send>(
    count: usize,
    operation: impl FnOnce() -> Result<T> + Send,
) -> Result<T> {
    if count == 0 {
        return operation();
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(count)
        .build()
        .with_context(|| format!("create Rayon pool with {count} workers"))?;
    pool.install(operation)
}
