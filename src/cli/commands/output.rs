use anyhow::{Context, Result, ensure};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

fn resolved(path: &Path) -> io::Result<PathBuf> {
    match path.canonicalize() {
        Ok(path) => Ok(path),
        Err(error) if error.kind() == io::ErrorKind::NotFound => {
            let parent = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            let name = path.file_name().ok_or(error)?;
            Ok(parent.canonicalize()?.join(name))
        }
        Err(error) => Err(error),
    }
}

pub(super) fn check_paths<'a>(
    outputs: impl IntoIterator<Item = &'a Path>,
    inputs: impl IntoIterator<Item = &'a Path>,
) -> Result<()> {
    let mut destinations = Vec::new();
    for output in outputs {
        let path =
            resolved(output).with_context(|| format!("resolve output {}", output.display()))?;
        let handle = same_file::Handle::from_path(&path).ok();
        ensure!(
            !destinations.iter().any(
                |(other, existing)| other == &path || (handle.is_some() && existing == &handle)
            ),
            "output path collision: {}",
            output.display()
        );
        destinations.push((path, handle));
    }
    for input in inputs {
        if destinations.is_empty() {
            break;
        }
        let path = resolved(input).unwrap_or_else(|_| input.to_owned());
        let handle = same_file::Handle::from_path(&path).ok();
        ensure!(
            !destinations.iter().any(
                |(other, existing)| other == &path || (handle.is_some() && existing == &handle)
            ),
            "output would overwrite input {}",
            input.display()
        );
    }
    Ok(())
}

pub(super) struct FileWrites<'a> {
    file: &'a mut std::fs::File,
    elapsed: Option<&'a mut Duration>,
}

impl Write for FileWrites<'_> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if let Some(elapsed) = &mut self.elapsed {
            let start = Instant::now();
            let result = self.file.write(buf);
            **elapsed += start.elapsed();
            result
        } else {
            self.file.write(buf)
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        self.file.flush()
    }
}

pub(super) fn write_atomic<T>(
    path: &Path,
    write: impl FnOnce(&mut BufWriter<FileWrites<'_>>) -> Result<T>,
) -> Result<T> {
    write_atomic_measured(path, false, write).map(|(value, _)| value)
}

pub(super) fn write_atomic_measured<T>(
    path: &Path,
    measure: bool,
    write: impl FnOnce(&mut BufWriter<FileWrites<'_>>) -> Result<T>,
) -> Result<(T, Duration)> {
    let destination = resolved(path)?;
    let mut temporary =
        tempfile::NamedTempFile::new_in(destination.parent().context("output has no parent")?)
            .with_context(|| format!("create temporary output for {}", path.display()))?;
    let mut elapsed = Duration::ZERO;
    let value = {
        let file = FileWrites {
            file: temporary.as_file_mut(),
            elapsed: measure.then_some(&mut elapsed),
        };
        let mut out = BufWriter::with_capacity(1024 * 1024, file);
        let value = write(&mut out)?;
        out.flush()?;
        value
    };
    temporary
        .persist(&destination)
        .with_context(|| format!("publish output {}", path.display()))?;
    Ok((value, elapsed))
}
