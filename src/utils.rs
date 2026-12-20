use anyhow::{ensure, Context, Result};
use flate2::read::MultiGzDecoder;
use std::{
    fs::{self, File},
    io::{BufRead, BufReader, Read},
    path::{Path, PathBuf},
};
use tempfile::NamedTempFile;

pub fn reader(path: &str) -> Result<impl BufRead> {
    let f = File::open(path).with_context(|| format!("Opening {path}"))?;
    ensure!(f.metadata()?.is_file(), "Expected a regular file: {path}");
    let input: Box<dyn Read> = if path.to_ascii_lowercase().ends_with(".gz") {
        Box::new(MultiGzDecoder::new(f))
    } else {
        Box::new(f)
    };
    Ok(BufReader::with_capacity(256 * 1024, input))
}

pub struct Output {
    pub file: NamedTempFile,
    path: PathBuf,
}

impl Output {
    pub fn new(path: String, inputs: &[&str]) -> Result<Self> {
        let path = PathBuf::from(path);
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        match fs::symlink_metadata(&path) {
            Ok(meta) => {
                ensure!(
                    meta.is_file(),
                    "Refusing non-regular output {}",
                    path.display()
                );
                for input in inputs {
                    ensure!(
                        fs::canonicalize(input)? != fs::canonicalize(&path)?,
                        "Output would replace input {input}"
                    );
                    #[cfg(unix)]
                    {
                        use std::os::unix::fs::MetadataExt;
                        let other = fs::metadata(input)?;
                        ensure!(
                            (meta.dev(), meta.ino()) != (other.dev(), other.ino()),
                            "Output aliases input {input}"
                        );
                    }
                }
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => (),
            Err(e) => return Err(e.into()),
        }
        Ok(Self {
            file: NamedTempFile::new_in(dir)?,
            path,
        })
    }
    pub fn publish(self) -> Result<()> {
        self.file
            .persist(&self.path)
            .with_context(|| format!("Publishing {}", self.path.display()))?;
        Ok(())
    }
}
