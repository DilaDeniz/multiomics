//! Input file access shared by every text parser.
//!
//! Plain files are memory-mapped; gzip / bgzip files (`.vcf.gz`, `.bed.gz`, …)
//! are detected by magic bytes — not by extension — and decompressed into memory.

use std::io::Read;
use std::ops::Deref;
use std::path::Path;

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;
use memmap2::Mmap;

const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];

/// Contents of an input file, dereferencing to `&[u8]`.
pub enum InputData {
    Mapped(Mmap),
    Decompressed(Vec<u8>),
}

impl Deref for InputData {
    type Target = [u8];

    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            InputData::Mapped(m) => m,
            InputData::Decompressed(v) => v,
        }
    }
}

/// Open `path`, transparently decompressing gzip and multi-member bgzip.
pub fn open_input(path: &Path) -> Result<InputData> {
    let file = std::fs::File::open(path)
        .with_context(|| format!("Cannot open file '{}'", path.display()))?;

    // SAFETY: input files are not modified while this process holds the map.
    let mmap = unsafe { Mmap::map(&file) }
        .with_context(|| format!("Cannot mmap file '{}'", path.display()))?;

    if mmap.starts_with(&GZIP_MAGIC) {
        let mut out = Vec::with_capacity(mmap.len().saturating_mul(4));
        MultiGzDecoder::new(&mmap[..])
            .read_to_end(&mut out)
            .with_context(|| format!("Corrupt or truncated gzip file '{}'", path.display()))?;
        return Ok(InputData::Decompressed(out));
    }

    #[cfg(unix)]
    let _ = mmap.advise(memmap2::Advice::Sequential);
    Ok(InputData::Mapped(mmap))
}

/// Read at most `limit` (decompressed) bytes from the start of `path`.
///
/// Used for format sniffing, where decompressing a whole-genome file would be wasteful.
pub fn read_head(path: &Path, limit: usize) -> Result<Vec<u8>> {
    let mut file = std::fs::File::open(path)
        .with_context(|| format!("Cannot open file '{}'", path.display()))?;
    let mut magic = Vec::with_capacity(2);
    file.by_ref().take(2).read_to_end(&mut magic)?;
    let is_gzip = magic == GZIP_MAGIC;
    let chained = std::io::Cursor::new(magic).chain(file);

    let mut out = Vec::new();
    if is_gzip {
        MultiGzDecoder::new(chained)
            .take(limit as u64)
            .read_to_end(&mut out)
            .with_context(|| format!("Corrupt gzip file '{}'", path.display()))?;
    } else {
        chained.take(limit as u64).read_to_end(&mut out)?;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::{write::GzEncoder, Compression};
    use std::io::Write;

    fn gz(data: &[u8]) -> Vec<u8> {
        let mut e = GzEncoder::new(Vec::new(), Compression::fast());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    fn temp(tag: &str, data: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("mo_input_{}_{tag}", std::process::id()));
        std::fs::write(&p, data).unwrap();
        p
    }

    #[test]
    fn plain_gzip_and_multimember_read_identically() {
        let plain = temp("plain", b"line1\nline2\n");
        // bgzip files are a concatenation of gzip members.
        let multi = temp("multi", &[gz(b"line1\n"), gz(b"line2\n")].concat());
        assert_eq!(&open_input(&plain).unwrap()[..], b"line1\nline2\n");
        assert_eq!(&open_input(&multi).unwrap()[..], b"line1\nline2\n");
        assert_eq!(read_head(&multi, 8).unwrap(), b"line1\nli");
        assert_eq!(read_head(&plain, 3).unwrap(), b"lin");
        let _ = std::fs::remove_file(plain);
        let _ = std::fs::remove_file(multi);
    }

    #[test]
    fn truncated_gzip_is_an_error_not_silent_data_loss() {
        let mut data = gz(&b"some reasonably long content\n".repeat(50));
        data.truncate(data.len() - 6);
        let p = temp("trunc", &data);
        assert!(open_input(&p).is_err());
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn empty_file_is_empty() {
        let p = temp("empty", b"");
        assert!(open_input(&p).unwrap().is_empty());
        assert!(read_head(&p, 10).unwrap().is_empty());
        let _ = std::fs::remove_file(p);
    }
}
