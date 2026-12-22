//! Input files held in memory, looked up by the path the parsers ask for.

use std::cell::RefCell;
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::rc::Rc;

use anyhow::{Context, Result};
use flate2::read::MultiGzDecoder;

thread_local! {
    static FILES: RefCell<HashMap<PathBuf, Rc<Vec<u8>>>> = RefCell::default();
}

/// Releases the files when dropped.
pub struct Held;

impl Drop for Held {
    fn drop(&mut self) {
        FILES.with_borrow_mut(HashMap::clear);
    }
}

/// Make `files` available to [`open_input`], decompressing gzip data.
pub fn hold<const N: usize>(files: [(&str, &[u8]); N]) -> Result<Held> {
    let held = Held;
    for (name, data) in files {
        let mut out = Vec::new();
        if data.starts_with(&[0x1f, 0x8b]) {
            MultiGzDecoder::new(data)
                .read_to_end(&mut out)
                .with_context(|| format!("Corrupt or truncated gzip data in the {name}"))?;
        } else {
            out.extend_from_slice(data);
        }
        FILES.with_borrow_mut(|f| f.insert(name.into(), Rc::new(out)));
    }
    Ok(held)
}

/// Stands in for `biomics_core::open_input`.
pub fn open_input(path: &Path) -> Result<Rc<Vec<u8>>> {
    if let Some(data) = FILES.with_borrow(|f| f.get(path).cloned()) {
        return Ok(data);
    }
    // Only the parsers' own tests get here.
    Ok(Rc::new(real_core::open_input(path)?.to_vec()))
}

/// Stands in for `biomics_core::read_head`.
pub fn read_head(path: &Path, limit: usize) -> Result<Vec<u8>> {
    let data = open_input(path)?;
    Ok(data[..data.len().min(limit)].to_vec())
}
