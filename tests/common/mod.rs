//! Helpers shared by the integration tests. Each test binary compiles this
//! module and uses only part of it.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

/// The committed fixtures.
pub fn fixtures() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures")
}

/// A path in cargo's scratch directory for integration tests.
pub fn tmp(name: &str) -> PathBuf {
    Path::new(env!("CARGO_TARGET_TMPDIR")).join(name)
}

/// Relative difference, guarded against zero.
pub fn rel(a: f64, b: f64) -> f64 {
    let d = a.abs().max(b.abs()).max(1e-12);
    (a - b).abs() / d
}
