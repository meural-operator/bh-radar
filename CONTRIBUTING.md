# Contributing to `bh-radar`

Thank you for your interest in contributing to `bh-radar`!

## Prerequisites & Toolchain

- **Rust MSRV**: `1.88` or newer (`rustup` via [https://rustup.rs](https://rustup.rs)) with `rustfmt` and `clippy`.
- **Zero External C/Fortran Policy**: `bh-radar` builds into a standalone pure-Rust binary with zero external C/C++/Fortran scientific libraries (`cfitsio`, `heasoft`, `xspec`, `glog`, `pil`, `gfortran`, `lapack`, OpenSSL).

## Development & Verification Workflow

1. **Formatting & Strict Linting**
   ```bash
   cargo fmt --all --check
   cargo clippy --workspace --all-targets -- -D warnings
   cargo doc --workspace --no-deps
   ```
2. **Offline Unit & Synthetic-Truth Tests** (no external observation data required)
   ```bash
   cargo test --workspace
   cargo run --release -p bh-cli -- self-test
   cargo run --release -p bh-cli -- sxt-benchmark
   ```
3. **Optional Real OGIP ARF & Archival Catalog Verification**
   ```bash
   BH_RADAR_TEST_ARF=/path/to/sxt.arf cargo test --workspace
   bh-radar catalog-run --data-root /path/to/astrosat/data --output-dir ./results
   python3 verification/verify_bh_independent.py --results-dir ./results --output ./verification/reports/bh_verification_audit.json
   ```

## Pull Request Guidelines

- Keep changes focused and well-tested; add unit or deterministic synthetic-truth tests covering new physical models, timing estimators, or edge cases.
- Preserve deterministic numerical output across thread counts and maintain strict nesting guarantees whenever adding spectral model components (e.g., reflection, cyclotron absorption).
- Document any physical approximations, calibration priors, or literature references clearly alongside changes to `bh-core`.
