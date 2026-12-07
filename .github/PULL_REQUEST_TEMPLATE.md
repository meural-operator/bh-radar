## Summary

<!-- Briefly describe what this PR changes and why. -->

## Checklist

- [ ] `cargo fmt --all --check` passes
- [ ] `cargo clippy --workspace --all-targets -- -D warnings` passes (`0` warnings)
- [ ] `cargo doc --workspace --no-deps` builds cleanly
- [ ] `cargo test --workspace` passes offline (`13/13`+ tests)
- [ ] `bh-radar self-test` and `bh-radar sxt-benchmark` pass
- [ ] If mathematical or spectral-timing operators changed, independent SciPy checks (`verification/verify_bh_independent.py`) were verified
- [ ] Zero external C/C++/Fortran/OpenSSL runtime dependencies or hardcoded local paths introduced
