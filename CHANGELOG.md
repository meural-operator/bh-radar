# Changelog

All notable changes to `bh-radar` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-07

### Added
- **2-crate pure-Rust workspace (`bh-core`, `bh-cli`)**: Zero external C/C++/Fortran/CFITSIO/HEASoft/XSPEC dependencies, built atop pinned `astrosat-fits` from `astrosat-rs`.
- **Unified OGIP telemetry ingestion (`bh-core::ingest`)**: Calibrated LAXPC Level-2 `.evn` (Format A & B) event streams with anode-layer mapping, OGIP Type-I `.spec`/`.pha` + shifted background spectra, sparse compressed `.rmf`/`.rsp` matrices, and separate `.arf` (`SPECRESP`) effective-area support for AstroSat SXT (`0.3–7 keV`).
- **Deadtime-corrected Fourier timing & dual-unit cospectra (`bh-core::timing`)**: Sub-band thinned Zhang et al. (1995) deadtime noise modeling (`tau_d = 43 us`), `LAXPC10 x LAXPC20` deadtime-free cross-detector cospectra (`587x–1,630x` empirical noise suppression), high-resolution coherent spin scanner (`Q_eff`, `Z_2^2`), empirical high-frequency noise uncertainty propagation with honest `3-sigma` RMS upper limits, and GTI-by-GTI dynamical tracking.
- **Multi-Lorentzian QPO decomposition (`bh-core::lorentzian`)**: Automated 2-BLN continuum + fundamental Type-C QPO + second harmonic + sub-harmonic decomposition with exact `Delta chi^2`, quality factor `Q`, fractional RMS, and `1-sigma` covariance errors.
- **Symmetrized cross-unit Fourier lag tomography (`bh-core::lags`)**: Efficiency-normalized symmetrized cross-unit lags cancelling intra-detector deadtime crosstalk and inter-unit clock skew identically, deadtime-free dual-unit Vaughan–Nowak intrinsic coherence, energy-resolved RMS (`3–50 keV`), centroid-tracked QPO & harmonic lag–energy spectra, and exact Stella–Vietri Kerr Lense–Thirring radius inversion.
- **Tri-instrument `0.3–150 keV` forward-folding spectroscopy (`bh-core::spectrum`)**: Simultaneous `SXT + LAXPC + CZTI` forward-folding with Jacobi-equilibrated box-constrained Levenberg–Marquardt optimization, `phabs`, 10-point Gauss–Legendre `diskbb`, `powerlaw`, `cutoffpl`, strictly nested Klein–Nishina semi-infinite slab Compton reflection + redshifted asymmetric Fe K-alpha, `highecut x gabs` pulsar cyclotron model, per-instrument cross-normalizations, and CGS flux integration.
- **Real-flight pulse-phase-resolved cyclotron spectroscopy (`bh-core::phase_spec`)**: Blind 3-stage `(f_0, f_dot)` orbital-Doppler Rayleigh `Z_2^2` ephemeris refinement, 32-bin energy-resolved pulse profiles, and 5-bin pulse-phase CRSF fitting with exact 3-dof F-test significance and surface magnetic field inference (recovering Cen X–3's `27.54 +/- 0.78 keV` falling-wing CRSF at `7.18 sigma`).
- **Autonomous physics classifier & CLI (`bh-core::classifier`, `bh-cli`)**: Explainable 6/6 compact-object and accretion-state classification with automated Layer-1 faint-source advisory, deterministic `self-test`, `sxt-benchmark`, single-target `analyze`, and batch `catalog-run` (alias `catalog`) subcommands.
- **Verification & documentation**: 13 offline unit and synthetic-truth tests, standalone Python/SciPy verification script (`verification/verify_bh_independent.py`), and full flagship technical report (`docs/technical_report.md`) with six 300-DPI figures.
