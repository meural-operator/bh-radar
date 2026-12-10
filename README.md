<p align="center">
  <img src="assets/banner.svg" alt="bh-radar — Autonomous Broadband (0.3–150 keV) AstroSat Compact-Object Spectral-Timing Engine" width="100%">
</p>

<h1 align="center"><code>bh-radar</code></h1>

<p align="center">
  <strong>Autonomous, pure-Rust broadband (0.3–150 keV) black-hole spectral-timing, deadtime-free cross-unit lag tomography, relativistic reflection, and pulse-phase cyclotron spectroscopy engine for ISRO AstroSat.</strong>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25067493"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25067493.svg" alt="DOI"></a>
  <a href="https://github.com/meural-operator/bh-radar/actions/workflows/ci.yml"><img src="https://github.com/meural-operator/bh-radar/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE-MIT"><img src="https://img.shields.io/badge/license-MIT%20%2F%20Apache--2.0-blue.svg" alt="License: MIT OR Apache-2.0"></a>
</p>

---

## Overview

Analyzing ISRO **AstroSat** event lists and OGIP spectra for evolving black-hole transients and accreting pulsars typically involves chaining separate legacy tools (`HEASoft`, `XSPEC`, `LaxpcSoft`, and custom timing scripts) with manual deadtime corrections and instrument-specific workflows.

`bh-radar` implements multi-unit timing, cross-unit Fourier lag tomography, broadband OGIP forward-folding spectroscopy, and phase-resolved cyclotron analysis in a **standalone ~3.7 MB Rust binary** built on [`astrosat-fits`](https://github.com/meural-operator/astrosat-rs), linked only against standard system libraries (`libc`, `libm`, `libgcc_s`) with no C, C++, Fortran, CFITSIO, HEASoft, or XSPEC dependencies:

- **Deadtime-Free Dual-Unit Cospectra:** Pairs sub-band thinned Zhang et al. (1995) single-unit deadtime noise modeling ($\tau_d = 43\ \mu\text{s}$) with Bachetti et al. (2015) `LAXPC10 × LAXPC20` cross-detector cospectra, suppressing high-frequency white-noise bias by **587×–1,630×** while propagating empirical baseline uncertainty to report honest `3σ` RMS upper limits on faint/null sources.
- **Symmetrized Cross-Unit Fourier Lag Tomography:** Computes efficiency-normalized symmetrized cross-unit lags $\frac{1}{2}(\langle S_1 H_2^*\rangle / \bar{N}_{1S}\bar{N}_{2H} + \langle S_2 H_1^*\rangle / \bar{N}_{2S}\bar{N}_{1H})$ with deadtime-free dual-unit Vaughan–Nowak intrinsic coherence $\gamma_{\mathrm{int}}^2$, cancelling **both** intra-detector deadtime crosstalk **and** inter-unit electronics clock skew identically (`< 0.0001 ms` residual), alongside orbit-by-orbit QPO centroid tracking and exact Stella–Vietri Kerr Lense–Thirring precession inversion.
- **Tri-Instrument `0.3–150 keV` OGIP Forward-Folding:** Simultaneously forward-folds **SXT** (`.rmf` + `.arf`, `0.3–7 keV`), **LAXPC** (`3–50 keV`), and **CZTI** (`25–150 keV`) through sparse compressed redistribution matrices using Jacobi-equilibrated Levenberg–Marquardt optimization with exact inverse-Hessian `1σ` covariance errors and free inter-instrument cross-normalizations.
- **Strictly Nested Relativistic Reflection & Pulse-Phase Cyclotron Spectroscopy:** Evaluates Klein–Nishina semi-infinite slab Compton reflection + redshifted asymmetric Fe Kα strictly nested over non-reflection continuums (reporting full `1σ` covariance uncertainties and `>4 keV` degeneracies transparently), alongside 3-stage $(f_0, \dot{f})$ orbital-Doppler ephemeris refinement and 5-bin pulse-phase-resolved `highecut × gabs` cyclotron resonance (CRSF) spectroscopy with exact 3-dof F-test significance.
- **Automated Multi-Target Processing:** Processes **47.8 million archival AstroSat photons** across five compact-object classes (six processing configurations) in **26.7 seconds** on a single workstation with **6/6 automated classification agreement** and no per-target spectral model overrides.

---

## Quickstart

### Prerequisites
Only a Rust toolchain (`rustc >= 1.88` + `cargo` via [rustup.rs](https://rustup.rs)) — **no C/C++/Fortran scientific libraries required**.

### Install (No `sudo` Required)

```bash
git clone https://github.com/meural-operator/bh-radar.git
cd bh-radar

# Installs to $HOME/.local/bin/bh-radar, verifies shared-library linkage, and runs self-test
./scripts/install.sh

# Or build directly with Cargo
cargo build --release -p bh-cli
./target/release/bh-radar self-test
```

---

## CLI Usage

Every subcommand supports `--json` (structured stdout) and `--help`.

<details open>
<summary><strong>Verification, Single-Target Analysis, Tri-Instrument SXT Benchmark &amp; Catalog Runs</strong></summary>

```bash
# 1. Deterministic offline synthetic-truth verification (QPO, Fourier lag, RMF forward-folding)
bh-radar self-test
bh-radar self-test --json

# 2. Controlled tri-instrument SXT (0.7-7 keV, ARF) + LAXPC + CZTI degeneracy benchmark
bh-radar sxt-benchmark --output ./sxt_benchmark.json

# 3. Single-observation dual-unit LAXPC analysis (e.g. Swift J1658.2-4242, ObsID 9000001910)
bh-radar analyze \
  --name "Swift J1658.2-4242" --obsid 9000001910 \
  --laxpc-evn ./data/swift_j1658/lxp20/lxp2level2.evn --unit LXP20 \
  --laxpc2-evn ./data/swift_j1658/lxp10/lxp1level2.evn \
  --laxpc2-rmf ./data/caldb/laxpc/lx10cshp01v1.1.rmf --unit2 LXP10 \
  --laxpc-spec ./data/swift_j1658/lxp20/lxp2level2.spec \
  --laxpc-bkg ./data/swift_j1658/lxp20/lxp2level2back_shifted.spec \
  --laxpc-rmf ./data/caldb/laxpc/lx20cshp01v1.0.rmf \
  --laxpc-emin 4.0 --laxpc-emax 45.0 \
  --output ./swift_j1658_report.json

# 4. Tri-instrument SXT + LAXPC + CZTI joint 0.7-150 keV broadband analysis (or Layer-1 faint mode)
bh-radar analyze \
  --name "GX 339-4" --obsid 9000004222 \
  --laxpc-evn ./data/gx339_4/lxp20/lxp2level2.evn --unit LXP20 \
  --laxpc-spec ./data/gx339_4/lxp20/lxp2level2.spec \
  --laxpc-bkg ./data/gx339_4/lxp20/lxp2level2back_shifted.spec \
  --laxpc-rmf ./data/caldb/laxpc/lx20cshm05v1.0.rmf \
  --czti-pha ./data/gx339_4/czti/gx339_Q0123.pha \
  --czti-rsp ./data/gx339_4/czti/gx339_Q0123.rsp \
  --sxt-pha ./data/gx339_4/sxt/sxt_src.pha \
  --sxt-bkg ./data/gx339_4/sxt/sxt_bkg.pha \
  --sxt-rmf ./data/caldb/sxt/sxt_pc_mat_g0to12.rmf \
  --sxt-arf ./data/caldb/sxt/sxt_pc_excl00_v04.arf \
  --sxt-emin 0.7 --sxt-emax 7.0 \
  --laxpc-emin 4.0 --laxpc-emax 30.0 \
  --czti-emin 25.0 --czti-emax 120.0 \
  --fixed-nh 0.5 \
  --output ./gx339_report.json

# 5. Faint-source LAXPC Layer-1 low-background extraction mode (e.g. Mrk 421)
bh-radar analyze \
  --name "Mrk 421 (Layer-1 Mode)" --obsid 9000002650 \
  --laxpc-evn ./data/mrk421/layer1/lxp2level2.evn --unit LXP20-L1 \
  --laxpc-spec ./data/mrk421/layer1/lxp2level2.spec \
  --laxpc-bkg ./data/mrk421/layer1/lxp2level2back_shifted.spec \
  --laxpc-rmf ./data/caldb/laxpc/lx20cshm01L1v1.0.rmf \
  --laxpc-emin 4.0 --laxpc-emax 20.0 --fixed-nh 0.02 --layer1-only

# 6. Full 5-target (6-configuration) archival validation catalog (`catalog-run` or alias `catalog`)
bh-radar catalog-run --data-root ./data --output-dir ./results
bh-radar catalog --data-root ./data --output-dir ./results --json
```

</details>

---

## Science Validation on 47.8M Real AstroSat Photons

`bh-radar` was validated end-to-end on **47.8 million real archival ISRO AstroSat photons** spanning **five astrophysical compact-object classes** (six processing configurations), completing the full catalog in **26.7 seconds** on a single workstation with **6/6 (100%) autonomous physical classification accuracy**. See the full [**Technical Report**](docs/technical_report.md) for complete derivations, all six 300-DPI figures, and limitations.

### 1. Archival Flight Validation Summary

| Target (AstroSat ObsID) | Real Telemetry & Coverage | Autonomous Classification (Conf.) | Key Timing, Tomography & Phase-Resolved Result | Broadband Spectral Fit & Reference Parity | Wall-Clock |
| :--- | :--- | :--- | :--- | :--- | :---: |
| **Swift J1658.2–4242** (`9000001910`) | 21.47M photons (LAXPC20 + LAXPC10, 19.1 ks, 8 GTIs) | **Black Hole XRB — HIMS** (`97.5%`) | Type-C QPO $\nu_0 = 1.626 \pm 0.002\text{ Hz}$ ($Q = 4.82$, $\Delta\chi^2 = 5{,}872$); drifts `1.500 → 1.844 Hz` (`13.72 → 12.78 R_g`); `587×` cospectrum noise drop; **`−5.44 ms` QPO soft-lag dip** ($\gamma_{\mathrm{int}}^2 = 0.939$) | `4–45 keV`: strictly nested reflection, $N_{\mathrm{H}} = 12.18 \pm 3.69 \times 10^{22}$ (`0.26σ` parity), $E_{\mathrm{cut}} = 28.7\text{ keV}$, $\chi^2/\mathrm{dof} = 65.7/59\ (1.11)$ ($\Delta\chi^2 = 11.5$ vs. non-refl.) | **7.80 s** |
| **GX 339–4** (`9000004222`) | 0.43M LAXPC20 photons + simultaneous CZTI Q0–Q3 | **Black Hole XRB — LHS** (`95.0%`) | Intense flat-top BLN: `0.1–16 Hz` RMS $= 29.86 \pm 0.62\%$ (`24.3σ`); zero coherent pulsation | Joint `4–120 keV`: strictly nested reflection, $\Gamma = 1.45 \pm 0.53$, $R_{\mathrm{refl}} = 0.38 \pm 1.10$ (`>4 keV` cov.), $C_{\mathrm{CZTI}} = 0.449 \pm 0.045$, $\chi^2/\mathrm{dof} = 73.6/59\ (1.25)$ ($\Delta\chi^2 = 10.1$ vs. non-refl., `260.2` vs. PL) | **8.28 s** |
| **Cen X–3** (`9000000954`) | 7.86M photons (LAXPC20 + LAXPC10) + simultaneous CZTI Q0–Q3 | **Accreting Magnetized NS Pulsar** (`99.0%`) | Blind Doppler lock $f_0 = 0.207984\text{ Hz}$ ($P = 4.80805\text{ s}$, $Z_2^2 = 85{,}284$); `1,630×` cospectrum noise drop; **Falling-wing CRSF $E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$ ($\Delta\chi^2 = 81.7$, $F = 34.64$, `7.18σ`, $B = 3.09 \pm 0.09 \times 10^{12}\text{ G}$)** | Joint `4–80 keV`: `highecut × gabs + Fe Kα`, $\Gamma = 1.250 \pm 0.017$, $E_{\mathrm{fold}} = 8.7\text{ keV}$, $C_{\mathrm{CZTI}} = 0.828 \pm 0.048$, $\chi^2/\mathrm{dof} = 96.2/70\ (1.37)$ (falling-wing phase bin: `44.8/57 = 0.79`) | **3.89 s** |
| **Mrk 421 — Full Detector** (`9000002650`) | 0.20M LAXPC20 photons (all 5 anode layers) | **Blazar / AGN Jet** (`94.0%`) | `50.2%` bkg (`4–20 keV`) triggers automatic Layer-1 advisory; honest `3σ` RMS UL **`< 30.7%`** (`1.58σ` null) | `4–20 keV`: $\Gamma = 2.566 \pm 0.027$, $\chi^2/\mathrm{dof} = 31.1/27\ (1.15)$; **`0.03σ`** legacy XSPEC parity | **0.07 s** |
| **Mrk 421 — Layer-1 Mode** (`9000002650`) | 0.09M LAXPC20 photons (top anode layer only) | **Blazar / AGN Jet** (`94.0%`) | `4–20 keV` bkg drops **`50.2% → 34.0%`** (`−16.2` pts) with unbiased source rate; honest `3σ` RMS UL **`< 25.9%`** (`1.52σ` null) | `4–20 keV`: $\Gamma = 2.558 \pm 0.026$, $\chi^2/\mathrm{dof} = 29.2/27\ (1.08)$; **`0.03σ`** legacy XSPEC parity | **0.06 s** |
| **Crab Pulsar + Nebula** (`9000000252`) | 17.73M photons (LAXPC10 + LAXPC20) + CZTI Q0–Q3 | **Rotation-Powered Pulsar / PWN** (`98.5%`) | Coherent spin $f_0 = 29.65628\text{ Hz}$ ($Q_{\mathrm{eff}} = 7{,}592$, $Z_2^2 = 1{,}413$); null continuum RMS **`< 1.15%`** (`3σ` UL) | Joint `4–150 keV`: $\Gamma = 2.093 \pm 0.003$, $C_{\mathrm{CZTI}} = 1.051 \pm 0.035$, $\chi^2/\mathrm{dof} = 129.2/206\ (0.63)$; **`0.25σ`** Madsen+17 parity | **6.57 s** |

### 2. Independent Reference Parity & Controlled SXT Tri-Instrument Benchmark

| Verification Check | Observable | `bh-radar` Result | Reference / Truth | Agreement / Gain |
| :--- | :--- | :---: | :---: | :---: |
| **Mrk 421 Full / Layer-1 (`4–20 keV`)** | Photon index $\Gamma$ | `2.5660 ± 0.0273` / `2.5582 ± 0.0258` | `2.5650 ± 0.0274` / `2.5569 ± 0.0258` (legacy XSPEC) | **`0.03σ`** / **`0.03σ`** |
| **Crab Joint (`4–150 keV`)** | Photon index $\Gamma$ | `2.0925 ± 0.0027` | `2.100 ± 0.030` (Madsen et al. 2017, ApJ 841:56) | **`0.25σ`** |
| **Swift J1658.2–4242 (`9000001910`)** | Type-C QPO $\nu_0$ / $N_{\mathrm{H}}$ | `1.6256 ± 0.0025 Hz` / `12.18 ± 3.69 × 10²²` | `1.6241 ± 0.0025 Hz` (SciPy) / `11.20 ± 0.71 × 10²²` (L1 ref.) | **`0.42σ`** / **`0.26σ`** |
| **Cen X–3 Falling-Wing CRSF (`φ = 0.8–1.0`)** | $E_{\mathrm{cyc}}$ & exact 3-dof F-test | `27.54 ± 0.78 keV`, $F = 34.64$ (`7.18σ`) | `~28–30 keV` descent CRSF (Suchy+08, Tomar+21); SciPy F-test | **`< 10⁻¹⁴ σ`** F-test parity |
| **Tri-Instrument SXT Benchmark (`0.7–120 keV`)** | $N_{\mathrm{H}}$ & $kT_{\mathrm{in}}$ `1σ` covariance | `2.40 ± 0.02 × 10²²`, `0.89 ± 0.01 keV` | LAXPC+CZTI only: `1.92 ± 1.10 × 10²²`, `0.92 ± 0.05 keV` | **`57.6×`** tighter $N_{\mathrm{H}}$, **`4.8×`** tighter $kT_{\mathrm{in}}$ |

### 3. Selected Validation Figures

| Deadtime-Free Cospectrum & 10-Hour QPO Drift (`Swift J1658`) | Corona Lag Tomography & Intrinsic Coherence (`Swift J1658`) |
| :---: | :---: |
| <img src="assets/bh_fig1_swift_qpo_cospectrum.png" alt="Swift J1658.2-4242 Deadtime-Free Cospectrum, Type-C QPO Harmonic Series, and 10-Hour Drift" width="100%"> | <img src="assets/bh_fig2_corona_tomography_lags.png" alt="Black-Hole Corona Tomography: Energy-Resolved RMS, Symmetrized Cross-Unit Lag-Frequency, Intrinsic Coherence, and Lag-Energy" width="100%"> |

| Joint `4–150 keV` Broadband Forward-Folding Spectroscopy | Cen X–3 `7.18σ` Pulse-Phase CRSF, GX 339–4 Reflection & SXT Fusion |
| :---: | :---: |
| <img src="assets/bh_fig3_broadband_spectra_3_150kev.png" alt="Joint 4-150 keV LAXPC + CZTI Broadband Spectroscopy Across Four Compact-Object Regimes" width="100%"> | <img src="assets/bh_fig6_advanced_spectroscopy_sxt_phase.png" alt="Cen X-3 Pulse-Phase Cyclotron Discovery, GX 339-4 Relativistic Reflection Decomposition, and Tri-Instrument SXT Fusion" width="100%"> |

> [!TIP]
> Read the full [**Technical Report**](docs/technical_report.md) for all six validation figures (including cross-target compact-object classification and throughput benchmarks), full mathematical derivations (`Eq. 1–9`), GTI-by-GTI tables, and physical scope boundaries.

---

## Architecture (2 Crates)

| Crate | Modules & Responsibility | Source |
| :--- | :--- | :--- |
| `bh-core` | Autonomous `0.3–150 keV` science engine organized into 8 focused pure-Rust modules: `ingest` (OGIP `.evn`/`.spec`/`.pha`/`.rmf`/`.rsp`/`.arf` via `astrosat-fits`), `timing` (sub-band thinned Zhang deadtime PDS, dual-unit cospectrum, coherent spin scanner, GTI evolution), `lorentzian` (multi-Lorentzian BLN + QPO/harmonic decomposition), `lags` (efficiency-normalized symmetrized cross-unit lags, dual-unit intrinsic coherence, exact Stella–Vietri Kerr precession), `spectrum` (tri-instrument forward-folding, `phabs`, 10-pt Gauss–Legendre `diskbb`, Klein–Nishina Compton reflection, skewed Fe Kα, `highecut × gabs`), `phase_spec` (blind 3-stage Doppler refinement & 5-bin pulse-phase CRSF + exact 3-dof F-test), `classifier` (explainable compact-object & accretion-state verdict), and `linalg` (Jacobi-equilibrated box-constrained Levenberg–Marquardt) | [`crates/bh-core`](crates/bh-core/src/lib.rs) |
| `bh-cli` | Standalone `bh-radar` CLI exposing `self-test`, `sxt-benchmark`, `analyze`, and `catalog-run` (alias `catalog`) with human-readable summaries and `--json` telemetry export | [`crates/bh-cli`](crates/bh-cli/src/main.rs) |

---

## Data, CALDB & Level-1 Reduction

`bh-radar` includes **zero bundled mission data or calibration archives**. Obtain public observations and calibration files from official portals and reduce Level-1 telemetry to Level-2 OGIP products using [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs):

1. **Public ISRO AstroSat Observations** ([ISSDC AstroBrowse Archive](https://astrobrowse.issdc.gov.in/astro_archive/archive/Home.jsp)):
   - **Swift J1658.2–4242** (BHXB HIMS, LAXPC20 + LAXPC10): ObsID `9000001910`
   - **GX 339–4** (BHXB Rising LHS, LAXPC20 + simultaneous CZTI): ObsID `9000004222`
   - **Cen X–3** (Accreting NS Pulsar, LAXPC20 + LAXPC10 + simultaneous CZTI): ObsID `9000000954`
   - **Mrk 421** (TeV Blazar): LAXPC20 Full/Layer-1 ObsID `9000002650` (archival CZTI ObsID `9000001852`)
   - **Crab Pulsar + Nebula** (Calibration Standard): LAXPC ObsID `9000000252`, CZTI ObsIDs `9000000406` / `9000002432`
2. **Level-1 $\to$ Level-2 Telemetry Reduction**:
   - Use [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs) (`astrosat laxpc run`, `astrosat laxpc backshift`, `astrosat czti run`, `astrosat czti addspec`) to generate calibrated `.evn`, `.spec`, shifted background spectra, and co-added CZTI `Q0123.pha` / `.rsp` files directly from ISSDC Level-1 downloads.
3. **Instrument Calibration Files (CALDB)**:
   - **LAXPC** epoch `.rmf` matrices (`lx20cshp01v1.0.rmf`, `lx10cshp01v1.1.rmf`, `lx20cshm05v1.0.rmf`, `lx20cshm07v1.0.rmf`, `lx20cshm01L1v1.0.rmf`, etc.): [IUCAA ASSC / TIFR LAXPC page](http://astrosat-ssc.iucaa.in/laxpcData)
   - **CZTI CALDB**: [CZTI Payload Operations Centre / IUCAA ASSC](http://astrosat-ssc.iucaa.in/cztiData)
   - **SXT RMF/ARF**: [TIFR / IUCAA SXT Payload Operations Centre](http://astrosat-ssc.iucaa.in/sxtData)

---

## Running Tests & Verification

```bash
# Full offline unit & synthetic-truth test suite (13/13 tests, zero external data required)
cargo test --workspace

# Run deterministic CLI synthetic-truth verification & tri-instrument SXT benchmark
cargo run --release -p bh-cli -- self-test
cargo run --release -p bh-cli -- sxt-benchmark

# Optional: verify real archival OGIP .arf parsing in unit tests
BH_RADAR_TEST_ARF=/path/to/sxt.arf cargo test --workspace

# Run full local verification script (fmt, clippy, doc, test, release audit, install & self-test)
./scripts/verify_all.sh

# Independent Python/SciPy math & catalog parity audit
python3 verification/verify_bh_independent.py --math-only
python3 verification/verify_bh_independent.py \
  --results-dir ./results \
  --output ./verification/reports/bh_verification_audit.json
```

---

## Acknowledgments

This project builds upon public observations, calibration data, and OGIP standards from the **Indian Space Research Organisation (ISRO)** AstroSat mission, the **Indian Space Science Data Centre (ISSDC)**, the **TIFR LAXPC instrument team**, the **CZTI Payload Operations Centre** (IUCAA, TIFR, PRL, VSSC), the **TIFR SXT team**, **NASA HEASARC** OGIP FITS specifications, and the foundational pure-Rust FITS engine in [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs).

---

## Citation

If you use `bh-radar` in academic work or X-ray spectral-timing pipelines, please cite it using [CITATION.cff](CITATION.cff) or the Zenodo archival record (Concept DOI [`10.5281/zenodo.25067493`](https://doi.org/10.5281/zenodo.25067493); `v0.1.1` DOI [`10.5281/zenodo.25067494`](https://doi.org/10.5281/zenodo.25067494)):

```bibtex
@software{musale2026bhradar,
  author       = {Musale, Ashish Madhukar},
  title        = {bh-radar: Autonomous Pure-Rust Broadband (0.3-150 keV) AstroSat Compact-Object Spectral-Timing and Spectroscopy Engine},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v0.1.1},
  doi          = {10.5281/zenodo.25067493},
  url          = {https://doi.org/10.5281/zenodo.25067493}
}
```

---

## License

Dual-licensed under either **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache-2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
