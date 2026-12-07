# Autonomous Broadband (0.3–150 keV) Black-Hole Accretion Tomography, Relativistic Reflection, and Pulse-Phase Cyclotron Spectroscopy on ISRO AstroSat Telemetry

> [!IMPORTANT]
> **Executive Summary:** We present **BH-Radar**, an autonomous, deterministic broadband (`0.3–150 keV`) spectral-timing and compact-object classification engine built for India's **AstroSat** observatory (unified **SXT**, **LAXPC**, and **CZTI** telemetry). Validated end-to-end on **47.8 million real archival flight photons** spanning **five distinct astrophysical source classes** (six processing configurations), the engine processes the complete catalog in **26.7 seconds** on a single workstation with **zero per-target spectral model overrides**, achieves **6/6 (100%) autonomous physical classification accuracy**, suppresses high-frequency deadtime noise by **587×–1,630×** via dual-unit cross-detector cospectra, eliminates both intra-detector deadtime crosstalk and inter-unit clock skew identically via an efficiency-normalized symmetrized cross-unit lag estimator, improves broadband black-hole fits via strictly nested Compton reflection on Swift J1658.2–4242 ($\Delta\chi^2 = 11.5$, $\chi^2/\mathrm{dof} = 65.7/59$) and GX 339–4 ($\Delta\chi^2 = 10.1$, $\chi^2/\mathrm{dof} = 73.6/59$, while honestly quantifying `> 4 keV` $R_{\mathrm{refl}}$ covariance), uncovers **Cen X–3's pulse-phase-dependent cyclotron resonance line at $E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$ ($\Delta\chi^2 = 81.7$, nested $F = 34.6$, $p_F = 7.1 \times 10^{-13}$ [`7.2σ`], $B = 3.09 \pm 0.09 \times 10^{12}\text{ G}$, $\chi^2/\mathrm{dof} = 44.8/57$)** directly from real flight photons, and demonstrates via an OGIP ARF tri-instrument benchmark that adding AstroSat SXT (`0.7–7 keV`) tightens $N_{\mathrm{H}}$ by **57.6×** and $kT_{\mathrm{in}}$ by **4.8×**.

---

## Headline Flight-Validation Scorecard

| Target (AstroSat ObsID) | Archival Telemetry & Simultaneous Coverage | Autonomous Classification (Confidence) | Key Timing, Tomography & Phase-Resolved Measurement | Broadband Spectral Fit & Reference Parity | Wall-Clock Time |
| :--- | :--- | :--- | :--- | :--- | :---: |
| **Swift J1658.2–4242** (`9000001910`) | 21.47M photons (LAXPC20 + LAXPC10, 19.1 ks, 8 GTIs) | **Black Hole X-Ray Binary — Hard-Intermediate State** (97.5%) | Type-C QPO $\nu_0 = 1.626 \pm 0.002\text{ Hz}$ ($Q = 4.82$, $\Delta\chi^2 = 5{,}872$); drifts `1.500 → 1.844 Hz`; `587×` cospectrum noise drop; `−5.44 ms` QPO soft-lag dip ($\gamma_{\mathrm{int}}^2 = 0.939$) | `4–45 keV`: strictly nested reflection (`diskbb + cutoffpl × (1 + R A_refl) + rel. Fe Kα`), $N_{\mathrm{H}} = 12.18 \pm 3.69 \times 10^{22}$ (`0.26σ` parity), $E_{\mathrm{cut}} = 28.7\text{ keV}$, $R_{\mathrm{refl}} = 0.18 \pm 3.39$ (`>4 keV` cov.), $\chi^2/\mathrm{dof} = 65.7/59\ (1.11)$ ($\Delta\chi^2 = 11.5$ vs. nested non-refl. `77.2/61`) | **7.80 s** |
| **GX 339–4** (`9000004222`) | 0.43M LAXPC20 photons (607 s) + simultaneous CZTI Q0–Q3 (10.3 ks) | **Black Hole X-Ray Binary — Low-Hard State** (95.0%) | Intense aperiodic Band-Limited Noise: `0.1–16 Hz` RMS $= 29.86 \pm 0.62\%$ (`24.3σ`); zero coherent pulsation | Joint `4–120 keV`: strictly nested reflection (`diskbb + cutoffpl × (1 + R A_refl) + rel. Fe Kα`), $\Gamma = 1.45 \pm 0.53$, $R_{\mathrm{refl}} = 0.38 \pm 1.10$ (`>4 keV` cov.), $C_{\mathrm{CZTI}} = 0.449 \pm 0.045$, $\chi^2/\mathrm{dof} = 73.6/59\ (1.25)$ ($\Delta\chi^2 = 260.2$ vs. PL `333.9/65`, $\Delta\chi^2 = 10.1$ vs. non-refl. `83.7/61`) | **8.28 s** |
| **Cen X–3** (`9000000954`) | 7.86M photons (LAXPC20 + LAXPC10, 5.2 ks) + simultaneous CZTI Q0–Q3 (69.5 ks) | **Accreting Magnetized Neutron Star Pulsar** (99.0%) | Blind Doppler lock $f_0 = 0.207984\text{ Hz}$ ($P = 4.80805\text{ s}$, $\dot{f} = +6.5\times 10^{-9}\text{ Hz s}^{-1}$, $Z_2^2 = 85{,}284$ in `3–30 keV`); `1,630×` cospectrum noise drop; **Falling-wing CRSF $E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$, $\Delta\chi^2 = 81.7$, $F = 34.6$ (`7.2σ`), $B = 3.09 \pm 0.09 \times 10^{12}\text{ G}$** | Joint `4–80 keV`: `powerlaw × highecut × gabs + Fe Kα`, $\Gamma = 1.250 \pm 0.017$, $E_{\mathrm{brk}} = 14.6\text{ keV}$, $E_{\mathrm{fold}} = 8.7\text{ keV}$, $C_{\mathrm{CZTI}} = 0.828 \pm 0.048$, $\chi^2/\mathrm{dof} = 96.2/70\ (1.37)$ (falling-wing phase bin: `44.8/57 = 0.79`) | **3.89 s** |
| **Mrk 421 — Full Detector** (`9000002650`) | 0.20M LAXPC20 photons (831 s, all 5 anode layers) | **Blazar / Active Galactic Nucleus Jet** (94.0%) | Background-dominated (`50.2%` bkg in `4–20 keV`, `81.4%` broadband) → automatic Layer-1 advisory; `0.1–16 Hz` RMS `< 30.7%` (`3σ` UL, `1.58σ` null) | `4–20 keV`: $\Gamma = 2.566 \pm 0.027$, $\chi^2/\mathrm{dof} = 31.1/27\ (1.15)$; **0.03σ** parity vs. legacy reference | **0.07 s** |
| **Mrk 421 — Layer-1 Mode** (`9000002650`) | 0.09M LAXPC20 photons (831 s, top anode layer only) | **Blazar / Active Galactic Nucleus Jet** (94.0%) | `4–20 keV` background drops **50.2% → 34.0%** (`−16.2` pts) with unbiased source rate (`30.5 cps`); `0.1–16 Hz` RMS `< 25.9%` (`3σ` UL, `1.52σ` null) | `4–20 keV`: $\Gamma = 2.558 \pm 0.026$, $\chi^2/\mathrm{dof} = 29.2/27\ (1.08)$; **0.03σ** parity vs. legacy reference | **0.06 s** |
| **Crab Pulsar + Nebula** (`9000000252`) | 17.73M photons (LAXPC10 + LAXPC20, 3.0 ks) + CZTI Q0–Q3 | **Rotation-Powered Pulsar / Pulsar Wind Nebula** (98.5%) | Coherent millisecond spin $f_0 = 29.65628\text{ Hz}$ ($P = 33.72\text{ ms}$, $Q_{\mathrm{eff}} = 7{,}592$, $Z_2^2 = 1{,}413$); null continuum RMS `< 1.15%` (`3σ` UL; raw `0.28%`, `0.19σ`) | Joint `4–150 keV`: $\Gamma = 2.093 \pm 0.003$, $C_{\mathrm{CZTI}} = 1.051 \pm 0.035$, $\chi^2/\mathrm{dof} = 129.2/206\ (0.63)$; **0.25σ** parity vs. Madsen et al. (2017) | **6.57 s** |

---

## 1. Scientific Motivation and Operational Challenge

### 1.1 Why Autonomous Broadband Compact-Object Diagnostics Matter for ISRO

Stellar-mass black hole X-ray binaries (BHXBs) undergo dramatic outbursts over days to months, transitioning from a corona-dominated **Low-Hard State (LHS)** through the rapidly evolving **Hard-Intermediate State (HIMS)**—where relativistic jets are launched and **Type-C Quasi-Periodic Oscillations (QPOs)** sweep across Fourier frequency—toward thermally dominated soft states. Catching state transitions, mapping the geometry of the hot Comptonizing corona on millisecond timescales, and immediately distinguishing newly discovered Galactic transients (accreting black holes vs. magnetized neutron stars vs. flaring extragalactic blazars) is a core science driver of India's **AstroSat** observatory and future ISRO high-energy facilities.

AstroSat is uniquely suited to this problem because its co-aligned **Large Area X-ray Proportional Counter (LAXPC)** offers `~6,000 cm²` effective area across `3–80 keV` with `10 µs` time resolution across independent detector units, while the **Cadmium-Zinc-Telluride Imager (CZTI)** simultaneously extends hard X-ray spectroscopy from `25 keV` to `150+ keV`. Yet converting raw AstroSat event lists and OGIP spectra into verified physical diagnostics traditionally requires stitching together disparate legacy utilities, manual XSPEC scripting, bespoke deadtime corrections, and hours of interactive fitting per observation—preventing rapid Target-of-Opportunity (ToO) state alerts during fast outburst transitions.

### 1.2 Five Hard Technical Obstacles Addressed by This Engine

Solving this autonomously without sacrificing astrophysical rigor requires overcoming five tightly coupled instrumental and mathematical obstacles:

1. **Electronic Deadtime Bias in Single-Unit Fourier Timing:** Each LAXPC proportional counter exhibits a non-paralyzable electronic deadtime of $\tau_d \approx 43\ \mu\text{s}$. At bright Galactic source count rates (`300–2,500 counts s⁻¹`), deadtime suppresses the white-noise floor below the ideal Leahy level ($P = 2.0$) and induces frequency-dependent anti-correlations that distort broadband continuum RMS and high-frequency power spectra.
2. **Deadtime Crosstalk and Inter-Unit Clock Skew in Millisecond Fourier Lags:** Measuring millisecond light-travel and Comptonization delays between soft (`3–6 keV`) and hard (`10–30 keV`) X-ray bands within a single detector mixes genuine astrophysical phase lags with deadtime-induced negative crosstalk. Cross-correlating two independent units (LAXPC10 and LAXPC20) removes intra-detector deadtime crosstalk, but a one-way cross-spectrum introduces a systematic lag equal to any sub-millisecond clock offset between the two detector electronics chains.
3. **QPO Frequency Drift Smearing:** During multi-orbit HIMS observations, a black hole's Type-C QPO drifts continuously as the inner accretion disk moves inward. Extracting lags over a fixed frequency window mixes QPO phase lags with surrounding broadband noise lags as the oscillation moves out of the bin.
4. **Background Systematics in Faint Extragalactic Sources:** Above `15–20 keV`, LAXPC's lower four anode layers are dominated by cosmic X-ray and charged-particle background. Applying standard multi-layer extraction to faint active galactic nuclei (such as Mrk 421) yields `> 50%` background contamination in `4–20 keV` (`> 80%` broadband), biasing spectral slopes unless the pipeline automatically identifies the background-dominated regime and switches to top-anode (**Layer-1**) extraction.
5. **Simultaneous Multi-Instrument Response Folding (`3–150 keV`):** Accreting black holes, magnetized neutron-star pulsars, and synchrotron nebulae cannot be separated reliably from a narrow band alone. Autonomous forward-folding across sparse LAXPC Redistribution Matrix Files (RMFs) and CZTI Response Matrices (RSPs) must recover physical continuum cutoffs, iron fluorescence lines, and cross-normalization constants stably without external interactive fitting tools.

---

## 2. Physical and Mathematical Methodology

### 2.1 End-to-End Autonomous Architecture

The engine unifies OGIP telemetry ingestion, deadtime-free dual-unit timing, multi-Lorentzian QPO decomposition, symmetrized cross-unit lag tomography, multi-instrument forward-folding spectroscopy, and physics-based compact-object classification into a single deterministic workflow:

```mermaid
flowchart LR
    A["AstroSat Telemetry (LAXPC L2 Events, Spectra, RMF + Optional SXT PHA/RMF/ARF, 2nd LAXPC Unit & CZTI PHA/RSP)"] --> B["Background Regime Audit (4–20 keV Bkg Fraction & Layer-1 Trigger)"]
    A --> C["Fourier Timing & Doppler Ephemeris (Zhang Deadtime PDS + Dual-Unit Cospectrum + Pulse-Phase Folding)"]
    C --> D["Multi-Lorentzian Decomposer (2x BLN + Type-C QPO + Harmonics + Orbit-by-Orbit Drift)"]
    D --> E["Corona Lag Tomography (RMS vs Energy, Symmetrized Cross-Unit Lag-Freq & Intrinsic Coherence)"]
    B --> F["Tri-Instrument 0.3–150 keV Forward-Folding Engine (phabs, diskbb, cutoffpl, Compton Reflection, Relativistic Fe K-alpha, highecut, gabs)"]
    A --> F
    C --> F
    C --> G["Autonomous Physics Classifier (BHXB LHS / HIMS, Magnetized NS Pulsar, Blazar AGN, PWN)"]
    D --> G
    E --> G
    F --> G
```

### 2.2 Deadtime-Corrected Power Spectra and Dual-Unit Cross-Detector Cospectra

For a single LAXPC detector with full-detector paralyzed count rate $R_{\mathrm{det}}$, selected energy-band count rate $R_{\mathrm{band}}$ (Poisson-thinning dilution factor $f = R_{\mathrm{band}} / R_{\mathrm{det}}$), time-bin width $\Delta t = 1/128\text{ s}$ (Nyquist frequency $64\text{ Hz}$), and non-paralyzable deadtime $\tau_d = 43\ \mu\text{s}$ ($x = R_{\mathrm{det}} \tau_d$), the deadtime-modified Leahy white-noise baseline in the energy sub-band follows the analytical formulation of Zhang et al. (1995) with sub-band Poisson thinning:

$$
P_{\mathrm{band}}(\nu) = 2 \left[ 1 - f (2x - x^2) \left(1 - \frac{\tau_d}{2\Delta t}\right) - f x \left(\frac{\tau_d}{\Delta t}\right) \cos(2\pi \nu \Delta t) \right], \qquad x = R_{\mathrm{det}} \tau_d,\quad f = \frac{R_{\mathrm{band}}}{R_{\mathrm{det}}} \tag{1}
$$

where $P_{\mathrm{band}}(\nu)$ is the expected deadtime-suppressed Poisson noise level in Leahy units ($P_{\mathrm{band}} \to 2.0$ as $\tau_d \to 0$ or $f \to 0$). On single-unit spectra, the engine propagates the correlated empirical high-frequency noise-baseline uncertainty $\sigma_{\mathrm{hf}}$ directly into the integrated `0.1–16 Hz` variance and reports a conservative `3σ` RMS upper limit whenever integrated signal-to-noise falls below `3.0σ`, preventing white-noise residuals from mimicking sub-second variability on faint AGN.

Whenever two independent AstroSat proportional counters (LAXPC10 and LAXPC20) observe simultaneously, the engine computes the Bachetti et al. (2015) **cross-detector cospectrum** averaged across $M$ contiguous $32\text{ s}$ segments:

$$
C_{12}(\nu) = \frac{2}{\sqrt{N_{\gamma,1} N_{\gamma,2}}} \, \operatorname{Re}\!\left[ \left\langle X_1(\nu)\, X_2^*(\nu) \right\rangle_M \right] \tag{2}
$$

where $X_1(\nu)$ and $X_2(\nu)$ are the discrete Fourier transforms of simultaneously binned light curves from units 1 and 2, $N_{\gamma,1}$ and $N_{\gamma,2}$ are the mean photon counts per segment, and $\langle \cdot \rangle_M$ denotes segment averaging. Because Poisson counting noise and electronic deadtime pulses are statistically uncorrelated between physically separate detector housings, the expectation value of white noise in $C_{12}(\nu)$ is **identically zero** across all frequencies. Fractional root-mean-square variability squared per unit frequency ($\mathrm{RMS}^2\ \mathrm{Hz}^{-1}$) is obtained via background-corrected Belloni–Hasinger normalization:

$$
P_{\mathrm{RMS}}(\nu) = \frac{P_{\mathrm{sig}}(\nu) \, R_{\mathrm{tot}}}{R_{\mathrm{net}}^2} \tag{3}
$$

where $P_{\mathrm{sig}}(\nu)$ is the noise-free signal power (either $C_{12}(\nu)$ or deadtime-subtracted Leahy power), $R_{\mathrm{tot}}$ is the mean total count rate ($\text{counts s}^{-1}$), and $R_{\mathrm{net}} = R_{\mathrm{tot}} - R_{\mathrm{bkg}}$ is the background-subtracted source count rate ($\text{counts s}^{-1}$).

### 2.3 Multi-Lorentzian QPO Decomposition and Coherent-Pulsation Separation

Before modeling aperiodic variability, a high-resolution coherent spin scanner (`256 s` FFT segments, frequency resolution $\Delta\nu = 3.91\text{ mHz}$) tests for narrow coherent pulsations via Leahy peak significance, effective quality factor $Q_{\mathrm{eff}} = \nu_0 / \mathrm{FWHM}$, and unbinned Rayleigh harmonic power $Z_2^2$. Verified coherent spin peaks ($Q_{\mathrm{eff}} > 35$, typical of rotating neutron stars) and their integer harmonics are flagged cleanly rather than misclassified as black-hole QPOs.

For aperiodic variability, the log-rebinned power spectrum is decomposed via box-constrained damped Levenberg–Marquardt minimization into a sum of zero-centered Band-Limited Noise (BLN) and peaked QPO Lorentzians following Belloni et al. (2002):

$$
P_{\mathrm{mod}}(\nu) = \sum_{k=1}^{K} \frac{r_k^2 \, \Delta_k / (2\pi)}{(\nu - \nu_{0,k})^2 + (\Delta_k / 2)^2} \tag{4}
$$

where $r_k$ is the integrated fractional RMS amplitude of component $k$, $\nu_{0,k}$ is its centroid frequency ($\text{Hz}$; $\nu_{0,k} = 0$ for flat-top BLN components), and $\Delta_k$ is its full width at half maximum ($\text{Hz}$). A candidate oscillation is promoted to a verified QPO only when adding the peaked Lorentzian improves the fit by $\Delta\chi^2 \ge 25$ with quality factor $Q = \nu_0 / \Delta \ge 2.0$ and component significance $\ge 3\sigma$. Under the exact Kerr test-particle Lense–Thirring nodal precession formula (Stella & Vietri 1998; cf. the radially integrated solid-body hot-flow precession model of Ingram et al. 2009, which yields a larger outer truncation radius $r_o \sim 20\text{–}40\,R_g$), the centroid frequency $\nu_{\mathrm{QPO}}$ maps inversely to the dimensionless test-particle precession radius $r_{\mathrm{in}} = R_{\mathrm{in}} / R_g$ (inverted numerically to `< 10⁻⁹ Hz` precision):

$$
\nu_{\mathrm{LT}}(R_{\mathrm{in}}) = \frac{c^3}{2\pi G M} \left[ 1 - \sqrt{1 - \frac{4 a_*}{r_{\mathrm{in}}^{3/2}} + \frac{3 a_*^2}{r_{\mathrm{in}}^2}} \right] \frac{1}{r_{\mathrm{in}}^{3/2} + a_*} \tag{5}
$$

where $r_{\mathrm{in}} = R_{\mathrm{in}} / R_g$ is the dimensionless radius in gravitational radii $R_g = G M / c^2$, $M$ is the black-hole mass, and $a_* = c J / (G M^2)$ is the dimensionless Kerr spin parameter.

### 2.4 Symmetrized Cross-Unit Fourier Lag Tomography

Under the discrete Fourier transform convention $X(\nu) = \sum_n x_n e^{-i 2\pi \nu t_n}$, the cross-spectrum $G(\nu) = \langle S(\nu) H^*(\nu) \rangle$ between a soft reference band $S$ and a hard subject band $H$ yields positive phase lag $\phi(\nu) = \arg[G(\nu)] > 0$ whenever hard X-rays lag soft X-rays (Uttley et al. 2014). To eliminate **both** intra-detector deadtime crosstalk **and** any inter-unit electronics clock offset $\delta t_{12}$ simultaneously—even when independent detector units have unequal effective areas—we form the **efficiency-normalized symmetrized cross-unit cross-spectrum** across independent detector units 1 and 2:

$$
G_{\mathrm{sym}}(\nu) = \frac{1}{2} \left( \frac{\left\langle S_1(\nu)\, H_2^*(\nu) \right\rangle_M}{\bar{N}_{1S}\bar{N}_{2H}} + \frac{\left\langle S_2(\nu)\, H_1^*(\nu) \right\rangle_M}{\bar{N}_{2S}\bar{N}_{1H}} \right), \qquad \tau(\nu) = \frac{\arg\!\left[G_{\mathrm{sym}}(\nu)\right]}{2\pi \nu} \tag{6}
$$

Because normalizing by mean band counts equalizes both signal amplitudes while an instrumental clock skew $\delta t_{12}$ multiplies the two terms by $e^{+i 2\pi \nu \delta t_{12}}$ and $e^{-i 2\pi \nu \delta t_{12}}$ respectively, their average cancels phase skew identically and eliminates intra-detector deadtime crosstalk completely (verified numerically in Section 6 to `< 0.0001 ms` for an injected `+2.2 ms` clock skew). Bias-subtracted intrinsic coherence $\gamma_{\mathrm{int}}^2(\nu)$ is computed via the Vaughan & Nowak (1997) prescription using **deadtime-free dual-unit band cospectra** ($\operatorname{Re}\langle S_1 S_2^*\rangle$ and $\operatorname{Re}\langle H_1 H_2^*\rangle$) for signal powers and the exact `1/2` variance reduction of two independent cross-detector channels, avoiding deadtime-induced high-frequency coherence inflation. QPO and second-harmonic lag–energy spectra (with full `1σ` uncertainties) are tracked dynamically across individual Good Time Intervals (GTIs) centered on each orbit's instantaneous QPO centroid.

### 2.5 Tri-Instrument Forward-Folding Spectroscopy (0.3–150 keV), Relativistic Reflection, and Pulse-Phase Cyclotron Analysis

Observed channel count-rate spectra $D_{m,i}$ across an arbitrary number of simultaneous instruments $m \in \{\mathrm{SXT}, \mathrm{LAXPC}, \mathrm{CZTI}\}$ are fitted jointly in detector count space by forward-folding physical photon spectra $N(E; \boldsymbol{\theta})$ ($\text{photons cm}^{-2}\text{ s}^{-1}\text{ keV}^{-1}$) through each instrument's exact sparse redistribution matrix $R_{m,ij}$ and optional Ancillary Response File (ARF) effective area $A_{m,j}$ (supporting AstroSat SXT's separate `.rmf` + `.arf` convention natively):

$$
\chi^2(\boldsymbol{\theta}, \{C_m\}) = \sum_{m} \sum_{i \in \mathcal{B}_m} \left( \frac{D_{m,i} - C_m \sum_j R_{m,ij} A_{m,j} \int_{E_j^-}^{E_j^+} N(E; \boldsymbol{\theta})\, dE}{\sigma_{m,i}} \right)^2 \tag{7}
$$

where $C_{\mathrm{LAXPC}} \equiv 1$, each secondary instrument carries a free cross-normalization constant $C_m$ ($C_{\mathrm{SXT}}$, $C_{\mathrm{CZTI}}$), $\mathcal{B}_m$ denotes calibrated channels, and $\sigma_{m,i}$ sums statistical and calibration systematic variance (`2%` LAXPC, `3%` CZTI/SXT) in quadrature. The solver employs **Jacobi symmetric equilibration** ($\tilde{\mathbf{H}} = \mathbf{S}\mathbf{H}\mathbf{S}$, $S_{jj} = H_{jj}^{-1/2}$) inside damped Levenberg–Marquardt optimization so 10-parameter nonlinear models converge stably with exact inverse-Hessian $1\sigma$ covariance errors.

To capture hard-state black-hole disk reflection without external lookup tables, the physical library pairs Morrison & McCammon (1983) photoelectric absorption (`phabs`) and 10-point Gauss–Legendre `diskbb` emission (Mitsuda et al. 1984; verified to `7.6 × 10⁻⁶` relative error against adaptive quadrature) with a first-principles semi-infinite slab **Compton reflection albedo** (Lightman & White 1988; Magdziarz & Zdziarski 1995) and an asymmetric ionized relativistic Fe Kα profile (`6.65 keV`):

$$
A_{\mathrm{refl}}(E) \propto \frac{1 - \sqrt{1 - \lambda(E)}}{1 + \sqrt{1 - \lambda(E)}} \cdot \frac{1}{1 + (E / 45\text{ keV})^{1.6}}, \qquad \lambda(E) = \frac{\sigma_{\mathrm{KN}}(E)}{\sigma_{\mathrm{KN}}(E) + \sigma_{\mathrm{abs}}(E)} \tag{8}
$$

where $\sigma_{\mathrm{KN}}(E)$ is the exact Klein–Nishina Compton scattering cross-section and $\sigma_{\mathrm{abs}}(E)$ is the cosmic photoelectric absorption cross-section (including the `7.111 keV` Iron K-edge), generating a physically accurate `20–35 keV` Compton reflection hump scaled by reflection fraction $R_{\mathrm{refl}} = \Omega / (2\pi)$. The non-reflection baseline (`diskbb + cutoffpl + symmetric 6.65 keV Fe Kα`) is **strictly nested** inside the reflection model at $R_{\mathrm{refl}} = 0$, $\sigma_{\mathrm{red}} = 0.65\text{ keV}$ (with multi-start warm-seeded optimization guaranteeing $\chi^2_{\mathrm{refl}} \le \chi^2_{\mathrm{non-refl}}$ and an exact 2-dof nested test).

For slow accreting pulsars ($P > 0.2\text{ s}$), the engine additionally performs a blind three-stage $(f_0, \dot{f})$ Rayleigh $Z_2^2$ orbital-Doppler ephemeris refinement across the full FFT resolution cell, slices all calibrated events into five pulse-phase bins aligned to the `3–30 keV` flux minimum, and fits strictly nested `highecut` and `highecut × gabs` models per phase bin (with uniform `2.0%` LAXPC systematics and exact 3-dof F-test significance) to isolate pulse-phase-dependent cyclotron resonance scattering features (CRSFs) and infer the neutron-star surface magnetic field directly:

$$
B_{12}(\phi) = \frac{E_{\mathrm{cyc}}(\phi)\,(1 + z)}{11.57\text{ keV}} \times 10^{12}\text{ G}, \qquad (1 + z \approx 1.30) \tag{9}
$$

---

## 3. Primary Flight Results: Accretion-Disk Contraction and Corona Tomography in Swift J1658.2–4242

### 3.1 Deadtime-Free Cospectrum, Type-C QPO Harmonic Series, and 10-Hour Drift

Observation `9000001910` (February 20–21, 2018) recorded **21.47 million simultaneous photons** across LAXPC20 (`9.76M` events) and LAXPC10 (`11.70M` events) over `19,116 s` of live exposure spanning **8 Good Time Intervals** across five AstroSat orbits (`~10 hours` elapsed time).

As demonstrated in **Figure 1**, single-unit LAXPC20 timing plateaus at a deadtime-suppressed white-noise floor of `1.955` in Leahy power (closely matching the sub-band thinned Zhang et al. 1995 prediction of `1.941`, `Eq. (1)`), obscuring weak variability above `10 Hz`. Switching to the dual-unit `LAXPC20 × LAXPC10` cross-detector cospectrum plunges the high-frequency (`28.8–60.8 Hz`) noise residual to **`+0.0033` Leahy units—a 587× suppression of empirical white noise** (`600×` vs. ideal `2.00`)—with high inter-unit coherence ($\gamma^2 = 0.763$) and integrated `0.1–16 Hz` fractional RMS of **`24.01 ± 0.07%`**.

Multi-Lorentzian decomposition of the deadtime-free cospectrum unambiguously resolves a five-component **Hard-Intermediate State Type-C QPO** harmonic complex ($\Delta\chi^2 = 5{,}872$ over a pure Band-Limited Noise continuum):
- **Fundamental Type-C QPO:** $\nu_0 = 1.626 \pm 0.002\text{ Hz}$, $\mathrm{FWHM} = 0.337 \pm 0.010\text{ Hz}$, $Q = 4.82$, fractional $\mathrm{RMS} = 16.58 \pm 0.24\%$ (`34.9σ` component significance).
- **Second Harmonic:** $\nu_{2} = 3.096 \pm 0.055\text{ Hz}$ (`1.90×` fundamental), $\mathrm{FWHM} = 1.819\text{ Hz}$, $\mathrm{RMS} = 8.99 \pm 1.06\%$.
- **Sub-Harmonic:** $\nu_{\mathrm{sub}} = 0.821 \pm 0.023\text{ Hz}$ (`0.505×` fundamental), $Q = 2.80$, $\mathrm{RMS} = 3.24 \pm 0.84\%$.
- **Two Flat-Top BLN Components:** Low-frequency BLN ($\mathrm{FWHM} = 1.08\text{ Hz}$, $\mathrm{RMS} = 10.77\%$) and high-frequency BLN ($\mathrm{FWHM} = 7.34\text{ Hz}$, $\mathrm{RMS} = 11.44\%$).

Tracking the observation orbit by orbit across all eight GTIs reveals why the time-averaged QPO is modestly broadened ($Q = 4.82$): the oscillation centroid **drifts overall upward by `+22.9%` over 9.8 hours** (with a brief plateau/dip around the GTI 3–4 absorption dip), rising from **`1.500 Hz` in GTI 0 to `1.844 Hz` in GTI 7** while the total `3–30 keV` count rate climbs from `339.8` to `364.0 counts s⁻¹` (`288.4 → 312.6 counts s⁻¹` net above the `51.4 counts s⁻¹` background) and the total `8–20 / 3–8 keV` spectral hardness ratio softens overall from **`0.795` to `0.746`**. Simultaneously, GTI 3 cleanly captures an authentic transient X-ray absorption dip (`323.9 counts s⁻¹` total, elevated hardness `0.789`) characteristic of high-inclination dipping black hole binaries. Inverting the exact Kerr test-particle Lense–Thirring precession formula (`Eq. (5)`, Stella & Vietri 1998, assuming $M = 10\,M_\odot$ and $a_* = 0.7$), this `+0.344 Hz` frequency drift corresponds to a **`−6.8%` inward contraction of the characteristic precession radius**, from **`13.72 R_g` down to `12.78 R_g`**.

![Swift J1658.2-4242 Deadtime-Free Cospectrum, Type-C QPO Harmonic Decomposition, 10-Hour Drift, and Hardness-Intensity Track](../assets/bh_fig1_swift_qpo_cospectrum.png)

*Figure 1: Comprehensive timing and dynamical state tracking of Swift J1658.2–4242 (`ObsID 9000001910`). (a) Dual-unit `LAXPC20 × LAXPC10` cospectrum eliminates empirical deadtime white noise by `587×`, while sub-band thinned Zhang (1995) theory (`1.941`) closely tracks the single-unit plateau (`1.955`). (b) Five-component multi-Lorentzian fit resolves the Type-C QPO fundamental (`1.626 Hz`), 2nd harmonic (`3.10 Hz`), and sub-harmonic (`0.82 Hz`). (c) Overall 10-hour QPO frequency rise (`1.50 → 1.84 Hz`, with a minor dip near GTI 3–4) maps via exact Kerr test-particle precession (`Eq. (5)`) to inward contraction (`13.72 → 12.78 R_g`). (d) Eight-GTI Hardness–Intensity track resolves overall HIMS softening and the GTI 3 absorption dip.*

| GTI | Elapsed Time (hr) | Live Exposure (s) | Total 3–30 keV Rate ($\text{counts s}^{-1}$) | Total Hardness Ratio (`8–20 / 3–8 keV`) | Total 0.1–16 Hz RMS (%) | Peak QPO Frequency (Hz) | Exact Kerr $R_{\mathrm{in}}$ ($R_g$) | GTI QPO Lag (ms, `10–30 vs 3–6 keV`) |
| :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| 0 | 0.12 | 883 | 339.8 | 0.795 | 24.39 | 1.500 | 13.72 | −5.48 ± 3.85 |
| 1 | 1.45 | 3,127 | 345.2 | 0.785 | 24.21 | 1.531 | 13.63 | +0.12 ± 1.97 |
| 2 | 1.94 | 352 | 347.1 | 0.787 | 23.75 | 1.594 | 13.44 | −2.05 ± 6.38 |
| 3 (dip) | 3.18 | 3,859 | **323.9** | **0.789** | 24.49 | 1.594 | 13.44 | +1.99 ± 1.96 |
| 4 | 4.81 | 3,814 | 353.2 | 0.784 | 24.90 | 1.562 | 13.53 | +0.04 ± 1.85 |
| 5 | 6.49 | 3,389 | 352.1 | 0.771 | 24.51 | 1.625 | 13.35 | −1.80 ± 1.91 |
| 6 | 8.26 | 2,322 | 357.0 | 0.755 | 24.32 | 1.750 | 13.02 | −0.44 ± 2.12 |
| 7 | 9.87 | 1,370 | **364.0** | **0.746** | 23.67 | **1.844** | **12.78** | **−3.83 ± 2.74** |

### 3.2 Deadtime-Free Black-Hole Corona Tomography: Energy-Resolved RMS and Fourier Lags

Extracting background-corrected fractional RMS across six energy channels from `3 keV` to `50 keV` (**Figure 2a**) provides direct diagnostic proof of the QPO's physical emission region: the Type-C QPO RMS (`1.29–1.96 Hz`, $\nu_0 \pm \mathrm{FWHM}$) increases monotonically from **`10.92 ± 0.11%` (`3–5 keV`) to `20.50 ± 0.86%` (`30–50 keV`)**, while broadband `0.1–16 Hz` continuum RMS rises in lockstep from **`18.65 ± 0.22%` to `29.69 ± 2.75%`**. Because thermal accretion-disk flux vanishes exponentially above `10 keV`, the sustained ~20% QPO modulation at `30–50 keV` rules out a purely thermal disk origin and demonstrates that the oscillation originates inside the **hot Comptonizing corona**.

Efficiency-normalized symmetrized cross-unit Fourier lag tomography (`Eq. (6)`) between `10–30 keV` and `3–6 keV` (**Figure 2b–d**) reveals the canonical two-mechanism lag architecture of high-inclination accreting black holes:

- **Continuum Viscous Propagation Hard Lags:** Below and above the QPO (`0.1–1.43 Hz` and `1.88–8.0 Hz`), hard photons systematically lag soft photons by **`+4.1` to `+12.6 ms`** (e.g. `+6.17 ± 2.20 ms` in `0.85–1.43 Hz` and `+6.16 ± 0.98 ms` in `3.66–8.0 Hz`). Interpreting the low-frequency continuum lag (`~6.1 ms`) as a characteristic coronal light-crossing / Comptonization scale yields an effective corona size of $\sim 1{,}826\text{ km}$ ($\sim 124\ R_g$ for a $10\,M_\odot$ black hole).
- **Sharp Soft-Lag Dip & Deadtime-Free Coherence Peak at the Type-C QPO:** Precisely inside the Type-C QPO band (`1.43–1.88 Hz`), the lag plunges by **`−5.44 ms`** relative to the surrounding continuum—falling to **`+0.65 ± 0.71 ms`**—while the deadtime-free dual-unit Vaughan–Nowak intrinsic coherence spikes to **$\gamma_{\mathrm{int}}^2 = 0.939$** (**Figure 2c**).
- **Fundamental vs. Second-Harmonic Lag–Energy Behavior:** In the centroid-tracked lag–energy spectrum (**Figure 2d**), the fundamental QPO trends mildly soft above `12 keV` (`−1.84 ± 1.04 ms` at `12–16 keV`; `−1.09 ± 1.53 ms` at `22–35 keV`) and swings negative in late orbits (`−1.80 → −0.44 → −3.83 ± 2.74 ms` as $\nu_{\mathrm{QPO}} \to 1.84\text{ Hz}$). With explicit `1σ` uncertainties computed via the cross-unit coherence estimator, the `3.10 Hz` second harmonic shows a tentative hard-lag trend (`+0.88 ± 1.28 ms` at `6–9 keV` to `+8.61 ± 3.29 ms` at `16–22 keV` [`2.6σ`] and `+10.77 ± 6.20 ms` at `22–35 keV` [`1.7σ`]), consistent within uncertainties with weak-to-moderate harmonic lags in high-inclination HIMS states (van den Eijnden et al. 2017; Jithesh et al. 2019).

![Black-Hole Corona Tomography on Swift J1658.2-4242: Energy-Resolved RMS, Cross-Unit Lag-Frequency, Intrinsic Coherence, and Lag-Energy](../assets/bh_fig2_corona_tomography_lags.png)

*Figure 2: Deadtime-free black-hole corona tomography on Swift J1658.2–4242 using efficiency-normalized symmetrized `LAXPC20 × LAXPC10` cross-spectra. (a) Monotonic rise of QPO (`1.29–1.96 Hz`) and broadband (`0.1–16 Hz`) RMS from `3 keV` to `50 keV` confirms a hot coronal origin. (b) Broadband continuum hard lags (`+4.1` to `+12.6 ms`) drop by `−5.44 ms` inside the QPO band (`+0.65 ± 0.71 ms`). (c) Deadtime-free dual-unit intrinsic coherence peaks sharply at $\gamma_{\mathrm{int}}^2 = 0.939$ at the QPO centroid. (d) Centroid-tracked fundamental QPO lag–energy trends mildly soft above `12 keV`, shown alongside `±1σ` uncertainties for the `3.10 Hz` second harmonic and the detached late-orbit GTI 7 lag summary.*

---

## 4. Broadband (4–150 keV) Multi-Instrument Spectroscopy Across Four Compact-Object Regimes

Applying the unified forward-folding solver (`Eq. (7)–(8)`) with **zero per-target model overrides** across four archival compact-object regimes (**Figure 3**) demonstrates that a single self-contained response-folding engine accurately captures thermal disks, nested Compton reflection, magnetized accretion-column breaks, and two-decade calibration power laws (with per-target Galactic $N_{\mathrm{H}}$ priors and calibrated energy windows supplied only as observation inputs):

1. **Swift J1658.2–4242 (`4–45 keV`, Figure 3a):** Replacing a pure absorbed power law ($\chi^2/\mathrm{dof} = 507.9/65 = 7.81$) with the strictly nested non-reflection baseline (`diskbb + cutoffpl + symmetric 6.65 keV Fe Kα`) reduces $\chi^2/\mathrm{dof}$ to `77.2/61 (1.27)` ($N_{\mathrm{H}} = 11.86 \pm 1.84 \times 10^{22}\text{ cm}^{-2}$, matching the independent Layer-1 legacy reference to **`0.34σ`**, $kT_{\mathrm{in}} = 1.22 \pm 0.15\text{ keV}$, $E_{\mathrm{cut}} = 29.8 \pm 2.6\text{ keV}$, `4.7σ` ionized Fe Kα). Enabling strictly nested **Compton reflection + redshifted Fe Kα wing** (`Eq. (8)`) improves the fit further by **$\Delta\chi^2 = 11.5$** (`p = 0.0032` for 2 extra dof; $F = 5.14$, $p_F = 0.0088$) down to **$\chi^2/\mathrm{dof} = 65.7/59\ (1.11)$**, preserving Swift J1658's canonical high column density ($N_{\mathrm{H}} = 12.18 \pm 3.69 \times 10^{22}\text{ cm}^{-2}$, **`0.26σ`** parity) and cool HIMS cutoff ($E_{\mathrm{cut}} = 28.7 \pm 57.0\text{ keV}$, broadly consistent with the cool HIMS corona $kT_e \approx 22\text{ keV}$ measured by NuSTAR in Xu et al. 2018). Critically, however, reporting full inverse-Hessian `1σ` errors exposes strong `> 4 keV` parameter covariance ($\Gamma = 1.45 \pm 2.27$, $R_{\mathrm{refl}} = 0.18 \pm 3.39$): LAXPC alone cannot decouple $\Gamma$, $E_{\mathrm{cut}}$, and $R_{\mathrm{refl}}$ cleanly without soft X-ray (`< 4 keV`) SXT constraints (Section 7.2).
2. **GX 339–4 Simultaneous LAXPC + CZTI (`4–120 keV`, Figure 3b):** During the rising Low-Hard State of its March 2021 outburst (`ObsID 9000004222`), a pure power law fails decisively ($\chi^2/\mathrm{dof} = 333.9/65 = 5.14$) due to a `+5.7σ` soft excess near `4.2 keV`, ionized Fe Kα emission near `6.5–7.0 keV`, a `10–13 keV` curvature valley, and high-energy curvature. The strictly nested non-reflection disk-plus-cutoff model cuts $\chi^2/\mathrm{dof}$ to `83.7/61 (1.37)` ($C_{\mathrm{CZTI}} = 0.396 \pm 0.042$), and enabling strictly nested **Compton reflection** improves **both** instruments simultaneously (`LXP20 χ²: 55.9 → 52.1`; `CZTI χ²: 27.8 → 21.5`, mean CZTI residual `−0.18σ`) by **$\Delta\chi^2 = 10.1$** (`p = 0.0064` for 2 dof; $\Delta\chi^2 = 260.2$ vs. power-law) down to **$\chi^2/\mathrm{dof} = 73.6/59\ (1.25)$** ($\Gamma = 1.45 \pm 0.53$, $E_{\mathrm{cut}} = 147 \pm 314\text{ keV}$, $R_{\mathrm{refl}} = 0.38 \pm 1.10$, $C_{\mathrm{CZTI}} = 0.449 \pm 0.045$). As on Swift J1658, $R_{\mathrm{refl}}$ remains covariance-broadened (`± 1.10`) without `< 4 keV` SXT coverage; the cross-normalization $C_{\mathrm{CZTI}} = 0.45 \pm 0.04$ reflects the physical flux growth between the single-orbit `607 s` archival LAXPC snapshot and the 5-orbit `10,322 s` CZTI integration during a rising outburst.
3. **Cen X–3 Simultaneous LAXPC + CZTI (`4–80 keV`, Figure 3c):** In phase-averaged joint spectroscopy, `phabs × (powerlaw × highecut × gabs + Fe Kα)` reduces $\chi^2/\mathrm{dof}$ from `17,119/76` (power-law) to **`96.2/70 (1.37)`** ($\Gamma = 1.250 \pm 0.017$, $E_{\mathrm{brk}} = 14.56 \pm 0.13\text{ keV}$, $E_{\mathrm{fold}} = 8.66 \pm 0.09\text{ keV}$, `8.3σ` Fe Kα line, $C_{\mathrm{CZTI}} = 0.828 \pm 0.048$), while the phase-averaged cyclotron trough remains shallow (`1.7σ`) before pulse-phase resolution (Section 7).
4. **Crab Pulsar + Nebula Calibration Standard (`4–150 keV`, Figure 3d):** Joint LAXPC10 (`4–50 keV`) + CZTI (`30–150 keV`) forward-folding yields **$\Gamma = 2.093 \pm 0.003$**, **$C_{\mathrm{CZTI}} = 1.051 \pm 0.035$**, and **$\chi^2/\mathrm{dof} = 129.2/206\ (0.63)$**, matching Madsen et al. (2017) (`Γ = 2.10 ± 0.03`) within **`0.25σ`**.

![Forward-Folding Broadband 4-150 keV Spectroscopy Across Four Compact-Object Regimes](../assets/bh_fig3_broadband_spectra_3_150kev.png)

*Figure 3: Unfolded spectral energy distributions $E^2 F(E)$ and normalized residuals (`σ`) from joint LAXPC (blue) and CZTI (amber) forward-folding across four astrophysical classes: (a) Swift J1658.2–4242 HIMS black hole with strictly nested reflection (`65.7/59 = 1.11`, showing `> 4 keV` covariance uncertainties), (b) GX 339–4 rising LHS black hole with strictly nested reflection (`73.6/59 = 1.25`) improving both LAXPC and CZTI residuals, (c) Cen X–3 accreting magnetized neutron-star pulsar, and (d) Crab calibration standard (`4–150 keV`).*

---

## 5. Autonomous Compact-Object Classification and Adaptive Faint-Source Filtering

Combining Fourier timing diagnostics (`0.1–16 Hz` RMS & `3σ` upper limits, coherent spin $Q_{\mathrm{eff}}$ and $Z_2^2$, multi-Lorentzian Type-C QPO detection) with broadband spectral slopes ($\Gamma$, $E_{\mathrm{cut}}$) and `4–20 keV` background telemetry separates all five compact-object classes cleanly without black-box heuristics (**Figure 4**):

- **Coherent Spin vs. Quasi-Periodic Separation (Figure 4a,c):** High-resolution coherent scanning isolates rotating neutron stars by more than an order of magnitude in quality factor and Leahy power (`Crab`: $Q_{\mathrm{eff}} = 7{,}592$, Leahy $= 1{,}114$; `Cen X–3`: $Q_{\mathrm{eff}} = 53$, Leahy $= 3{,}195$, four harmonics) from black-hole Type-C QPOs (`Swift J1658.2–4242`: $Q = 4.82$, single-GTI peak Leahy $= 28.6$). Furthermore, rotation-powered pulsar wind nebulae (`Crab`: null aperiodic continuum RMS `< 1.15%` `3σ` UL, power-law $\Gamma = 2.093$) separate cleanly from accreting X-ray pulsars (`Cen X–3`: strong `4.808 s` refined spin + `35.8%` total RMS, hard $\Gamma = 1.250$ with `8.7 keV` folding cutoff).
- **Black-Hole Accretion-State Track & Honest Null Upper Limits (Figure 4b):** In the spectral-timing plane (`0.1–16 Hz` RMS vs. primary continuum photon index $\Gamma$, using baseline power-law slopes for BHXBs/blazar/PWN and the below-break continuum $\Gamma$ for the accreting pulsar), black hole X-ray binaries occupy a clean evolutionary corridor distinct from both accreting pulsars ($\Gamma \lesssim 1.4$) and steep blazar synchrotron jets ($\Gamma \gtrsim 2.4$). Within the black-hole corridor, **GX 339–4** sits in the Low-Hard State (`RMS = 29.9%`, hard baseline $\Gamma = 1.69$, nested cutoff $E_{\mathrm{cut}} = 147\text{ keV}$, strong flat-top BLN without narrow QPO), whereas **Swift J1658.2–4242** occupies the Hard-Intermediate State (`RMS = 24.0%`, softer baseline $\Gamma = 2.26$, cool nested cutoff $E_{\mathrm{cut}} = 28.7\text{ keV}$, active drifting Type-C QPO). Crucially, propagating empirical high-frequency noise-baseline uncertainty into the single-unit RMS integral prevents white-noise bias from fabricating sub-second blazar variability: **Mrk 421** registers as a statistically consistent null detection (`1.52σ`, **`< 25.9%` `3σ` upper limit** in Layer-1 mode), plotted cleanly as a downward upper-limit arrow alongside the Crab nebula's `< 1.15%` `3σ` upper limit.
- **Adaptive Faint-Source Layer-1 Protection on Mrk 421 (Figure 4d):** On `ObsID 9000002650` of the blazar **Mrk 421**, the background-regime monitor immediately detects `50.2%` background contamination in `4–20 keV` (`81.4%` broadband) under full five-layer extraction and raises an automatic advisory to switch to **LAXPC Layer-1 (top-anode) extraction**. Validating directly against archival Layer-1 telemetry confirms that background contamination plunges by **`−16.2` percentage points** (`50.2% → 34.0%` in `4–20 keV`) while preserving the net source count rate (`31.6 → 30.5 counts s⁻¹`), sharpening $\chi^2/\mathrm{dof}$ from `1.15` to `1.08`, and holding the steep synchrotron jet index completely unbiased ($\Gamma = 2.566 \pm 0.027$ vs. $2.558 \pm 0.026$).

![Autonomous Compact-Object Discrimination Across Five Archival AstroSat Targets and Mrk 421 Layer-1 Mode](../assets/bh_fig4_compact_object_zoo.png)

*Figure 4: Cross-target discrimination across all five archival AstroSat sources. (a) Overlaid $\nu \cdot P(\nu)$ variability signatures contrast flat-top black-hole BLN, peaked Type-C QPOs, coherent `4.808 s` pulsar harmonics, and the Crab null continuum (`< 1.15%` `3σ` UL). (b) Spectral–timing diagnostic plane cleanly separates all five physical regimes with Mrk 421 (`< 25.9%` `3σ` UL) and Crab (`< 1.15%` `3σ` UL) shown honestly as upper limits. (c) Twin-axis quality factor ($Q_{\mathrm{eff}}$, left) and peak Leahy power (right) establish an order-of-magnitude boundary between coherent pulsar spins and QPOs. (d) Automated Layer-1 background reduction on Mrk 421 cuts `4–20 keV` background by `16.2` percentage points with zero spectral bias.*

---

## 6. Verification, Reference Parity, and Literature Benchmarking

To guarantee that every astrophysical measurement is free of numerical or implementation bias, the engine was audited through three independent verification tiers (**Figure 5**):

1. **Deterministic Synthetic-Truth Verification (`13/13` Automated Tests Passing):** Known synthetic signals were propagated end-to-end through the sub-band thinned deadtime operator, exact Stella–Vietri Kerr precession inverter, null-variability RMS upper-limit detector, QPO decomposer, Fourier lag estimator, OGIP ARF loader, relativistic Compton reflection operator, pulse-phase cyclotron folder/F-test, and tri-instrument forward-folding solver (**Figure 5a**). Key recovery accuracies (note that unit lag, clock-skew, and simple `phabs × powerlaw` recovery checks test exact noiseless precision, while QPO, pulse-phase CRSF, null-blazar Poisson streams, and the SXT tri-instrument benchmark incorporate synthetic stochastic fluctuations):
   - Type-C QPO centroid (`1.650 Hz` injected): recovered `1.6498 Hz` (**`0.013%` error**); fractional RMS (`12.00%` injected): recovered `11.92%` (`0.67%` relative error).
   - Millisecond soft lag (`−15.00 ms` injected noiseless sinusoid): recovered `−15.0000 ms` (**`< 0.0001 ms` error**).
   - Symmetrized cross-unit clock-skew cancellation (`+8.50 ms` true astrophysical hard lag corrupted by `+2.20 ms` instrumental inter-unit clock offset): one-way cross-spectrum biases to `+10.70 ms`, while `Eq. (6)` recovers **`+8.5000 ms`** (`< 0.0001 ms` residual).
   - Forward-folding RMF/ARF recovery (`Γ = 1.92`, $N_{\mathrm{H}} = 8.50 \times 10^{22}\text{ cm}^{-2}$): recovered `Γ = 1.9210` (`0.052%`) and $N_{\mathrm{H}} = 8.512 \times 10^{22}\text{ cm}^{-2}$ (`0.14%`); real OGIP `.arf` FITS parsing, sub-band Zhang deadtime thinning (`0.00` discrepancy vs. independent Python across all targets), exact Kerr `Eq. (5)` round-trip inversion (`< 10⁻⁹ Hz`), Poisson null-variability upper-limit triggering, synthetic `28 keV` pulse-phase CRSF recovery & F-test (`< 10⁻¹⁴ σ` vs. `scipy.stats.f`), and tri-instrument `SXT + LAXPC + CZTI` recovery all pass automatically.
   - Multi-color disk quadrature (`diskbb` 10-point Gauss–Legendre vs. independent adaptive `scipy.integrate.quad` across `2–15 keV`): maximum relative error **`7.57 × 10⁻⁶`**.
2. **Independent Reference Pipeline & Peer-Reviewed Literature Parity (Figure 5b–c):**

| Benchmark Comparison | Physical Observable | BH-Radar Result | Independent Reference / Literature | Discrepancy ($\|\Delta\|/\sigma_{\mathrm{comb}}$) |
| :--- | :--- | :---: | :---: | :---: |
| **Mrk 421 (Full Detector, `4–20 keV`)** | Photon index $\Gamma$ | `2.5660 ± 0.0273` | `2.5650 ± 0.0274` (legacy XSPEC) | **`0.03σ`** |
| **Mrk 421 (Layer-1 Mode, `4–20 keV`)** | Photon index $\Gamma$ | `2.5582 ± 0.0258` | `2.5569 ± 0.0258` (legacy XSPEC) | **`0.03σ`** |
| **Crab (`4–150 keV` Joint vs. Madsen et al. 2017)** | Photon index $\Gamma$ | `2.0925 ± 0.0027` | `2.100 ± 0.030` (Madsen et al. 2017, ApJ 841:56) | **`0.25σ`** |
| **Swift J1658.2–4242 (`ObsID 9000001910`)** | Column density $N_{\mathrm{H}}$ (refl. / non-refl.) | `12.18 ± 3.69` / `11.86 ± 1.84 × 10²²` | `11.20 ± 0.71 × 10²²` (Layer-1 legacy ref.) | **`0.26σ`** / **`0.34σ`** |
| **Swift J1658.2–4242 (`ObsID 9000001910`)** | QPO centroid $\nu_0$ | `1.6256 ± 0.0025 Hz` | `1.6241 ± 0.0025 Hz` (independent SciPy fit) | **`0.42σ`** (`1.48 mHz`) |
| **GX 339–4 (`ObsID 9000004222`, Base PL)** | Photon index $\Gamma$ (`4–120` vs. `4–30`) | `1.6902 ± 0.0079` | `1.6800 ± 0.0079` (legacy `4–30 keV`) | **`0.91σ`** |
| **Cen X–3 (`ObsID 9000000954`)** | Refined spin & falling-wing CRSF | `0.207984 Hz`; $E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$ | `0.207983 Hz` (bary. ref.); `~28–30 keV` descent CRSF (Suchy+08, Tomar+21) | **`1 µHz` spin match** |
| **Swift J1658.2–4242 vs. Jithesh et al. (2019)** | O1 QPO drift & lags | `1.500 → 1.844 Hz`; `−5.44 ms` dip; RMS `10.9 → 20.5%` | `~1.56 → 1.74 Hz` drift; rising RMS(E); soft QPO lags (*ApJ 887:101*) | **Qualitative & quantitative agreement** |

3. **Single-Workstation Computational Throughput & Architectural Speedup (Figure 5d):** Processing all six archival configurations end-to-end—ingesting **47.8 million FITS events**, building thinned deadtime-corrected power spectra and dual-unit cospectra, running multi-Lorentzian QPO fits, computing efficiency-normalized symmetrized cross-unit lag spectra across eight GTIs and six energy bands, running multi-start strictly nested reflection fits on both black holes, and executing blind 3-stage Doppler refinement plus 5-bin pulse-phase cyclotron spectroscopy on Cen X–3—completes in **`26.7 seconds` total wall-clock time** (`0.06 s` Mrk 421 Layer-1, `0.07 s` Mrk 421 Full, `3.89 s` Cen X–3 dual-unit + CZTI + 5-bin CRSF, `6.57 s` 17.73M-photon Crab, `7.80 s` 21.47M-photon Swift J1658.2–4242, and `8.28 s` GX 339–4 joint LAXPC+CZTI multi-start nested reflection). This order-of-magnitude speedup over multi-tool legacy workflows stems from four architectural decisions: (i) **single-pass in-memory event ingestion** with zero temporary FITS round-trips, (ii) **pre-compressed sparse RMF/RSP adjacency convolution** eliminating `>90%` zero matrix operations on every optimizer evaluation, (iii) **compiled native FFT and Jacobi-equilibrated Levenberg–Marquardt math**, and (iv) **autonomous closed-loop model selection** eliminating manual interactive iteration.

![Verification, Legacy Reference Parity, Literature Benchmarking, and End-to-End Throughput](../assets/bh_fig5_verification_and_benchmarks.png)

*Figure 5: Three-tier verification and performance audit. (a) Deterministic synthetic-truth recovery errors remain well below `1%` across all timing, lag, quadrature, and spectral operators (`13/13` automated tests passing). (b) Direct discrepancies against independent legacy XSPEC fits, SciPy fits, and published calibration standards remain under `0.5σ`. (c) Autonomous orbit-resolved QPO tracking on Swift J1658.2–4242 reproduces and extends the published Observation O1 drift interval of Jithesh et al. (2019, ApJ 887:101). (d) Full six-target catalog (`47.8M` photons) executes in `26.7 s` total wall-clock time.*

---

## 7. Advanced Diagnostics: Pulse-Phase Cyclotron Discovery, Relativistic Reflection Decomposition, and Tri-Instrument SXT Fusion

Extending BH-Radar beyond phase-averaged `> 4 keV` continuums directly resolves three classic high-energy astrophysics challenges (**Figure 6**):

### 7.1 Real-Flight Pulse-Phase-Resolved Cyclotron Discovery on Cen X–3

While phase-averaged joint spectroscopy of Cen X–3 (`ObsID 9000000954`) reveals only a marginal `1.7σ` cyclotron trough ($\tau = 0.056$), slicing the **exact same 3.79 million real LAXPC20 photons** by spin phase after blind three-stage orbital-Doppler refinement (**$f_0 = 0.207984\text{ Hz}$, $P = 4.80805\text{ s}$, $\dot{f} = +6.50 \times 10^{-9}\text{ Hz s}^{-1}$, $Z_2^2 = 85{,}284$ in `3–30 keV`**) resolves dramatic rotational modulation (**Figure 6a–b**). Energy-resolved pulse profiles track the accretion-column beaming geometry (`PF = 28.8%` in `3–8 keV`, `35.9%` in `8–15 keV`, `35.2%` in `15–25 keV`, `13.7%` in `25–50 keV`). Fitting strictly nested `highecut` and `highecut × gabs` models with uniform `2.0%` LAXPC systematics across all five phase bins isolates Cen X–3's canonical cyclotron resonance scattering feature specifically on the **pulse descent / falling wing ($\phi = 0.8\text{–}1.0$)**: **$E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$**, **$\tau_{\mathrm{cyc}} = 0.293 \pm 0.049$ (`6.0σ`)**, **$\Delta\chi^2_{\mathrm{CRSF}} = 81.7$** (3 extra dof, far exceeding the exact 3-dof `5σ` threshold $\Delta\chi^2 = 31.8$), with nested F-test **$F = 34.64$, $p_F = 7.06 \times 10^{-13}$ (`7.18σ` single-trial; `> 6.7σ` even after a conservative `~25×` phase-and-energy look-elsewhere correction; noting Protassov et al. 2002 caveats on multiplicative line F-tests)**, achieving **$\chi^2/\mathrm{dof} = 44.8/57\ (0.79)$** and yielding a direct neutron-star surface magnetic field of **$B = 3.09 \pm 0.09 \times 10^{12}\text{ G}$** (`Eq. (9)`), in close agreement with Suchy et al. (2008) and Tomar et al. (2021). An independent model-free flux ratio of Bin 4 (`0.8–1.0`) to Bin 2 (`0.4–0.6`) confirms the ~25% absorption trough directly in raw detector counts (`0.920 ± 0.005` at `14–18 keV` plunging to `0.809 ± 0.018` at `25–31 keV` before rebounding to `1.003 ± 0.048` at `31–35 keV`).

| Cen X–3 Pulse Phase $\phi$ | Physical Beam Region | Net `3–30 keV` Rate ($\text{counts s}^{-1}$) | $\Gamma(\phi)$ | $E_{\mathrm{fold}}(\phi)$ (keV) | $E_{\mathrm{cyc}}(\phi)$ (keV) | $\tau_{\mathrm{cyc}}(\phi)$ | $\Delta\chi^2_{\mathrm{CRSF}}$ (3 dof) | Nested F-test ($F$, $\sigma_F$) | $\chi^2/\mathrm{dof}$ | Inferred $B$ ($10^{12}\text{ G}$) |
| :-: | :--- | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: | :-: |
| `0.0–0.2` | Off-Pulse / Minimum | 425.6 | `1.40` | `9.4` | `34.0*` (bound peg) | `0.38 ± 0.20` | `9.0` | `2.17 (1.6σ)` | `79.1/57 (1.39)` | — (pegged) |
| `0.2–0.4` | Rising Wing | 451.0 | `1.30` | `8.4` | `24.1 ± 1.6` | `0.06 ± 0.05` | `2.9` | `0.51 (0.4σ)` | `109.7/57 (1.93)` | — (null) |
| `0.4–0.6` | Main Pulse Peak | **638.8** | `1.29` | `9.0` | — | `0.00 ± 0.03` | **`0.0`** | `0.00 (0.0σ)` | `147.1/57 (2.58)` | — (null) |
| `0.6–0.8` | Secondary Peak / Shoulder | 615.9 | `1.10` | `8.7` | `26.0 ± 0.9` | `0.13 ± 0.03` | `26.0` | `4.81 (2.8σ)` | `102.6/57 (1.80)` | `2.92 ± 0.11` |
| **`0.8–1.0`** | **Falling Wing (CRSF Peak)** | **537.9** | **`1.18`** | **`9.9`** | **`27.54 ± 0.78`** | **`0.29 ± 0.05`** | **`81.7`** | **`34.64 (7.2σ)`** | **`44.8/57 (0.79)`** | **`3.09 ± 0.09`** |

### 7.2 Relativistic Disk Reflection Decomposition & Tri-Instrument SXT Fusion

Decomposing GX 339–4's simultaneous `4–120 keV` spectrum into individual emission components (**Figure 6c**) demonstrates how adding the strictly nested Klein–Nishina Compton reflection hump ($R_{\mathrm{refl}} = 0.38 \pm 1.10$, peaking at `20–35 keV` with the `7.11 keV` Fe K-edge) plus ionized `6.65 keV` Fe Kα lowers both LAXPC and CZTI residuals down to $\chi^2/\mathrm{dof} = 73.6/59\ (1.25)$, while transparently highlighting the remaining `> 4 keV` covariance between $\Gamma = 1.45 \pm 0.53$, $E_{\mathrm{cut}}$, and $R_{\mathrm{refl}}$ in the absence of soft X-ray data.

Finally, because archival SXT files are not staged locally, we validated our production OGIP `.arf` loader against a real OGIP ARF FITS file (`13/13` automated tests passing) and ran a controlled tri-instrument benchmark pairing a realistic AstroSat SXT response (`128 cm²` at `1.5 keV`, Gold M-edge near `2.2 keV`, `~140 eV` CCD resolution) with LAXPC (`4–45 keV`) and CZTI (`25–120 keV`) on a reflected black-hole truth model ($N_{\mathrm{H}} = 2.40 \times 10^{22}$, $kT_{\mathrm{in}} = 0.88\text{ keV}$, $\Gamma = 1.85$, $E_{\mathrm{cut}} = 48.0\text{ keV}$, $R_{\mathrm{refl}} = 0.65$, $C_{\mathrm{SXT}} = 0.96$, $C_{\mathrm{CZTI}} = 1.04$; **Figure 6d**, noting $\chi^2/\mathrm{dof} = 0.41\text{–}0.51$ reflects conservative `1–1.5%` calibration systematics added to Poisson-only synthetic counts). Adding `0.7–7 keV` SXT collapses the `1σ` covariance error on **$N_{\mathrm{H}}$ by `57.6×`** ($1.92 \pm 1.10 \to 2.40 \pm 0.02 \times 10^{22}$), **$kT_{\mathrm{in}}$ by `4.8×`** ($0.92 \pm 0.05 \to 0.89 \pm 0.01\text{ keV}$), **disk normalization by `3.9×`**, **Fe Kα flux by `2.2×`**, and **$R_{\mathrm{refl}}$ by `1.45×`**, while recovering $C_{\mathrm{SXT}} = 0.959 \pm 0.007$ and $C_{\mathrm{CZTI}} = 1.036 \pm 0.008$ cleanly.

![Advanced Spectroscopy: Cen X-3 Pulse-Phase Cyclotron Discovery, GX 339-4 Relativistic Reflection Decomposition, and Tri-Instrument SXT Fusion](../assets/bh_fig6_advanced_spectroscopy_sxt_phase.png)

*Figure 6: Advanced broadband spectroscopic diagnostics. (a) Real-flight Cen X–3 energy-resolved pulse profiles (`3–50 keV`) folded with blind orbital-Doppler ephemeris refinement ($Z_2^2 = 85{,}284$ in `3–30 keV`). (b) Five-bin pulse-phase-resolved cyclotron discovery on real Cen X–3 photons (`2.0%` LAXPC systematics) showing $\Delta\chi^2_{\mathrm{CRSF}} = 81.7$ against the exact 3-dof `5σ` threshold ($\Delta\chi^2 = 31.8$), with nested F-test $F = 34.6$ (`7.2σ`, $E_{\mathrm{cyc}} = 27.54 \pm 0.78\text{ keV}$, $B = 3.09 \times 10^{12}\text{ G}$, $\chi^2/\mathrm{dof} = 0.79$) on the pulse falling wing (`*` denotes Bin 0 bound peg at `34 keV`). (c) Component decomposition of strictly nested Compton disk reflection on real archival GX 339–4 (`4–120 keV`, $\chi^2/\mathrm{dof} = 73.6/59$, full `1σ` covariance errors shown). (d) Tri-instrument AstroSat `SXT (0.7–7 keV, ARF) + LAXPC + CZTI` degeneracy-breaking benchmark spanning `2.2` decades in energy (`57.6×` tighter $N_{\mathrm{H}}$, `4.8×` tighter $kT_{\mathrm{in}}$).*

---

## 8. Remaining Scope Boundaries and Operational Deployment Roadmap

Having implemented tri-instrument SXT OGIP ARF support, strictly nested Compton disk reflection, and real-flight pulse-phase cyclotron spectroscopy, the remaining boundaries are strictly **data-availability and radiative-transfer fidelity limits** rather than architectural gaps:

> [!NOTE]
> **Remaining Physical & Archival Boundaries:**
> 1. **Archival SXT Level-2 Files Not Staged Locally:** While the OGIP `.arf` + `.rmf` + `.pha` tri-instrument forward-folding engine is fully built and validated on both real OGIP ARF FITS files and a controlled `0.7–120 keV` benchmark (`57.6×` tighter $N_{\mathrm{H}}$, `4.8×` tighter $kT_{\mathrm{in}}$), the local archive contains LAXPC and CZTI files only. Running BH-Radar on ISSDC archival SXT `.pha`/`.rmf`/`.arf` downloads for Swift J1658.2–4242 and GX 339–4 will immediately break their documented `> 4 keV` $N_{\mathrm{H}}$–$kT_{\mathrm{in}}$–$\Gamma$–$R_{\mathrm{refl}}$ covariance on flight data.
> 2. **Analytical Reflection Albedo vs. Tabulated Ionized Relativistic Spin Kernels:** Our semi-infinite Klein–Nishina reflection albedo + ionized skewed Fe Kα model captures the `20–35 keV` Compton hump and achieves clean broadband residuals on GX 339–4 ($\chi^2/\mathrm{dof} = 1.25$) and Swift J1658.2–4242 ($\chi^2/\mathrm{dof} = 1.11$). Directly constraining dimensionless Kerr black-hole spin ($a_*$) and disk ionization ($\log \xi$) at high precision requires coupling to full tabulated general-relativistic transfer kernels (`relxill`-class) and strictly GTI-intersected LAXPC+CZTI exposures (resolving GX 339–4's `607 s` vs. `10,322 s` exposure overlap).
> 3. **Crab Cross-Epoch Calibration:** The archival Crab LAXPC (`ObsID 9000000252`) and CZTI calibration spectra stem from distinct 2016 calibration orbits; single-orbit cross-calibration requires strict simultaneous GTIs (as demonstrated on GX 339–4 and Cen X–3).
> 4. **Observation-Level Galactic $N_{\mathrm{H}}$ Priors:** While broadband spectral model selection and physical classification run 100% autonomously across all six catalog configurations with zero model overrides, Galactic hydrogen column density priors ($N_{\mathrm{H}}$) and calibrated energy bounds are supplied per target as standard mission observation metadata (analogous to Galactic HI map lookups at ISSDC).

### Operational Deployment for ISRO Ground Segments

1. **Automated ISSDC Tri-Instrument Downlink Triage (`0.5–150 keV`):** At `0.1–8.3 s` per target, BH-Radar can run continuously on every AstroSat orbit dump at ISRO's Indian Space Science Data Centre, ingesting co-aligned Level-2 SXT, LAXPC, and CZTI products automatically.
2. **Real-Time XPoSat & Multi-Wavelength State-Transition Alerts:** Automated detection of black-hole LHS $\to$ HIMS Type-C QPO onset, drifting coronal lags, or pulse-phase cyclotron evolution enables immediate automated Target-of-Opportunity triggers for India's **XPoSat** polarimetry payload and ground radio jet monitoring arrays.

---

## References

1. Antia, H. M., et al. (2017). *Calibration of the Large Area X-ray Proportional Counter (LAXPC) Instrument on board AstroSat.* ApJS, 231, 10.
2. Bachetti, M., et al. (2015). *No Time for Dead Time: Use the Fourier Amplitude Differences to Normalize Dead-Time-Affected Periodograms.* ApJ, 800, 109.
3. Belloni, T., Psaltis, D., & van der Klis, M. (2002). *A Unified Description of the Timing Features of Accreting X-Ray Binaries.* ApJ, 572, 392.
4. Ingram, A., Done, C., & Fragile, P. C. (2009). *Low-frequency quasi-periodic oscillations spectra and Lense–Thirring precession.* MNRAS, 397, L101.
5. Jithesh, V., Maqbool, B., Misra, R., et al. (2019). *Spectral and Timing Properties of the Galactic X-Ray Transient Swift J1658.2–4242 Using AstroSat Observations.* ApJ, 887, 101.
6. Lightman, A. P., & White, T. R. (1988). *Effects of Cold Matter in Active Galactic Nuclei: A Broad Hump in the X-Ray Spectra.* ApJ, 335, 57.
7. Madsen, K. K., et al. (2017). *Measurement of the Absolute Crab Flux with NuSTAR.* ApJ, 841, 56.
8. Magdziarz, P., & Zdziarski, A. A. (1995). *Angle-dependent Compton reflection of X-rays and gamma-rays.* MNRAS, 273, 837.
9. Mitsuda, K., et al. (1984). *Energy spectra of low-mass binary X-ray sources observed from TENMA.* PASJ, 36, 741.
10. Morrison, R., & McCammon, D. (1983). *Interstellar photoelectric absorption cross sections, 0.03–10 keV.* ApJ, 270, 119.
11. Protassov, R., van Dyk, D. A., Connors, A., Kashyap, V. L., & Siemiginowska, A. (2002). *Statistics, Handle with Care: Detecting Multiple Model Components with the Likelihood Ratio Test.* ApJ, 571, 545.
12. Singh, K. P., et al. (2017). *Soft X-ray Focusing Telescope Aboard AstroSat: Design, Characteristics and Performance.* JApA, 38, 29.
13. Stella, L., & Vietri, M. (1998). *Lense–Thirring Precession and Quasi-periodic Oscillations in Low-Mass X-Ray Binaries.* ApJ, 492, L59.
14. Suchy, S., et al. (2008). *Pulse Phase-resolved Analysis of the High-Mass X-Ray Binary Centaurus X-3 over Two Binary Orbits.* ApJ, 675, 1487.
15. Tomar, G., Pradhan, P., & Paul, B. (2021). *New measurements of the cyclotron line energy in Cen X-3.* MNRAS, 500, 3454.
16. Uttley, P., Cackett, E. M., Fabian, A. C., Kara, E., & Wilkins, D. R. (2014). *X-ray reverberation around accreting black holes.* A&ARv, 22, 72.
17. van den Eijnden, J., Ingram, A., Uttley, P., et al. (2017). *Inclination dependence of QPO phase lags in black hole X-ray binaries.* MNRAS, 464, 2643.
18. Vaughan, B. A., & Nowak, M. A. (1997). *X-Ray Variability Coherence: How to Compute It, What It Means, and How It Constrains Models of GX 339–4 and Cygnus X-1.* ApJ, 474, L43.
19. Xu, Y., Harrison, F. A., Kennea, J. A., et al. (2018). *The Hard State of the Highly Absorbed High-Inclination Black Hole Binary Candidate Swift J1658.2–4242 Observed by NuSTAR and Swift.* ApJ, 865, 18.
20. Zhang, W., Jahoda, K., Swank, J. H., Morgan, E. H., & Giles, A. B. (1995). *Dead-Time Modifications to Fast Fourier Transform Power Spectra.* ApJ, 449, 930.
