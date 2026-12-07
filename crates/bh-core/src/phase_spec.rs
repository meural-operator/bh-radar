//! Real-flight Pulse-Phase-Resolved Cyclotron Spectroscopy & Energy-Resolved Pulse Profiles
//! for Accreting Magnetized Neutron Star Pulsars (e.g. AstroSat LAXPC Cen X-3, `ObsID 9000000954`).
//!
//! Pipeline:
//! 1. Refines the coherent spin frequency `f0` and orbital Doppler frequency derivative `fdot`
//!    via fast 2D epoch-folding + Rayleigh harmonic maximization (`Z_2^2`).
//! 2. Aligns pulse phase `phi = 0` to the `3-30 keV` flux minimum and extracts 32-bin
//!    energy-resolved pulse profiles (`3-8`, `8-15`, `15-25`, `25-50 keV`).
//! 3. Slices all calibrated events into `N_phase = 5` equal phase intervals, builds exact
//!    per-phase OGIP channel spectra, subtracts the archival shifted background, and forward-folds
//!    both `phabs*(pl*highecut + Fe K-alpha)` (null) and `phabs*(pl*highecut*gabs + Fe K-alpha)`
//!    (CRSF) to track `Gamma(phi)`, `E_fold(phi)`, `E_cyc(phi)`, `tau_cyc(phi)`, `Delta chi^2_CRSF`,
//!    and inferred surface magnetic field `B_12(phi)` across the neutron star's rotation.

use std::f64::consts::TAU;

use serde::{Deserialize, Serialize};

use crate::ingest::{CalibratedEventStream, OgipResponse, OgipSpectrum};
use crate::spectrum::{fit_broadband_spectrum, SpectralDataset, SpectralModelKind};

/// Gravitational redshift factor `1 + z` for a canonical `1.4 M_sun, R = 10 km` neutron star.
pub const NS_GRAV_REDSHIFT_1PZ: f64 = 1.30;

/// Energy-resolved 32-bin folded pulse profile.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EnergyPulseProfile {
    pub band_label: String,
    pub e_lo_kev: f64,
    pub e_hi_kev: f64,
    pub phase_centers: Vec<f64>,
    pub rate_cps: Vec<f64>,
    pub rate_err_cps: Vec<f64>,
    pub normalized_intensity: Vec<f64>,
    pub pulsed_fraction_pct: f64,
}

/// Fitted spectral parameters & cyclotron resonance significance in one pulse-phase bin.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PhaseBinSpectrumFit {
    pub bin_index: usize,
    pub phase_lo: f64,
    pub phase_hi: f64,
    pub phase_label: String,
    pub n_photons: usize,
    pub net_rate_3_30_cps: f64,
    pub gamma: f64,
    pub gamma_err: f64,
    pub e_break_kev: f64,
    pub e_break_err_kev: f64,
    pub e_fold_kev: f64,
    pub e_fold_err_kev: f64,
    pub fe_ka_norm: f64,
    pub fe_ka_err: f64,
    pub e_cyc_kev: f64,
    pub e_cyc_err_kev: f64,
    pub sigma_cyc_kev: f64,
    pub tau_cyc: f64,
    pub tau_cyc_err: f64,
    pub chi2_null: f64,
    pub dof_null: usize,
    pub chi2_crsf: f64,
    pub dof_crsf: usize,
    pub delta_chi2_crsf: f64,
    pub reduced_chi2_crsf: f64,
    /// Exact nested F-test statistic `F = ((chi2_null - chi2_crsf) / ddof) / (chi2_crsf / dof_crsf)`.
    #[serde(default)]
    pub f_stat_crsf: f64,
    /// Exact upper-tail F-distribution p-value `P(F_{ddof, dof_crsf} >= F)` (3 extra free params).
    #[serde(default)]
    pub f_pvalue_crsf: f64,
    /// Two-sided Gaussian-equivalent F-test significance `Phi^-1(1 - p_F / 2)` (sigma).
    #[serde(default)]
    pub f_sigma_crsf: f64,
    /// `true` if `E_cyc` pegged against the search box boundary (`[24.0, 34.0] keV`).
    #[serde(default)]
    pub e_cyc_bound_pegged: bool,
    /// Inferred surface magnetic field `B = E_cyc * (1 + z) / 11.57` in units of `10^12 G`.
    pub inferred_b_1e12_g: f64,
    pub flux_3_30_cgs: f64,
}

/// Complete pulse-phase-resolved cyclotron spectroscopy report for an accreting pulsar.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PulsePhaseSpectroscopyReport {
    pub f0_refined_hz: f64,
    pub period_refined_s: f64,
    pub fdot_orbital_hz_per_s: f64,
    pub t_ref_s: f64,
    pub phase_zero_offset: f64,
    pub peak_z2_2_refined: f64,
    pub n_phase_bins: usize,
    pub energy_profiles: Vec<EnergyPulseProfile>,
    pub phase_fits: Vec<PhaseBinSpectrumFit>,
    pub max_delta_chi2_crsf: f64,
    pub peak_crsf_phase_bin: usize,
    pub peak_crsf_e_kev: f64,
    pub peak_crsf_b_1e12_g: f64,
}

fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * TAU.ln() + (z + 0.5) * t.ln() - t + x.ln()
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    const MAX_IT: usize = 200;
    const EPS: f64 = 3.0e-14;
    const FPMIN: f64 = 1.0e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_IT {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

fn reg_inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        (bt * betacf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * betacf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    }
}

fn erfc_pos(z: f64) -> f64 {
    if z <= 0.0 {
        return 1.0;
    }
    let inv_sqrt_pi = std::f64::consts::FRAC_2_SQRT_PI * 0.5;
    if z < 3.5 {
        // Exact Taylor series for erf(z) = (2/sqrt(pi)) * exp(-z^2) * sum 2^k z^(2k+1) / (2k+1)!!
        let mut term = z;
        let mut sum = term;
        for k in 1..100 {
            term *= 2.0 * z * z / (2 * k + 1) as f64;
            sum += term;
            if term.abs() < 1e-16 * sum.abs() {
                break;
            }
        }
        (1.0 - std::f64::consts::FRAC_2_SQRT_PI * (-z * z).exp() * sum).clamp(0.0, 1.0)
    } else {
        // Lentz continued fraction for erfc(z) = (exp(-z^2)/sqrt(pi)) / (z + 0.5/(z + 1/(z + ...)))
        const FPMIN: f64 = 1.0e-300;
        let mut b = z;
        let mut c = 1.0 / FPMIN;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..200 {
            let an = 0.5 * i as f64;
            b = z;
            d = an * d + b;
            if d.abs() < FPMIN {
                d = FPMIN;
            }
            c = b + an / c;
            if c.abs() < FPMIN {
                c = FPMIN;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-14 {
                break;
            }
        }
        (inv_sqrt_pi * (-z * z).exp() * h).clamp(0.0, 1.0)
    }
}

/// Compute exact nested F-test statistic `F`, survival probability `p_F = P(F_{ddof, dof_full} >= F)`,
/// and two-sided Gaussian equivalent significance `sigma_F = Phi^-1(1 - p_F / 2)`.
pub fn f_test_survival_and_sigma(
    dchi2: f64,
    ddof: usize,
    chi2_full: f64,
    dof_full: usize,
) -> (f64, f64, f64) {
    if dchi2 <= 0.0 || ddof == 0 || dof_full == 0 || chi2_full <= 0.0 {
        return (0.0, 1.0, 0.0);
    }
    let d1 = ddof as f64;
    let d2 = dof_full as f64;
    let f_stat = (dchi2 / d1) / (chi2_full / d2);
    let x = d2 / (d2 + d1 * f_stat);
    let p_val = reg_inc_beta(0.5 * d2, 0.5 * d1, x).clamp(1e-300, 1.0);
    // Solve erfc(sigma / sqrt(2)) = p_val via monotonic bisection
    let mut lo = 0.0_f64;
    let mut hi = 36.0_f64;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if erfc_pos(mid * std::f64::consts::FRAC_1_SQRT_2) > p_val {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (f_stat, p_val, 0.5 * (lo + hi))
}

#[inline]
fn fold_phase(t: f64, t_ref: f64, f0: f64, fdot: f64, phi0: f64) -> f64 {
    let dt = t - t_ref;
    let cyc = f0 * dt + 0.5 * fdot * dt * dt - phi0;
    cyc.rem_euclid(1.0)
}

/// Compute binned `Z_2^2` (sum of 1st + 2nd harmonic Rayleigh power) on a 32-bin folded histogram.
fn binned_z2_2(times: &[f64], t_ref: f64, f0: f64, fdot: f64) -> f64 {
    const NB: usize = 32;
    let mut hist = [0u64; NB];
    let mut n_tot = 0u64;
    for &t in times {
        let ph = fold_phase(t, t_ref, f0, fdot, 0.0);
        let b = ((ph * NB as f64) as usize).min(NB - 1);
        hist[b] += 1;
        n_tot += 1;
    }
    if n_tot == 0 {
        return 0.0;
    }
    let mut z2 = 0.0;
    for m in 1..=2 {
        let mut c = 0.0;
        let mut s = 0.0;
        for (b, &cnt) in hist.iter().enumerate() {
            let ang = TAU * m as f64 * (b as f64 + 0.5) / NB as f64;
            c += cnt as f64 * ang.cos();
            s += cnt as f64 * ang.sin();
        }
        z2 += (2.0 / n_tot as f64) * (c * c + s * s);
    }
    z2
}

/// Refine `(f0, fdot)` via three-stage blind search across the full FFT resolution cell
/// (`+/- 2.5 mHz`), absorbing binary orbital Doppler curvature cleanly across multi-orbit spans.
fn refine_pulsar_ephemeris(
    ev: &CalibratedEventStream,
    f0_approx: f64,
) -> (f64, f64, f64, f64, f64) {
    let n = ev.times_s.len();
    let t_ref = 0.5 * (ev.times_s[0] + ev.times_s[n - 1]);
    // Deterministic stride (~140,000 photons in 3-30 keV) for ultra-fast <50 ms search
    let stride = (n / 140_000).max(1);
    let sample_t: Vec<f64> = (0..n)
        .step_by(stride)
        .filter(|&i| ev.energies_kev[i] >= 3.0 && ev.energies_kev[i] <= 30.0)
        .map(|i| ev.times_s[i])
        .collect();

    // Stage 1: Blind 1D frequency sweep across full +/- 2.5 mHz FFT bin cell
    let mut best_f = f0_approx;
    let mut best_fd = 0.0_f64;
    let mut best_z = -1.0_f64;
    let df_s1 = 2.5e-5;
    for kf in -100..=100 {
        let f_try = f0_approx + kf as f64 * df_s1;
        let z = binned_z2_2(&sample_t, t_ref, f_try, 0.0);
        if z > best_z {
            best_z = z;
            best_f = f_try;
        }
    }

    // Stage 2: 2D (f, fdot) orbital Doppler refinement around Stage-1 peak
    let f_s2 = best_f;
    let df_s2 = 6.0e-6;
    let dfd_s2 = 2.5e-9;
    for kf in -12..=12 {
        let f_try = f_s2 + kf as f64 * df_s2;
        for kd in -8..=8 {
            let fd_try = kd as f64 * dfd_s2;
            let z = binned_z2_2(&sample_t, t_ref, f_try, fd_try);
            if z > best_z {
                best_z = z;
                best_f = f_try;
                best_fd = fd_try;
            }
        }
    }

    // Stage 3: Ultra-fine 2D zoom
    let f_s3 = best_f;
    let fd_s3 = best_fd;
    let df_s3 = 1.0e-6;
    let dfd_s3 = 5.0e-10;
    for kf in -8..=8 {
        let f_try = f_s3 + kf as f64 * df_s3;
        for kd in -6..=6 {
            let fd_try = fd_s3 + kd as f64 * dfd_s3;
            let z = binned_z2_2(&sample_t, t_ref, f_try, fd_try);
            if z > best_z {
                best_z = z;
                best_f = f_try;
                best_fd = fd_try;
            }
        }
    }

    // Find phase of 3-30 keV pulse minimum using 64 fine bins so phase=0.0 is clean off-pulse trough
    const NM: usize = 64;
    let mut min_hist = [0u64; NM];
    for &t in &sample_t {
        let ph = fold_phase(t, t_ref, best_f, best_fd, 0.0);
        let b = ((ph * NM as f64) as usize).min(NM - 1);
        min_hist[b] += 1;
    }
    let min_bin = min_hist
        .iter()
        .enumerate()
        .min_by_key(|&(_, &c)| c)
        .map(|(idx, _)| idx)
        .unwrap_or(0);
    let phi0 = (min_bin as f64 + 0.5) / NM as f64;

    // Rescale Z_2^2 to the exact 3-30 keV photon count (matching sample_t's energy selection!)
    let n_3_30 = ev
        .energies_kev
        .iter()
        .filter(|&&e| (3.0..=30.0).contains(&e))
        .count();
    let z2_full = best_z * (n_3_30 as f64 / sample_t.len().max(1) as f64);
    (best_f, best_fd, t_ref, phi0, z2_full)
}

/// Execute complete real-flight pulse-phase-resolved cyclotron spectroscopy on an accreting pulsar.
pub fn run_pulse_phase_spectroscopy(
    ev: &CalibratedEventStream,
    phase_avg_spec: &OgipSpectrum,
    bkg_spec: Option<&OgipSpectrum>,
    resp: &OgipResponse,
    f0_approx: f64,
    fixed_nh_1e22: Option<f64>,
) -> PulsePhaseSpectroscopyReport {
    let (f0, fdot, t_ref, phi0, z2_refined) = refine_pulsar_ephemeris(ev, f0_approx);

    // 1. Build 32-bin energy-resolved pulse profiles across 4 diagnostic bands
    const N_PROF: usize = 32;
    let bands = [
        ("3–8 keV", 3.0_f64, 8.0_f64),
        ("8–15 keV", 8.0, 15.0),
        ("15–25 keV", 15.0, 25.0),
        ("25–50 keV", 25.0, 50.0),
    ];
    let mut band_counts = vec![vec![0u64; N_PROF]; bands.len()];
    let n_ch = resp.n_channels;
    const N_PHASE: usize = 5;
    let mut phase_ch_counts = vec![vec![0u64; n_ch]; N_PHASE];
    let mut phase_totals = [0usize; N_PHASE];

    for i in 0..ev.times_s.len() {
        let ph = fold_phase(ev.times_s[i], t_ref, f0, fdot, phi0);
        let p_bin = ((ph * N_PROF as f64) as usize).min(N_PROF - 1);
        let e = ev.energies_kev[i];
        for (bi, &(_, elo, ehi)) in bands.iter().enumerate() {
            if e >= elo && e < ehi {
                band_counts[bi][p_bin] += 1;
                break;
            }
        }
        let s_bin = ((ph * N_PHASE as f64) as usize).min(N_PHASE - 1);
        let ch = ev.channels[i] as usize;
        if ch < n_ch {
            phase_ch_counts[s_bin][ch] += 1;
            phase_totals[s_bin] += 1;
        }
    }

    let exp_prof_bin = (phase_avg_spec.exposure_s / N_PROF as f64).max(1.0);
    let phase_centers: Vec<f64> = (0..N_PROF)
        .map(|b| (b as f64 + 0.5) / N_PROF as f64)
        .collect();
    let mut energy_profiles = Vec::with_capacity(bands.len());
    for (bi, &(lbl, elo, ehi)) in bands.iter().enumerate() {
        let rates: Vec<f64> = band_counts[bi]
            .iter()
            .map(|&c| c as f64 / exp_prof_bin)
            .collect();
        let errs: Vec<f64> = band_counts[bi]
            .iter()
            .map(|&c| (c.max(1) as f64).sqrt() / exp_prof_bin)
            .collect();
        let mean_r = rates.iter().sum::<f64>() / N_PROF as f64;
        let norm_i: Vec<f64> = rates
            .iter()
            .map(|&r| if mean_r > 1e-9 { r / mean_r } else { 1.0 })
            .collect();
        let r_max = rates.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let r_min = rates.iter().copied().fold(f64::INFINITY, f64::min);
        let pf = if r_max + r_min > 1e-9 {
            100.0 * (r_max - r_min) / (r_max + r_min)
        } else {
            0.0
        };
        energy_profiles.push(EnergyPulseProfile {
            band_label: lbl.to_string(),
            e_lo_kev: elo,
            e_hi_kev: ehi,
            phase_centers: phase_centers.clone(),
            rate_cps: rates,
            rate_err_cps: errs,
            normalized_intensity: norm_i,
            pulsed_fraction_pct: pf,
        });
    }

    // 2. Calibrate per-phase live exposure so summed phase spectra match archival OGIP spec flux
    let total_ev_rate: f64 = phase_ch_counts.iter().flat_map(|v| v.iter()).sum::<u64>() as f64
        / phase_avg_spec.exposure_s.max(1.0);
    let spec_tot_rate: f64 = phase_avg_spec.rate_cps.iter().sum();
    let live_scale = if total_ev_rate > 1.0 && spec_tot_rate > 1.0 {
        (total_ev_rate / spec_tot_rate).clamp(0.85, 1.15)
    } else {
        1.0
    };
    let exp_phase_bin = (phase_avg_spec.exposure_s / N_PHASE as f64) * live_scale;

    let phase_labels = [
        "Off-Pulse / Minimum",
        "Rising Wing",
        "Main Pulse Peak",
        "Secondary Peak / Shoulder",
        "Falling Wing",
    ];

    let mut phase_fits = Vec::with_capacity(N_PHASE);
    let mut best_dchi2 = -1.0_f64;
    let mut best_bin = 0usize;
    let mut best_ecyc = 28.0_f64;
    let mut best_b12 = 3.0_f64;

    for pb in 0..N_PHASE {
        let rates: Vec<f64> = phase_ch_counts[pb]
            .iter()
            .map(|&c| c as f64 / exp_phase_bin)
            .collect();
        let errs: Vec<f64> = phase_ch_counts[pb]
            .iter()
            .map(|&c| (c.max(1) as f64).sqrt() / exp_phase_bin)
            .collect();
        let p_spec = OgipSpectrum {
            instrument: phase_avg_spec.instrument.clone(),
            object_name: format!("{} [Phase {pb}]", phase_avg_spec.object_name),
            exposure_s: exp_phase_bin,
            backscal: phase_avg_spec.backscal,
            areascal: phase_avg_spec.areascal,
            channels: phase_avg_spec.channels.clone(),
            rate_cps: rates,
            stat_err_cps: errs,
            quality: phase_avg_spec.quality.clone(),
        };

        // Compute net 3-30 keV count rate in this phase bin
        let mut net_3_30 = 0.0;
        for ch in 0..n_ch.min(p_spec.rate_cps.len()) {
            let em = 0.5 * (resp.ch_e_min_kev[ch] + resp.ch_e_max_kev[ch]);
            if (3.0..=30.0).contains(&em) {
                let bk = bkg_spec
                    .and_then(|b| b.rate_cps.get(ch).copied())
                    .unwrap_or(0.0);
                net_3_30 += p_spec.rate_cps[ch] - bk;
            }
        }

        let ds = [SpectralDataset {
            label: "LXP20".to_string(),
            src: &p_spec,
            bkg: bkg_spec,
            resp,
            e_min_kev: 4.0,
            e_max_kev: 45.0,
            sys_err_frac: 0.02,
            group_factor: 1,
        }];

        let fit_null =
            fit_broadband_spectrum(&ds, SpectralModelKind::PulsarNoCyclotron, fixed_nh_1e22);
        let fit_crsf =
            fit_broadband_spectrum(&ds, SpectralModelKind::PulsarCyclotron, fixed_nh_1e22);

        let get_p = |name: &str| -> (f64, f64) {
            fit_crsf
                .params
                .iter()
                .find(|p| p.name == name)
                .map(|p| (p.value, p.err_1sigma))
                .unwrap_or((0.0, 0.0))
        };
        let (ebrk, ebrk_e) = get_p("E_break");
        let (efld, efld_e) = get_p("E_fold");
        let (ecyc, ecyc_e) = get_p("E_cyc");
        let (scyc, _) = get_p("Sigma_cyc");
        let (tcyc, tcyc_e) = get_p("Tau_cyc");
        let (fe_n, fe_e) = get_p("Fe_Ka_Norm");

        let dchi2 = (fit_null.chi2 - fit_crsf.chi2).max(0.0);
        let ddof = fit_null.dof.saturating_sub(fit_crsf.dof).max(1);
        let (f_stat, f_pval, f_sig) =
            f_test_survival_and_sigma(dchi2, ddof, fit_crsf.chi2, fit_crsf.dof);
        let e_cyc_bound_pegged = !(24.05..=33.95).contains(&ecyc);
        let b12 = ecyc * NS_GRAV_REDSHIFT_1PZ / 11.57;

        if dchi2 > best_dchi2 {
            best_dchi2 = dchi2;
            best_bin = pb;
            best_ecyc = ecyc;
            best_b12 = b12;
        }

        phase_fits.push(PhaseBinSpectrumFit {
            bin_index: pb,
            phase_lo: pb as f64 / N_PHASE as f64,
            phase_hi: (pb + 1) as f64 / N_PHASE as f64,
            phase_label: phase_labels[pb].to_string(),
            n_photons: phase_totals[pb],
            net_rate_3_30_cps: net_3_30,
            gamma: fit_crsf.gamma,
            gamma_err: fit_crsf.gamma_err,
            e_break_kev: ebrk,
            e_break_err_kev: ebrk_e,
            e_fold_kev: efld,
            e_fold_err_kev: efld_e,
            fe_ka_norm: fe_n,
            fe_ka_err: fe_e,
            e_cyc_kev: ecyc,
            e_cyc_err_kev: ecyc_e,
            sigma_cyc_kev: scyc,
            tau_cyc: tcyc,
            tau_cyc_err: tcyc_e,
            chi2_null: fit_null.chi2,
            dof_null: fit_null.dof,
            chi2_crsf: fit_crsf.chi2,
            dof_crsf: fit_crsf.dof,
            delta_chi2_crsf: dchi2,
            reduced_chi2_crsf: fit_crsf.reduced_chi2,
            f_stat_crsf: f_stat,
            f_pvalue_crsf: f_pval,
            f_sigma_crsf: f_sig,
            e_cyc_bound_pegged,
            inferred_b_1e12_g: b12,
            flux_3_30_cgs: fit_crsf.flux_3_30_cgs,
        });
    }

    PulsePhaseSpectroscopyReport {
        f0_refined_hz: f0,
        period_refined_s: 1.0 / f0,
        fdot_orbital_hz_per_s: fdot,
        t_ref_s: t_ref,
        phase_zero_offset: phi0,
        peak_z2_2_refined: z2_refined,
        n_phase_bins: N_PHASE,
        energy_profiles,
        phase_fits,
        max_delta_chi2_crsf: best_dchi2,
        peak_crsf_phase_bin: best_bin,
        peak_crsf_e_kev: best_ecyc,
        peak_crsf_b_1e12_g: best_b12,
    }
}
