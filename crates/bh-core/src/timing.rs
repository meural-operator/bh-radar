//! Deadtime-corrected Fourier timing engine for AstroSat LAXPC:
//! - Exact Zhang et al. (1995) non-paralyzable deadtime Poisson noise model (`tau_d = 43 us`)
//! - Single-unit Leahy & background-corrected fractional `RMS^2/Hz` Power Density Spectrum
//! - Dual-unit `LAXPC10 x LAXPC20` deadtime-free Cross-Detector Cospectrum (Bachetti et al. 2015)
//! - High-resolution coherent pulsation scanner (`Q > 50` pulsar vs QPO separator)
//! - GTI-by-GTI dynamical spectrogram, QPO centroid tracking, and HID / RID state evolution.

use num_complex::Complex64;
use rayon::prelude::*;
use rustfft::FftPlanner;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

use crate::ingest::CalibratedEventStream;

/// Non-paralyzable LAXPC deadtime constant (`astrosat-laxpc` default: 43 microseconds).
pub const LAXPC_DEADTIME_SEC: f64 = 43.0e-6;

/// Configuration for broadband Fourier PDS & cospectrum generation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TimingConfig {
    pub e_min_kev: f64,
    pub e_max_kev: f64,
    pub dt_sec: f64,
    pub seg_sec: f64,
    pub log_rebin_factor: f64,
    pub deadtime_sec: f64,
    /// Optional total background count rate (cps) inside `[e_min_kev, e_max_kev]` for exact
    /// fractional `RMS^2/Hz` normalization: `P_rms = (P_L - P_noise) * R_tot / (R_tot - B)^2`.
    pub bkg_rate_cps: f64,
}

impl Default for TimingConfig {
    fn default() -> Self {
        Self {
            e_min_kev: 3.0,
            e_max_kev: 30.0,
            dt_sec: 1.0 / 128.0,
            seg_sec: 32.0,
            log_rebin_factor: 1.045,
            deadtime_sec: LAXPC_DEADTIME_SEC,
            bkg_rate_cps: 0.0,
        }
    }
}

/// Logarithmically rebinned Power Density Spectrum / Cospectrum bin.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RebinnedPdsBin {
    pub freq_hz: f64,
    pub freq_lo_hz: f64,
    pub freq_hi_hz: f64,
    pub leahy_power: f64,
    pub leahy_err: f64,
    pub deadtime_noise_leahy: f64,
    /// Background-corrected fractional `RMS^2 / Hz` (`nu * P_rms` plotted as `freq * rms2_per_hz`).
    pub rms2_per_hz: f64,
    pub rms2_err: f64,
    pub n_raw_bins: usize,
}

/// Coherent narrow-line pulsation detection (e.g. Cen X-3 at 0.207 Hz or Crab at 29.66 Hz).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoherentPulsation {
    pub detected: bool,
    pub freq_hz: f64,
    pub period_s: f64,
    pub peak_leahy: f64,
    pub z2_2_power: f64,
    /// Effective line sharpness `nu_0 / FWHM` (`> 50` for coherent pulsars vs `< 25` for BH QPOs).
    pub quality_factor_est: f64,
    pub pulsed_fraction_rms_pct: f64,
    pub harmonics_detected: Vec<f64>,
}

/// One GTI-resolved point in the Hardness-Intensity / RMS-Intensity / QPO-drift evolutionary track.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GtiEvolutionPoint {
    pub gti_index: usize,
    pub t_start_s: f64,
    pub t_stop_s: f64,
    pub t_rel_hr: f64,
    pub duration_s: f64,
    pub n_segments: usize,
    /// Total (un-background-subtracted) `3-30 keV` count rate (counts/s) in this GTI.
    pub rate_3_30_cps: f64,
    /// Background-subtracted net `3-30 keV` count rate (counts/s) using observation `bkg_rate_cps`.
    #[serde(default)]
    pub net_rate_3_30_cps: f64,
    pub rate_soft_3_8_cps: f64,
    pub rate_hard_8_20_cps: f64,
    /// Total-count hardness ratio `(8-20 keV) / (3-8 keV)`.
    pub hardness_ratio: f64,
    /// Total integrated fractional RMS (`0.1-16 Hz`, `%`).
    pub total_rms_pct: f64,
    /// Peak QPO candidate frequency (`0.1-12 Hz`) in this GTI and its Leahy power.
    pub peak_freq_hz: f64,
    pub peak_leahy: f64,
}

/// Complete broadband Fourier timing summary for an observation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TimingSummary {
    pub mode: String,
    pub e_min_kev: f64,
    pub e_max_kev: f64,
    pub dt_sec: f64,
    pub seg_sec: f64,
    pub n_segments: usize,
    pub total_exposure_used_s: f64,
    pub mean_total_rate_cps: f64,
    pub mean_net_rate_cps: f64,
    #[serde(default)]
    pub mean_detector_rate_cps: f64,
    pub zhang_deadtime_noise_leahy: f64,
    pub empirical_hf_noise_leahy: f64,
    #[serde(default)]
    pub empirical_hf_noise_err_leahy: f64,
    /// Total integrated `0.1-16 Hz` fractional RMS (`%`).
    pub total_rms_0p1_16hz_pct: f64,
    pub total_rms_err_pct: f64,
    /// Signal-to-noise ratio `rms2_int / sigma_rms2` (including HF baseline uncertainty).
    #[serde(default)]
    pub total_rms_snr: f64,
    /// `true` when integrated `0.1-16 Hz` variance is `< 3 sigma` (report `total_rms_3sigma_ul_pct`).
    #[serde(default)]
    pub total_rms_is_upper_limit: bool,
    /// Conservative `3-sigma` upper limit on fractional RMS (`%`) when `total_rms_is_upper_limit`.
    #[serde(default)]
    pub total_rms_3sigma_ul_pct: Option<f64>,
    /// Dual-unit cospectrum cross-detector high-frequency residual (`~0.00` proves deadtime elimination).
    pub cospectrum_hf_residual: Option<f64>,
    pub cospectrum_inter_unit_lag_ms: Option<f64>,
    pub cospectrum_inter_unit_coherence: Option<f64>,
    pub raw_freqs_hz: Vec<f64>,
    pub raw_leahy: Vec<f64>,
    pub raw_cospectrum_rms2: Option<Vec<f64>>,
    pub rebinned_pds: Vec<RebinnedPdsBin>,
    pub rebinned_cospectrum: Option<Vec<RebinnedPdsBin>>,
    pub coherent_pulsation: CoherentPulsation,
    pub gti_evolution: Vec<GtiEvolutionPoint>,
}

/// Zhang et al. (1995, ApJ 449:930) non-paralyzable deadtime Poisson noise baseline
/// in Leahy normalization with exact sub-band Poisson-thinning dilution `f = R_band / R_det`:
///
/// `P_band(nu) = 2 * [1 - f * (2x - x^2) * (1 - tau_d / (2 * dt)) - f * x * (tau_d / dt) * cos(2*pi*nu*dt)]`
/// where `x = R_det * tau_d` is the full-detector deadtime fraction (`P_noise = 2.0` when `tau_d = 0`).
#[inline]
pub fn zhang_deadtime_leahy_noise_subband(
    freq_hz: f64,
    total_detector_rate_cps: f64,
    band_rate_cps: f64,
    dt_sec: f64,
    tau_d: f64,
) -> f64 {
    if tau_d <= 0.0 || total_detector_rate_cps <= 0.0 || band_rate_cps <= 0.0 {
        return 2.0;
    }
    let x = (total_detector_rate_cps * tau_d).clamp(0.0, 0.45);
    let f_thin = (band_rate_cps / total_detector_rate_cps).clamp(0.0, 1.0);
    let ratio = (tau_d / dt_sec).min(1.0);
    let term1 = f_thin * (2.0 * x - x * x) * (1.0 - 0.5 * ratio);
    let term2 = f_thin * x * ratio * (2.0 * PI * freq_hz * dt_sec).cos();
    (2.0 * (1.0 - term1 - term2)).clamp(1.1, 2.05)
}

/// Full-detector (`f = 1`) Zhang et al. (1995) non-paralyzable deadtime Poisson noise baseline.
#[inline]
pub fn zhang_deadtime_leahy_noise(
    freq_hz: f64,
    total_detector_rate_cps: f64,
    dt_sec: f64,
    tau_d: f64,
) -> f64 {
    zhang_deadtime_leahy_noise_subband(
        freq_hz,
        total_detector_rate_cps,
        total_detector_rate_cps,
        dt_sec,
        tau_d,
    )
}

/// Extract sorted event timestamps inside `[e_lo, e_hi)` keV.
pub fn filter_times_by_energy(ev: &CalibratedEventStream, e_lo: f64, e_hi: f64) -> Vec<f64> {
    let mut out = Vec::with_capacity(ev.times_s.len() / 2);
    for (&t, &e) in ev.times_s.iter().zip(&ev.energies_kev) {
        if e >= e_lo && e < e_hi {
            out.push(t);
        }
    }
    out
}

/// Fast binary-search range `[i0, i1)` in a sorted timestamp slice for `[t_start, t_stop)`.
#[inline]
pub fn time_slice_bounds(times: &[f64], t_start: f64, t_stop: f64) -> (usize, usize) {
    let i0 = times.partition_point(|&t| t < t_start);
    let i1 = times.partition_point(|&t| t < t_stop);
    (i0, i1)
}

/// Bin timestamps inside `[t0, t0 + n_bins * dt)` into a count light curve of length `n_bins`.
pub fn bin_segment(times: &[f64], t0: f64, dt: f64, n_bins: usize) -> (Vec<f64>, f64) {
    let (i0, i1) = time_slice_bounds(times, t0, t0 + n_bins as f64 * dt);
    let mut lc = vec![0.0; n_bins];
    let inv_dt = 1.0 / dt;
    let mut total = 0.0;
    for &t in &times[i0..i1] {
        let idx = ((t - t0) * inv_dt) as isize;
        if idx >= 0 && (idx as usize) < n_bins {
            lc[idx as usize] += 1.0;
            total += 1.0;
        }
    }
    (lc, total)
}

/// Compute real-input FFT positive-frequency bins `0..=n/2` using `rustfft`.
pub fn compute_rfft(lc: &[f64], fft: &std::sync::Arc<dyn rustfft::Fft<f64>>) -> Vec<Complex64> {
    let n = lc.len();
    let mean = lc.iter().sum::<f64>() / n.max(1) as f64;
    let mut buf: Vec<Complex64> = lc.iter().map(|&v| Complex64::new(v - mean, 0.0)).collect();
    fft.process(&mut buf);
    buf.truncate(n / 2 + 1);
    buf
}

/// Build non-overlapping `(t_start, gti_idx)` segments of duration `seg_sec` across GTIs.
pub fn build_segments(gtis: &[(f64, f64)], seg_sec: f64) -> Vec<(f64, usize)> {
    let mut segs = Vec::new();
    for (g_idx, &(s, e)) in gtis.iter().enumerate() {
        let mut t = s;
        while t + seg_sec <= e + 1e-6 {
            segs.push((t, g_idx));
            t += seg_sec;
        }
    }
    segs
}

/// Logarithmically rebin a frequency-domain spectrum `(freqs, leahy_vals, leahy_errs)` starting from bin 1.
pub fn log_rebin_pds(
    freqs: &[f64],
    leahy: &[f64],
    leahy_err: &[f64],
    noise_leahy: &[f64],
    rms_scale: f64,
    factor: f64,
) -> Vec<RebinnedPdsBin> {
    let mut out = Vec::new();
    let n = freqs.len();
    if n < 3 {
        return out;
    }
    let mut i = 1usize;
    let mut width = 1.0f64;
    while i < n {
        let w = (width.floor() as usize).max(1);
        let j = (i + w).min(n);
        let cnt = (j - i) as f64;
        let f_mid = freqs[i..j].iter().sum::<f64>() / cnt;
        let p_mid = leahy[i..j].iter().sum::<f64>() / cnt;
        let n_mid = noise_leahy[i..j].iter().sum::<f64>() / cnt;
        let var_sum: f64 = leahy_err[i..j].iter().map(|&e| e * e).sum();
        let e_mid = var_sum.sqrt() / cnt;
        let df_half = 0.5 * (freqs[1] - freqs[0]);
        out.push(RebinnedPdsBin {
            freq_hz: f_mid,
            freq_lo_hz: (freqs[i] - df_half).max(1e-6),
            freq_hi_hz: freqs[j - 1] + df_half,
            leahy_power: p_mid,
            leahy_err: e_mid,
            deadtime_noise_leahy: n_mid,
            rms2_per_hz: (p_mid - n_mid) * rms_scale,
            rms2_err: e_mid * rms_scale,
            n_raw_bins: j - i,
        });
        i = j;
        width *= factor;
    }
    out
}

/// High-resolution coherent pulsation scanner (`256 s` FFT + fine `Z_2^2` test) to cleanly separate
/// coherent neutron-star spin lines (Cen X-3 `0.207 Hz`, Crab `29.66 Hz`) from broad BH QPOs.
pub fn scan_coherent_pulsation(
    ev: &CalibratedEventStream,
    e_lo: f64,
    e_hi: f64,
) -> CoherentPulsation {
    let times = filter_times_by_energy(ev, e_lo, e_hi);
    if times.len() < 1_000 {
        return CoherentPulsation {
            detected: false,
            freq_hz: 0.0,
            period_s: 0.0,
            peak_leahy: 0.0,
            z2_2_power: 0.0,
            quality_factor_est: 0.0,
            pulsed_fraction_rms_pct: 0.0,
            harmonics_detected: Vec::new(),
        };
    }

    // Use long 256 s segments (`df = 0.0039 Hz`, Nyquist 64 Hz) so narrow pulsar lines tower above QPOs
    let seg_sec = 256.0_f64.min(
        ev.gtis
            .iter()
            .map(|&(a, b)| b - a)
            .fold(0.0_f64, f64::max)
            .floor()
            .max(32.0),
    );
    // Round seg_sec down to power-of-two multiples of dt = 1/128 s
    let dt = 1.0 / 128.0;
    let raw_bins = (seg_sec / dt).round() as usize;
    let n_bins =
        raw_bins.next_power_of_two().min(32768) / if raw_bins.is_power_of_two() { 1 } else { 2 };
    let n_bins = n_bins.max(4096);
    let eff_seg = n_bins as f64 * dt;
    let segs = build_segments(&ev.gtis, eff_seg);
    if segs.is_empty() {
        return CoherentPulsation {
            detected: false,
            freq_hz: 0.0,
            period_s: 0.0,
            peak_leahy: 0.0,
            z2_2_power: 0.0,
            quality_factor_est: 0.0,
            pulsed_fraction_rms_pct: 0.0,
            harmonics_detected: Vec::new(),
        };
    }

    let n_freq = n_bins / 2 + 1;
    let df = 1.0 / eff_seg;
    let freqs: Vec<f64> = (0..n_freq).map(|k| k as f64 * df).collect();

    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n_bins);

    let (pds_sum, n_used) = segs
        .par_iter()
        .map(|&(t0, _)| {
            let (lc, total) = bin_segment(&times, t0, dt, n_bins);
            if total < 50.0 {
                return (vec![0.0; n_freq], 0usize);
            }
            let f_arr = compute_rfft(&lc, &fft);
            let scale = 2.0 / total;
            let p: Vec<f64> = f_arr.iter().map(|c| c.norm_sqr() * scale).collect();
            (p, 1usize)
        })
        .reduce(
            || (vec![0.0; n_freq], 0usize),
            |(mut a, na), (b, nb)| {
                for (x, y) in a.iter_mut().zip(b) {
                    *x += y;
                }
                (a, na + nb)
            },
        );

    if n_used == 0 {
        return CoherentPulsation {
            detected: false,
            freq_hz: 0.0,
            period_s: 0.0,
            peak_leahy: 0.0,
            z2_2_power: 0.0,
            quality_factor_est: 0.0,
            pulsed_fraction_rms_pct: 0.0,
            harmonics_detected: Vec::new(),
        };
    }

    let pds: Vec<f64> = pds_sum.iter().map(|&v| v / n_used as f64).collect();

    // Score sharp coherent spikes via local peak-to-continuum contrast ratio (`f >= 0.08 Hz`)
    let mut best_k = 0usize;
    let mut best_score = 0.0f64;
    let mut best_q = 0.0f64;
    for k in 5..(n_freq - 6) {
        if freqs[k] < 0.08 {
            continue;
        }
        let pk = pds[k];
        if pk < 15.0 {
            continue;
        }
        // Local continuum median/trimmed mean from flanking windows `[k-15..k-4]` and `[k+4..k+15]`
        let mut wing = Vec::new();
        wing.extend_from_slice(&pds[k.saturating_sub(16)..k.saturating_sub(3)]);
        wing.extend_from_slice(&pds[(k + 4)..(k + 17).min(n_freq)]);
        wing.sort_by(|a, b| a.total_cmp(b));
        let cont = if wing.is_empty() {
            2.0
        } else {
            wing[wing.len() / 2].max(1.5)
        };
        let excess = pk - cont;
        let wing_sigma = (cont / (n_used as f64).sqrt()).max(0.05);
        let snr = excess / wing_sigma;
        if snr < 12.0 {
            continue;
        }
        // Estimate half-max width in bins -> Q = f_0 / FWHM
        let half = cont + 0.5 * excess;
        let mut left = k;
        while left > 1 && pds[left] > half && (k - left) < 40 {
            left -= 1;
        }
        let mut right = k;
        while right + 1 < n_freq && pds[right] > half && (right - k) < 40 {
            right += 1;
        }
        let fwhm_hz = ((right - left).max(1) as f64) * df;
        let q_est = freqs[k] / fwhm_hz;
        // Coherent pulsar lines are razor-thin (`Q > 35` OR massive single-bin Leahy > 150)
        if (q_est >= 35.0 || pk > 150.0) && pk > best_score {
            best_score = pk;
            best_k = k;
            best_q = q_est;
        }
    }

    if best_k == 0 {
        return CoherentPulsation {
            detected: false,
            freq_hz: 0.0,
            period_s: 0.0,
            peak_leahy: 0.0,
            z2_2_power: 0.0,
            quality_factor_est: 0.0,
            pulsed_fraction_rms_pct: 0.0,
            harmonics_detected: Vec::new(),
        };
    }

    // Check if half-frequency (true fundamental) also has a huge coherent spike (e.g. double-peaked pulsar)
    if best_k / 2 >= 4 {
        let kh = best_k / 2;
        let mut sub_k = kh;
        let mut sub_p = pds[kh];
        for (d, &pd) in pds
            .iter()
            .enumerate()
            .take((kh + 2).min(n_freq - 1) + 1)
            .skip(kh.saturating_sub(2))
        {
            if pd > sub_p {
                sub_p = pd;
                sub_k = d;
            }
        }
        if sub_p > 0.25 * best_score && sub_p > 30.0 {
            best_k = sub_k;
            best_score = sub_p;
        }
    }

    let f0_coarse = freqs[best_k];
    // Parabolic sub-bin refinement
    let f0 = if best_k > 1 && best_k + 1 < n_freq {
        let a = pds[best_k - 1];
        let b = pds[best_k];
        let c = pds[best_k + 1];
        let denom = a - 2.0 * b + c;
        let delta = if denom.abs() > 1e-12 {
            (0.5 * (a - c) / denom).clamp(-0.5, 0.5)
        } else {
            0.0
        };
        f0_coarse + delta * df
    } else {
        f0_coarse
    };

    // Quick Z_2^2 test on first <= 200k photons inside first contiguous GTI to quantify coherent power
    let (g0, g1) = ev.gtis[0];
    let (i0, i1) = time_slice_bounds(&times, g0, g1);
    let sample_end = (i0 + 250_000).min(i1);
    let sample = &times[i0..sample_end];
    let t_ref = sample.first().copied().unwrap_or(0.0);
    let mut c1 = 0.0;
    let mut s1 = 0.0;
    let mut c2 = 0.0;
    let mut s2 = 0.0;
    for &t in sample {
        let ph = 2.0 * PI * f0 * (t - t_ref);
        c1 += ph.cos();
        s1 += ph.sin();
        let ph2 = 2.0 * ph;
        c2 += ph2.cos();
        s2 += ph2.sin();
    }
    let n_s = sample.len().max(1) as f64;
    let z2_2 = (2.0 / n_s) * (c1 * c1 + s1 * s1 + c2 * c2 + s2 * s2);

    // Check harmonics 2*f0, 3*f0, 4*f0
    let mut harmonics = Vec::new();
    for m in 2..=5 {
        let fm = f0 * m as f64;
        let km = (fm / df).round() as usize;
        if km + 2 < n_freq {
            let max_h = pds[km.saturating_sub(2)..=(km + 2)]
                .iter()
                .copied()
                .fold(0.0_f64, f64::max);
            if max_h > 10.0 {
                harmonics.push(fm);
            }
        }
    }

    // Pulsed RMS fraction estimate from coherent peak power
    let seg_counts = (times.len() as f64 / ev.exposure_s.max(1.0)) * eff_seg;
    let pf_rms = ((best_score - 2.0).max(0.0) / seg_counts.max(1.0)).sqrt() * 100.0;

    CoherentPulsation {
        detected: true,
        freq_hz: f0,
        period_s: 1.0 / f0,
        peak_leahy: best_score,
        z2_2_power: z2_2,
        quality_factor_est: best_q.max(f0 / df),
        pulsed_fraction_rms_pct: pf_rms,
        harmonics_detected: harmonics,
    }
}

/// Run full broadband Fourier timing analysis on one primary LAXPC unit plus an optional second
/// simultaneous LAXPC unit (unlocking deadtime-free cross-detector cospectrum).
pub fn analyze_timing(
    primary: &CalibratedEventStream,
    secondary: Option<&CalibratedEventStream>,
    cfg: &TimingConfig,
) -> TimingSummary {
    let n_bins = (cfg.seg_sec / cfg.dt_sec).round() as usize;
    let n_freq = n_bins / 2 + 1;
    let df = 1.0 / cfg.seg_sec;
    let freqs: Vec<f64> = (0..n_freq).map(|k| k as f64 * df).collect();

    let times1 = filter_times_by_energy(primary, cfg.e_min_kev, cfg.e_max_kev);
    let times1_all = &primary.times_s; // Total detector rate across all energies governs deadtime!
    let times2_opt = secondary.map(|s| filter_times_by_energy(s, cfg.e_min_kev, cfg.e_max_kev));

    let segs = build_segments(&primary.gtis, cfg.seg_sec);

    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n_bins);

    // Parallel segment FFT accumulation
    struct SegAcc {
        p1: Vec<f64>,
        p2: Vec<f64>,
        c12: Vec<Complex64>,
        n_seg: usize,
        n_cross: usize,
        sum_counts_band: f64,
        sum_counts_all: f64,
    }

    let acc = segs
        .par_iter()
        .map(|&(t0, _)| {
            let (lc1, n1) = bin_segment(&times1, t0, cfg.dt_sec, n_bins);
            let (a0, a1) = time_slice_bounds(times1_all, t0, t0 + cfg.seg_sec);
            let n_all = (a1 - a0) as f64;
            if n1 < 20.0 {
                return SegAcc {
                    p1: vec![0.0; n_freq],
                    p2: vec![0.0; n_freq],
                    c12: vec![Complex64::new(0.0, 0.0); n_freq],
                    n_seg: 0,
                    n_cross: 0,
                    sum_counts_band: 0.0,
                    sum_counts_all: 0.0,
                };
            }
            let f1 = compute_rfft(&lc1, &fft);
            let s1 = 2.0 / n1;
            let p1: Vec<f64> = f1.iter().map(|c| c.norm_sqr() * s1).collect();

            let mut p2 = vec![0.0; n_freq];
            let mut c12 = vec![Complex64::new(0.0, 0.0); n_freq];
            let mut n_cross = 0usize;
            if let Some(ref t2) = times2_opt {
                let (lc2, n2) = bin_segment(t2, t0, cfg.dt_sec, n_bins);
                if n2 >= 20.0 {
                    let f2 = compute_rfft(&lc2, &fft);
                    let s2 = 2.0 / n2;
                    let s12 = 2.0 / (n1 * n2).sqrt();
                    for k in 0..n_freq {
                        p2[k] = f2[k].norm_sqr() * s2;
                        // Uttley et al. (2014) cross-spectrum: F1 * conj(F2)
                        c12[k] = (f1[k] * f2[k].conj()) * s12;
                    }
                    n_cross = 1;
                }
            }
            SegAcc {
                p1,
                p2,
                c12,
                n_seg: 1,
                n_cross,
                sum_counts_band: n1,
                sum_counts_all: n_all,
            }
        })
        .reduce(
            || SegAcc {
                p1: vec![0.0; n_freq],
                p2: vec![0.0; n_freq],
                c12: vec![Complex64::new(0.0, 0.0); n_freq],
                n_seg: 0,
                n_cross: 0,
                sum_counts_band: 0.0,
                sum_counts_all: 0.0,
            },
            |mut a, b| {
                for k in 0..n_freq {
                    a.p1[k] += b.p1[k];
                    a.p2[k] += b.p2[k];
                    a.c12[k] += b.c12[k];
                }
                a.n_seg += b.n_seg;
                a.n_cross += b.n_cross;
                a.sum_counts_band += b.sum_counts_band;
                a.sum_counts_all += b.sum_counts_all;
                a
            },
        );

    let n_seg = acc.n_seg.max(1);
    let exp_used = acc.n_seg as f64 * cfg.seg_sec;
    let mean_band_rate = acc.sum_counts_band / exp_used.max(1.0);
    let mean_det_rate = acc.sum_counts_all / exp_used.max(1.0);
    let mean_net_rate = (mean_band_rate - cfg.bkg_rate_cps).max(1.0);

    let raw_leahy: Vec<f64> = acc.p1.iter().map(|&v| v / n_seg as f64).collect();
    let raw_err: Vec<f64> = raw_leahy
        .iter()
        .map(|&p| p.abs().max(0.5) / (n_seg as f64).sqrt())
        .collect();

    // Theoretical Zhang et al. (1995) sub-band Poisson-thinned deadtime noise baseline
    let zhang_vec: Vec<f64> = freqs
        .iter()
        .map(|&f| {
            zhang_deadtime_leahy_noise_subband(
                f,
                mean_det_rate,
                mean_band_rate,
                cfg.dt_sec,
                cfg.deadtime_sec,
            )
        })
        .collect();
    let zhang_mid = zhang_deadtime_leahy_noise_subband(
        1.0,
        mean_det_rate,
        mean_band_rate,
        cfg.dt_sec,
        cfg.deadtime_sec,
    );

    // Empirical high-frequency noise (top 35% of Nyquist, excluding Crab 29.66 / 59.3 Hz if present)
    let f_nyq = 0.5 / cfg.dt_sec;
    let hf_vals: Vec<f64> = freqs
        .iter()
        .zip(&raw_leahy)
        .filter(|(&f, _)| {
            f >= 0.45 * f_nyq
                && f <= 0.95 * f_nyq
                && (f - 29.66).abs() > 0.5
                && (f - 59.32).abs() > 0.5
        })
        .map(|(_, &p)| p)
        .collect();
    let (emp_hf_noise, emp_hf_err) = if hf_vals.is_empty() {
        (zhang_mid, 0.0)
    } else {
        let nf = hf_vals.len() as f64;
        let mean_hf = hf_vals.iter().sum::<f64>() / nf;
        let sample_var = if hf_vals.len() > 1 {
            hf_vals.iter().map(|&v| (v - mean_hf).powi(2)).sum::<f64>() / (nf - 1.0)
        } else {
            0.0
        };
        let emp_se = (sample_var / nf).sqrt();
        let theo_se = mean_hf.abs() / ((n_seg as f64) * nf).sqrt().max(1.0);
        (mean_hf, emp_se.max(theo_se))
    };

    // Anchor thinned Zhang curve to empirical HF baseline (captures minor ULD/veto residual)
    let hf_shift = (emp_hf_noise - zhang_mid).clamp(-0.12, 0.12);
    let noise_vec: Vec<f64> = zhang_vec.iter().map(|&z| z + hf_shift).collect();

    // Fractional RMS^2/Hz scaling: P_rms = (P_L - P_noise) * R_tot / (R_tot - B)^2
    let rms_scale = mean_band_rate / (mean_net_rate * mean_net_rate);
    let rebinned_pds = log_rebin_pds(
        &freqs,
        &raw_leahy,
        &raw_err,
        &noise_vec,
        rms_scale,
        cfg.log_rebin_factor,
    );

    // Dual-unit deadtime-free cross-detector cospectrum (Bachetti et al. 2015)
    let (rebinned_cospectrum, raw_cospectrum_rms2, cospec_hf, inter_lag_ms, inter_coh, mode) =
        if acc.n_cross >= 4 {
            let nc = acc.n_cross as f64;
            let c12_avg: Vec<Complex64> = acc.c12.iter().map(|&c| c / nc).collect();
            let p1_avg = &raw_leahy;
            let p2_avg: Vec<f64> = acc.p2.iter().map(|&v| v / nc).collect();
            let cospec_leahy: Vec<f64> = c12_avg.iter().map(|c| c.re).collect();
            // Exact Bachetti et al. (2015) cospectrum error: sqrt((P1*P2 + Re(C)^2 - Im(C)^2) / (2 * M))
            let cospec_err: Vec<f64> = (0..n_freq)
                .map(|k| {
                    let v = (p1_avg[k] * p2_avg[k] + c12_avg[k].re.powi(2) - c12_avg[k].im.powi(2))
                        .max(0.5);
                    (v / (2.0 * nc)).sqrt()
                })
                .collect();
            let zero_noise = vec![0.0; n_freq];
            let reb_co = log_rebin_pds(
                &freqs,
                &cospec_leahy,
                &cospec_err,
                &zero_noise,
                rms_scale,
                cfg.log_rebin_factor,
            );
            let hf_co: Vec<f64> = freqs
                .iter()
                .zip(&cospec_leahy)
                .filter(|(&f, _)| {
                    f >= 0.45 * f_nyq
                        && f <= 0.95 * f_nyq
                        && (f - 29.66).abs() > 0.5
                        && (f - 59.32).abs() > 0.5
                })
                .map(|(_, &c)| c)
                .collect();
            let hf_res = if hf_co.is_empty() {
                0.0
            } else {
                hf_co.iter().sum::<f64>() / hf_co.len() as f64
            };

            // Measure inter-unit synchronization at the strongest 0.1-5 Hz bin
            let (pk_k, _) = (1..n_freq)
                .filter(|&k| freqs[k] >= 0.1 && freqs[k] <= 5.0)
                .map(|k| (k, cospec_leahy[k]))
                .fold((1usize, f64::NEG_INFINITY), |best, cur| {
                    if cur.1 > best.1 {
                        cur
                    } else {
                        best
                    }
                });
            let lo = pk_k.saturating_sub(3).max(1);
            let hi = (pk_k + 3).min(n_freq - 1);
            let c_pk: Complex64 =
                c12_avg[lo..=hi].iter().copied().sum::<Complex64>() / (hi - lo + 1) as f64;
            let p1_pk: f64 = p1_avg[lo..=hi].iter().sum::<f64>() / (hi - lo + 1) as f64;
            let p2_pk: f64 = p2_avg[lo..=hi].iter().sum::<f64>() / (hi - lo + 1) as f64;
            let coh = (c_pk.norm_sqr() / (p1_pk * p2_pk).max(1e-12)).clamp(0.0, 1.0);
            let lag_ms = 1000.0 * c_pk.arg() / (2.0 * PI * freqs[pk_k].max(0.05));
            let raw_co_rms2: Vec<f64> = cospec_leahy.iter().map(|&c| c * rms_scale).collect();
            (
                Some(reb_co),
                Some(raw_co_rms2),
                Some(hf_res),
                Some(lag_ms),
                Some(coh),
                format!(
                    "Dual-Unit Cross-Detector Cospectrum ({} x {})",
                    primary.unit_label,
                    secondary.map(|s| s.unit_label.as_str()).unwrap_or("LXP")
                ),
            )
        } else {
            (
                None,
                None,
                None,
                None,
                None,
                format!(
                    "Single-Unit Deadtime-Corrected PDS ({})",
                    primary.unit_label
                ),
            )
        };

    // Total 0.1-16 Hz fractional RMS (%) from best available spectrum (cospectrum if dual-unit, else PDS)
    let using_cospec = rebinned_cospectrum.is_some();
    let active_bins = rebinned_cospectrum.as_ref().unwrap_or(&rebinned_pds);
    let mut rms2_int = 0.0;
    let mut rms2_var = 0.0;
    let mut bw_total = 0.0;
    for b in active_bins {
        if b.freq_hz >= 0.1 && b.freq_hz <= 16.0 {
            let bw = b.freq_hi_hz - b.freq_lo_hz;
            rms2_int += b.rms2_per_hz * bw;
            rms2_var += (b.rms2_err * bw).powi(2);
            bw_total += bw;
        }
    }
    // For single-unit PDS, propagate the correlated uncertainty in the subtracted empirical HF noise baseline
    if !using_cospec && emp_hf_err > 0.0 {
        let baseline_rms2_err = emp_hf_err * rms_scale * bw_total;
        rms2_var += baseline_rms2_err * baseline_rms2_err;
    }
    let rms2_sigma = rms2_var.sqrt();
    let total_rms_snr = if rms2_sigma > 1e-12 {
        rms2_int / rms2_sigma
    } else if rms2_int > 0.0 {
        100.0
    } else {
        0.0
    };
    let total_rms_is_upper_limit = total_rms_snr < 3.0;
    let total_rms_3sigma_ul_pct = if total_rms_is_upper_limit {
        Some((rms2_int.max(0.0) + 3.0 * rms2_sigma).sqrt() * 100.0)
    } else {
        None
    };
    let total_rms_pct = rms2_int.max(0.0).sqrt() * 100.0;
    let total_rms_err_pct = if rms2_int > 1e-8 && !total_rms_is_upper_limit {
        (0.5 * rms2_sigma / rms2_int.sqrt()) * 100.0
    } else {
        rms2_sigma.sqrt() * 100.0
    };

    // Coherent pulsation scan
    let coherent_pulsation = scan_coherent_pulsation(primary, cfg.e_min_kev, cfg.e_max_kev);

    // GTI-by-GTI dynamical evolution (HID, RID, QPO frequency drift)
    let t_origin = primary.gtis.first().map(|g| g.0).unwrap_or(0.0);
    let times_soft = filter_times_by_energy(primary, 3.0, 8.0);
    let times_hard = filter_times_by_energy(primary, 8.0, 20.0);

    let mut gti_evolution = Vec::new();
    for (g_idx, &(s, e)) in primary.gtis.iter().enumerate() {
        let dur = e - s;
        if dur < cfg.seg_sec {
            continue;
        }
        let (i0, i1) = time_slice_bounds(&times1, s, e);
        let (s0, s1) = time_slice_bounds(&times_soft, s, e);
        let (h0, h1) = time_slice_bounds(&times_hard, s, e);
        let r_3_30 = (i1 - i0) as f64 / dur;
        let r_soft = (s1 - s0) as f64 / dur;
        let r_hard = (h1 - h0) as f64 / dur;
        let hr = if r_soft > 1e-6 { r_hard / r_soft } else { 0.0 };

        let mut p_gti = vec![0.0; n_freq];
        let mut ns_g = 0usize;
        let mut t_cur = s;
        while t_cur + cfg.seg_sec <= e + 1e-6 {
            let (lc, n1) = bin_segment(&times1, t_cur, cfg.dt_sec, n_bins);
            if n1 >= 20.0 {
                let f_arr = compute_rfft(&lc, &fft);
                let sc = 2.0 / n1;
                for k in 0..n_freq {
                    p_gti[k] += f_arr[k].norm_sqr() * sc;
                }
                ns_g += 1;
            }
            t_cur += cfg.seg_sec;
        }
        if ns_g == 0 {
            continue;
        }
        for v in &mut p_gti {
            *v /= ns_g as f64;
        }

        // Peak QPO candidate in 0.15-12 Hz and integrated 0.1-16 Hz RMS
        let mut pk_f = 0.0;
        let mut pk_p = 0.0;
        let mut g_rms2 = 0.0;
        let g_net = (r_3_30 - cfg.bkg_rate_cps).max(1.0);
        let g_scale = r_3_30 / (g_net * g_net);
        for k in 1..n_freq {
            let fk = freqs[k];
            if (0.1..=16.0).contains(&fk) {
                g_rms2 += (p_gti[k] - noise_vec[k]) * g_scale * df;
            }
            if (0.15..=12.0).contains(&fk) && p_gti[k] > pk_p {
                pk_p = p_gti[k];
                pk_f = fk;
            }
        }
        gti_evolution.push(GtiEvolutionPoint {
            gti_index: g_idx,
            t_start_s: s,
            t_stop_s: e,
            t_rel_hr: (0.5 * (s + e) - t_origin) / 3600.0,
            duration_s: dur,
            n_segments: ns_g,
            rate_3_30_cps: r_3_30,
            net_rate_3_30_cps: (r_3_30 - cfg.bkg_rate_cps).max(0.0),
            rate_soft_3_8_cps: r_soft,
            rate_hard_8_20_cps: r_hard,
            hardness_ratio: hr,
            total_rms_pct: g_rms2.max(0.0).sqrt() * 100.0,
            peak_freq_hz: pk_f,
            peak_leahy: pk_p,
        });
    }

    TimingSummary {
        mode,
        e_min_kev: cfg.e_min_kev,
        e_max_kev: cfg.e_max_kev,
        dt_sec: cfg.dt_sec,
        seg_sec: cfg.seg_sec,
        n_segments: acc.n_seg,
        total_exposure_used_s: exp_used,
        mean_total_rate_cps: mean_band_rate,
        mean_net_rate_cps: mean_net_rate,
        mean_detector_rate_cps: mean_det_rate,
        zhang_deadtime_noise_leahy: zhang_mid,
        empirical_hf_noise_leahy: emp_hf_noise,
        empirical_hf_noise_err_leahy: emp_hf_err,
        total_rms_0p1_16hz_pct: total_rms_pct,
        total_rms_err_pct,
        total_rms_snr,
        total_rms_is_upper_limit,
        total_rms_3sigma_ul_pct,
        cospectrum_hf_residual: cospec_hf,
        cospectrum_inter_unit_lag_ms: inter_lag_ms,
        cospectrum_inter_unit_coherence: inter_coh,
        raw_freqs_hz: freqs,
        raw_leahy,
        raw_cospectrum_rms2,
        rebinned_pds,
        rebinned_cospectrum,
        coherent_pulsation,
        gti_evolution,
    }
}
