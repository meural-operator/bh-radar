//! Spectral-Timing Corona Tomography (Uttley et al. 2014, A&ARv 22:72; Vaughan & Nowak 1997):
//! - Energy-dependent fractional RMS spectrum (`3-50 keV`) in both QPO and broadband continuum bands
//! - Lag-Frequency spectrum `Delta_tau(nu)` with bias-subtracted intrinsic coherence `gamma^2_int`
//! - Symmetrized Cross-Unit (`0.5 * (F1_ref * F2_sub* + F2_ref * F1_sub*)`) Fourier lags eliminating
//!   both intra-detector deadtime crosstalk and any inter-unit clock offset identically
//! - Centroid-tracked QPO Lag-Energy spectrum `Delta_tau_QPO(E)` and GTI-resolved lag drift
//! - Derived physical Comptonizing corona light-crossing scale and Lense-Thirring inner disk radius.

use num_complex::Complex64;
use rayon::prelude::*;
use rustfft::FftPlanner;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

use crate::ingest::{band_background_rate_cps, CalibratedEventStream, OgipResponse, OgipSpectrum};
use crate::timing::{
    bin_segment, build_segments, compute_rfft, filter_times_by_energy,
    zhang_deadtime_leahy_noise_subband, GtiEvolutionPoint, LAXPC_DEADTIME_SEC,
};

/// One energy bin of the fractional RMS(E) spectrum.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RmsEnergyPoint {
    pub e_lo_kev: f64,
    pub e_hi_kev: f64,
    pub e_mid_kev: f64,
    pub net_rate_cps: f64,
    pub bkg_rate_cps: f64,
    pub broadband_rms_pct: f64,
    pub broadband_rms_err_pct: f64,
    pub qpo_rms_pct: Option<f64>,
    pub qpo_rms_err_pct: Option<f64>,
}

/// One frequency bin of the Lag-Frequency spectrum (Uttley et al. 2014: `+ms` = hard lags soft).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LagFreqPoint {
    pub f_lo_hz: f64,
    pub f_hi_hz: f64,
    pub f_mid_hz: f64,
    pub phase_lag_rad: f64,
    pub phase_err_rad: f64,
    pub time_lag_ms: f64,
    pub time_lag_err_ms: f64,
    pub raw_coherence: f64,
    pub intrinsic_coherence: f64,
    pub n_freq_bins: usize,
}

/// One energy bin of the centroid-tracked Lag-Energy spectrum (relative to soft reference band).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LagEnergyPoint {
    pub e_lo_kev: f64,
    pub e_hi_kev: f64,
    pub e_mid_kev: f64,
    pub qpo_lag_ms: f64,
    pub qpo_lag_err_ms: f64,
    pub qpo_raw_coherence: f64,
    pub bln_lag_ms: f64,
    pub bln_lag_err_ms: f64,
    pub h2_lag_ms: Option<f64>,
    #[serde(default)]
    pub h2_lag_err_ms: Option<f64>,
    #[serde(default)]
    pub h2_raw_coherence: Option<f64>,
}

/// GTI-resolved QPO lag drift (tracks how lag evolves as QPO centroid drifts upward).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GtiLagPoint {
    pub gti_index: usize,
    pub qpo_freq_hz: f64,
    pub qpo_lag_ms: f64,
    pub qpo_lag_err_ms: f64,
    pub raw_coherence: f64,
}

/// Physical corona geometry and inner-disk precession diagnostics inferred from spectral-timing.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CoronaGeometryEstimate {
    /// Light-crossing scale `R_corona = c * |Delta_tau_bln|` for broadband continuum hard lag (km).
    pub bln_light_travel_km: Option<f64>,
    /// Light-crossing scale in gravitational radii `R_g = G M / c^2` for a canonical `10 M_sun` BH (`14.77 km`).
    pub bln_light_travel_rg_10msun: Option<f64>,
    /// Relative QPO soft-lag dip `Delta_tau_QPO - Delta_tau_continuum` (ms).
    pub qpo_relative_soft_dip_ms: Option<f64>,
    /// Exact Kerr test-particle Lense-Thirring nodal precession radius `R_in / R_g`
    /// (Stella & Vietri 1998; cf. Ingram, Done & Fragile 2009) for canonical `10 M_sun`, `a* = 0.7`.
    pub lt_inner_radius_start_rg: Option<f64>,
    pub lt_inner_radius_end_rg: Option<f64>,
}

/// Complete spectral-timing corona tomography output.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectralTimingTomography {
    pub cross_unit_deadtime_free: bool,
    pub ref_band_kev: (f64, f64),
    pub lag_freq_hard_band_kev: (f64, f64),
    #[serde(default)]
    pub broadband_rms_band_hz: (f64, f64),
    #[serde(default)]
    pub qpo_rms_band_hz: Option<(f64, f64)>,
    pub rms_vs_energy: Vec<RmsEnergyPoint>,
    pub lag_vs_freq: Vec<LagFreqPoint>,
    pub lag_vs_energy: Vec<LagEnergyPoint>,
    pub gti_qpo_lag_drift: Vec<GtiLagPoint>,
    pub corona_geometry: CoronaGeometryEstimate,
}

/// Exact Kerr test-particle Lense-Thirring nodal precession frequency `nu_LT(r)` in Hz
/// (Stella & Vietri 1998, ApJ 492:L59):
/// `nu_LT(r) = (c^3 / (2*pi*G*M)) * [1 - sqrt(1 - 4*a*/r^(3/2) + 3*a*^2/r^2)] / (r^(3/2) + a*)`.
#[inline]
pub fn lense_thirring_freq_hz(r_rg: f64, m_sun: f64, a_star: f64) -> f64 {
    if r_rg <= 1.0 || m_sun <= 0.0 || a_star <= 0.0 {
        return 0.0;
    }
    // Exact c^3 / (G * M_sun) = (2.99792458e8)^3 / 1.3271244e20 = 203,019.34 Hz
    let c_over_rg_hz = 203_019.34 / m_sun;
    let r15 = r_rg.powf(1.5);
    let disc = 1.0 - 4.0 * a_star / r15 + 3.0 * a_star * a_star / (r_rg * r_rg);
    if disc <= 0.0 {
        return 0.0;
    }
    (c_over_rg_hz / (2.0 * PI)) * (1.0 - disc.sqrt()) / (r15 + a_star)
}

/// Invert the exact Kerr test-particle Lense-Thirring precession formula (`Eq. (5)`,
/// Stella & Vietri 1998) for dimensionless radius `r = R_in / R_g` given frequency `nu_hz`,
/// black-hole mass `m_sun` (`10 M_sun` canonical), and Kerr spin `a_star` (`0.7`).
pub fn lense_thirring_radius_rg(nu_hz: f64, m_sun: f64, a_star: f64) -> f64 {
    if nu_hz <= 1e-4 || m_sun <= 0.0 || a_star <= 0.0 {
        return 0.0;
    }
    // Find minimum valid radius where discriminant > 0 and nu_LT(r) is monotonically decreasing
    let mut r_lo = 1.25_f64;
    while r_lo < 20.0 {
        let disc = 1.0 - 4.0 * a_star / r_lo.powf(1.5) + 3.0 * a_star * a_star / (r_lo * r_lo);
        if disc > 1e-6 {
            break;
        }
        r_lo += 0.05;
    }
    let mut r_hi = 500.0_f64;
    while lense_thirring_freq_hz(r_hi, m_sun, a_star) > nu_hz && r_hi < 1e5 {
        r_hi *= 2.0;
    }
    if lense_thirring_freq_hz(r_lo, m_sun, a_star) <= nu_hz {
        return r_lo;
    }
    for _ in 0..80 {
        let mid = 0.5 * (r_lo + r_hi);
        if lense_thirring_freq_hz(mid, m_sun, a_star) > nu_hz {
            r_lo = mid;
        } else {
            r_hi = mid;
        }
    }
    0.5 * (r_lo + r_hi)
}

/// Compute energy-dependent RMS, lag-frequency, bias-subtracted coherence, and centroid-tracked
/// QPO lag-energy spectra. Uses symmetrized cross-unit cross-spectra automatically whenever
/// `secondary` (`LAXPC10`) is provided alongside `primary` (`LAXPC20`).
pub fn compute_spectral_timing_tomography(
    primary: &CalibratedEventStream,
    secondary: Option<&CalibratedEventStream>,
    primary_bkg: Option<&OgipSpectrum>,
    primary_resp: &OgipResponse,
    qpo_freq_hz: Option<f64>,
    qpo_fwhm_hz: Option<f64>,
    gti_evolution: &[GtiEvolutionPoint],
) -> SpectralTimingTomography {
    let dt: f64 = 1.0 / 64.0;
    let seg_sec: f64 = 32.0;
    let n_bins = (seg_sec / dt).round() as usize;
    let n_freq = n_bins / 2 + 1;
    let df = 1.0 / seg_sec;
    let freqs: Vec<f64> = (0..n_freq).map(|k| k as f64 * df).collect();

    let segs = build_segments(&primary.gtis, seg_sec);
    let n_seg_total = segs.len().max(1);
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n_bins);

    // -------------------------------------------------------------------------
    // 1. Energy-Dependent Fractional RMS Spectrum (`3-50 keV`)
    // -------------------------------------------------------------------------
    let rms_bands = [
        (3.0, 5.0),
        (5.0, 8.0),
        (8.0, 12.0),
        (12.0, 18.0),
        (18.0, 30.0),
        (30.0, 50.0),
    ];
    let total_det_rate = primary.times_s.len() as f64 / primary.exposure_s.max(1.0);
    let mut rms_vs_energy = Vec::with_capacity(rms_bands.len());

    let q_lo_hi = qpo_freq_hz.map(|f0| {
        let hw = qpo_fwhm_hz.unwrap_or(0.15 * f0).max(0.10);
        ((f0 - hw).max(0.08), f0 + hw)
    });

    for &(elo, ehi) in &rms_bands {
        let ts1 = filter_times_by_energy(primary, elo, ehi);
        let ts2_opt = secondary.map(|s| filter_times_by_energy(s, elo, ehi));
        let bkg_band = band_background_rate_cps(primary_bkg, primary_resp, elo, ehi);

        let (p_sum, p2_sum, c_sum, n_used, n_cross, sum_n1) = segs
            .par_iter()
            .map(|&(t0, _)| {
                let (lc1, n1) = bin_segment(&ts1, t0, dt, n_bins);
                if n1 < 10.0 {
                    return (
                        vec![0.0; n_freq],
                        vec![0.0; n_freq],
                        vec![0.0; n_freq],
                        0usize,
                        0usize,
                        0.0,
                    );
                }
                let f1 = compute_rfft(&lc1, &fft);
                let s1 = 2.0 / n1;
                let p1: Vec<f64> = f1.iter().map(|c| c.norm_sqr() * s1).collect();
                let mut p2 = vec![0.0; n_freq];
                let mut co = vec![0.0; n_freq];
                let mut nc = 0usize;
                if let Some(ref ts2) = ts2_opt {
                    let (lc2, n2) = bin_segment(ts2, t0, dt, n_bins);
                    if n2 >= 10.0 {
                        let f2 = compute_rfft(&lc2, &fft);
                        let s2 = 2.0 / n2;
                        let s12 = 2.0 / (n1 * n2).sqrt();
                        for k in 0..n_freq {
                            p2[k] = f2[k].norm_sqr() * s2;
                            co[k] = (f1[k] * f2[k].conj()).re * s12;
                        }
                        nc = 1;
                    }
                }
                (p1, p2, co, 1usize, nc, n1)
            })
            .reduce(
                || {
                    (
                        vec![0.0; n_freq],
                        vec![0.0; n_freq],
                        vec![0.0; n_freq],
                        0usize,
                        0usize,
                        0.0,
                    )
                },
                |mut a, b| {
                    for k in 0..n_freq {
                        a.0[k] += b.0[k];
                        a.1[k] += b.1[k];
                        a.2[k] += b.2[k];
                    }
                    a.3 += b.3;
                    a.4 += b.4;
                    a.5 += b.5;
                    a
                },
            );

        if n_used == 0 {
            continue;
        }
        let tot_rate = sum_n1 / (n_used as f64 * seg_sec);
        let net_rate = (tot_rate - bkg_band).max(0.5);
        let rms_scale = tot_rate / (net_rate * net_rate);
        let use_cospec = n_cross >= 4;

        let mut bln_rms2 = 0.0;
        let mut bln_var = 0.0;
        let mut qpo_rms2 = 0.0;
        let mut qpo_var = 0.0;

        for k in 1..n_freq {
            let fk = freqs[k];
            let (pow, err) = if use_cospec {
                let p1k = p_sum[k] / n_used as f64;
                let p2k = p2_sum[k] / n_cross as f64;
                let ck = c_sum[k] / n_cross as f64;
                let e = ((p1k * p2k + ck * ck).max(0.5) / (2.0 * n_cross as f64)).sqrt();
                (ck, e)
            } else {
                let p1k = p_sum[k] / n_used as f64;
                let noise = zhang_deadtime_leahy_noise_subband(
                    fk,
                    total_det_rate,
                    tot_rate,
                    dt,
                    LAXPC_DEADTIME_SEC,
                );
                let e = p1k.abs().max(0.5) / (n_used as f64).sqrt();
                (p1k - noise, e)
            };

            if (0.1..=16.0).contains(&fk) {
                bln_rms2 += pow * rms_scale * df;
                bln_var += (err * rms_scale * df).powi(2);
            }
            if let Some((ql, qh)) = q_lo_hi {
                if fk >= ql && fk <= qh {
                    qpo_rms2 += pow * rms_scale * df;
                    qpo_var += (err * rms_scale * df).powi(2);
                }
            }
        }

        let bln_rms = bln_rms2.max(0.0).sqrt() * 100.0;
        let bln_err = if bln_rms2 > 1e-8 {
            0.5 * bln_var.sqrt() / bln_rms2.sqrt() * 100.0
        } else {
            0.0
        };
        let (q_rms_opt, q_err_opt) = if q_lo_hi.is_some() {
            let qr = qpo_rms2.max(0.0).sqrt() * 100.0;
            let qe = if qpo_rms2 > 1e-8 {
                0.5 * qpo_var.sqrt() / qpo_rms2.sqrt() * 100.0
            } else {
                0.0
            };
            (Some(qr), Some(qe))
        } else {
            (None, None)
        };

        rms_vs_energy.push(RmsEnergyPoint {
            e_lo_kev: elo,
            e_hi_kev: ehi,
            e_mid_kev: 0.5 * (elo + ehi),
            net_rate_cps: net_rate,
            bkg_rate_cps: bkg_band,
            broadband_rms_pct: bln_rms,
            broadband_rms_err_pct: bln_err,
            qpo_rms_pct: q_rms_opt,
            qpo_rms_err_pct: q_err_opt,
        });
    }

    // -------------------------------------------------------------------------
    // 2. Lag-Frequency Spectrum (`Ref = 3-6 keV`, `Hard = 10-30 keV`)
    //    Efficiency-normalized Symmetrized Cross-Unit:
    //      G_sym = 0.5 * ( <S1 H2*> / (N1r*N2h) + <S2 H1*> / (N2r*N1h) )
    //    and deadtime-free dual-unit cospectra Re<S1 S2*>, Re<H1 H2*> for unbiased
    //    Vaughan & Nowak (1997) intrinsic coherence!
    // -------------------------------------------------------------------------
    let ref_band = (3.0, 6.0);
    let hard_band = (10.0, 30.0);
    let cross_unit = secondary.is_some() && n_seg_total >= 4;

    let t1_ref = filter_times_by_energy(primary, ref_band.0, ref_band.1);
    let t1_hard = filter_times_by_energy(primary, hard_band.0, hard_band.1);
    let t2_ref_opt = secondary.map(|s| filter_times_by_energy(s, ref_band.0, ref_band.1));
    let t2_hard_opt = secondary.map(|s| filter_times_by_energy(s, hard_band.0, hard_band.1));

    struct LfAcc {
        c12: Vec<Complex64>,
        c21: Vec<Complex64>,
        co_r: Vec<f64>,
        co_h: Vec<f64>,
        p1r: Vec<f64>,
        p2r: Vec<f64>,
        p1h: Vec<f64>,
        p2h: Vec<f64>,
        n1r_sum: f64,
        n2r_sum: f64,
        n1h_sum: f64,
        n2h_sum: f64,
        n_lf: usize,
        n_dual: usize,
    }
    let zero_lf = || LfAcc {
        c12: vec![Complex64::new(0.0, 0.0); n_freq],
        c21: vec![Complex64::new(0.0, 0.0); n_freq],
        co_r: vec![0.0; n_freq],
        co_h: vec![0.0; n_freq],
        p1r: vec![0.0; n_freq],
        p2r: vec![0.0; n_freq],
        p1h: vec![0.0; n_freq],
        p2h: vec![0.0; n_freq],
        n1r_sum: 0.0,
        n2r_sum: 0.0,
        n1h_sum: 0.0,
        n2h_sum: 0.0,
        n_lf: 0,
        n_dual: 0,
    };

    let lf_acc = segs
        .par_iter()
        .map(|&(t0, _)| {
            let (l1r, n1r) = bin_segment(&t1_ref, t0, dt, n_bins);
            let (l1h, n1h) = bin_segment(&t1_hard, t0, dt, n_bins);
            if n1r < 10.0 || n1h < 10.0 {
                return zero_lf();
            }
            let f1r = compute_rfft(&l1r, &fft);
            let f1h = compute_rfft(&l1h, &fft);

            if let (Some(ref t2r), Some(ref t2h)) = (&t2_ref_opt, &t2_hard_opt) {
                let (l2r, n2r) = bin_segment(t2r, t0, dt, n_bins);
                let (l2h, n2h) = bin_segment(t2h, t0, dt, n_bins);
                if n2r >= 10.0 && n2h >= 10.0 {
                    let f2r = compute_rfft(&l2r, &fft);
                    let f2h = compute_rfft(&l2h, &fft);
                    let mut out = zero_lf();
                    for k in 0..n_freq {
                        out.c12[k] = f1r[k] * f2h[k].conj();
                        out.c21[k] = f2r[k] * f1h[k].conj();
                        out.co_r[k] = (f1r[k] * f2r[k].conj()).re;
                        out.co_h[k] = (f1h[k] * f2h[k].conj()).re;
                        out.p1r[k] = f1r[k].norm_sqr();
                        out.p2r[k] = f2r[k].norm_sqr();
                        out.p1h[k] = f1h[k].norm_sqr();
                        out.p2h[k] = f2h[k].norm_sqr();
                    }
                    out.n1r_sum = n1r;
                    out.n2r_sum = n2r;
                    out.n1h_sum = n1h;
                    out.n2h_sum = n2h;
                    out.n_lf = 1;
                    out.n_dual = 1;
                    return out;
                }
            }
            let mut out = zero_lf();
            for k in 0..n_freq {
                out.c12[k] = f1r[k] * f1h[k].conj();
                out.p1r[k] = f1r[k].norm_sqr();
                out.p1h[k] = f1h[k].norm_sqr();
            }
            out.n1r_sum = n1r;
            out.n1h_sum = n1h;
            out.n_lf = 1;
            out
        })
        .reduce(zero_lf, |mut a, b| {
            for k in 0..n_freq {
                a.c12[k] += b.c12[k];
                a.c21[k] += b.c21[k];
                a.co_r[k] += b.co_r[k];
                a.co_h[k] += b.co_h[k];
                a.p1r[k] += b.p1r[k];
                a.p2r[k] += b.p2r[k];
                a.p1h[k] += b.p1h[k];
                a.p2h[k] += b.p2h[k];
            }
            a.n1r_sum += b.n1r_sum;
            a.n2r_sum += b.n2r_sum;
            a.n1h_sum += b.n1h_sum;
            a.n2h_sum += b.n2h_sum;
            a.n_lf += b.n_lf;
            a.n_dual += b.n_dual;
            a
        });

    // Build contiguous physics-aware frequency bands (zero gaps, bracketing the QPO cleanly)
    let lf_bands: Vec<(f64, f64)> = if let Some(f0) = qpo_freq_hz {
        if f0 > 0.7 && f0 < 5.0 {
            let q_lo = (f0 - 0.20).max(0.95);
            let q_hi = f0 + 0.25;
            let h2_lo = (1.85 * f0).max(f0 + 0.6);
            let h2_hi = (2.25 * f0).min(8.0);
            vec![
                (0.10, 0.40),
                (0.40, 0.85),
                (0.85, q_lo),
                (q_lo, q_hi),
                (q_hi, h2_lo),
                (h2_lo, h2_hi),
                (h2_hi, 8.0_f64.max(2.6 * f0)),
            ]
        } else {
            vec![
                (0.06, 0.20),
                (0.20, 0.50),
                (0.50, 1.20),
                (1.20, 3.00),
                (3.00, 8.00),
            ]
        }
    } else {
        vec![
            (0.06, 0.20),
            (0.20, 0.50),
            (0.50, 1.20),
            (1.20, 3.00),
            (3.00, 8.00),
        ]
    };

    let mut lag_vs_freq = Vec::new();
    let n_lf = lf_acc.n_lf;
    let use_dual_lf = lf_acc.n_dual >= 4 && lf_acc.n_dual == lf_acc.n_lf;
    let n_lf_f = n_lf.max(1) as f64;
    let mean_n1r = (lf_acc.n1r_sum / n_lf_f).max(1.0);
    let mean_n2r = (lf_acc.n2r_sum / n_lf_f).max(1.0);
    let mean_n1h = (lf_acc.n1h_sum / n_lf_f).max(1.0);
    let mean_n2h = (lf_acc.n2h_sum / n_lf_f).max(1.0);

    // Single-unit sub-band deadtime-adjusted noise power E[|F_noise|^2] = 0.5 * P_dead * N_counts
    let r1_ref_rate = mean_n1r / seg_sec;
    let r1_hard_rate = mean_n1h / seg_sec;

    for (b_idx, &(fa, fb)) in lf_bands.iter().enumerate() {
        if fb <= fa + df {
            continue;
        }
        let is_last = b_idx + 1 == lf_bands.len();
        let mut c12_acc = Complex64::new(0.0, 0.0);
        let mut c21_acc = Complex64::new(0.0, 0.0);
        let mut co_r_acc = 0.0;
        let mut co_h_acc = 0.0;
        let mut p1r_acc = 0.0;
        let mut p2r_acc = 0.0;
        let mut p1h_acc = 0.0;
        let mut p2h_acc = 0.0;
        let mut f_acc = 0.0;
        let mut nb = 0usize;
        for k in 1..n_freq {
            let in_band = if is_last {
                freqs[k] >= fa && freqs[k] <= fb
            } else {
                freqs[k] >= fa && freqs[k] < fb
            };
            if in_band {
                c12_acc += lf_acc.c12[k] / n_lf_f;
                c21_acc += lf_acc.c21[k] / n_lf_f;
                co_r_acc += lf_acc.co_r[k] / n_lf_f;
                co_h_acc += lf_acc.co_h[k] / n_lf_f;
                p1r_acc += lf_acc.p1r[k] / n_lf_f;
                p2r_acc += lf_acc.p2r[k] / n_lf_f;
                p1h_acc += lf_acc.p1h[k] / n_lf_f;
                p2h_acc += lf_acc.p2h[k] / n_lf_f;
                f_acc += freqs[k];
                nb += 1;
            }
        }
        if nb == 0 {
            continue;
        }
        let f_mid = f_acc / nb as f64;
        let nb_f = nb as f64;
        let m_tot = (nb * n_lf).max(1) as f64;

        let (c_norm, raw_coh, int_coh, phase_err) = if use_dual_lf {
            // Normalize each cross-term by (N_a * N_b) so unequal detector effective areas
            // cancel inter-unit clock skew identically!
            let t12 = (c12_acc / nb_f) / (mean_n1r * mean_n2h);
            let t21 = (c21_acc / nb_f) / (mean_n2r * mean_n1h);
            let g_sym = 0.5 * (t12 + t21);

            let p1r_n = (p1r_acc / nb_f) / (mean_n1r * mean_n1r);
            let p2r_n = (p2r_acc / nb_f) / (mean_n2r * mean_n2r);
            let p1h_n = (p1h_acc / nb_f) / (mean_n1h * mean_n1h);
            let p2h_n = (p2h_acc / nb_f) / (mean_n2h * mean_n2h);
            let pr_avg = 0.5 * (p1r_n + p2r_n);
            let ph_avg = 0.5 * (p1h_n + p2h_n);

            // Deadtime-free signal powers directly from dual-unit band cospectra Re<S1 S2*>, Re<H1 H2*>
            let sig_r = ((co_r_acc / nb_f) / (mean_n1r * mean_n2r)).max(0.0);
            let sig_h = ((co_h_acc / nb_f) / (mean_n1h * mean_n2h)).max(0.0);

            // Deadtime-consistent noise powers per unit-band directly from P_tot - S_cospec
            let n1r_n = (p1r_n - sig_r).max(0.0);
            let n2r_n = (p2r_n - sig_r).max(0.0);
            let n1h_n = (p1h_n - sig_h).max(0.0);
            let n2h_n = (p2h_n - sig_h).max(0.0);

            // Exact noise variance of G_sym = 0.5*(S1*H2* + S2*H1*) (exact 1/2 reduction vs single-unit!)
            let n_sq_sym =
                (sig_r * (n1h_n + n2h_n) + sig_h * (n1r_n + n2r_n) + n1r_n * n2h_n + n2r_n * n1h_n)
                    / (4.0 * m_tot);

            let raw_c = (g_sym.norm_sqr() / (pr_avg * ph_avg).max(1e-30)).clamp(0.0, 1.0);
            let int_c = if sig_r > 1e-18 && sig_h > 1e-18 {
                ((g_sym.norm_sqr() - n_sq_sym).max(0.0) / (sig_r * sig_h)).clamp(0.0, 1.0)
            } else {
                0.0
            };
            // Exact combined intrinsic-incoherence + dual-unit counting-noise phase uncertainty
            let var_g = (sig_r * sig_h - g_sym.norm_sqr()).max(0.0) / m_tot + n_sq_sym;
            let dphi = (var_g / (2.0 * g_sym.norm_sqr().max(1e-30))).sqrt().min(PI);
            (g_sym, raw_c, int_c, dphi)
        } else {
            let c_avg = c12_acc / nb_f;
            let pr_avg = p1r_acc / nb_f;
            let ph_avg = p1h_acc / nb_f;
            let p_dead_r = zhang_deadtime_leahy_noise_subband(
                f_mid,
                total_det_rate,
                r1_ref_rate,
                dt,
                LAXPC_DEADTIME_SEC,
            );
            let p_dead_h = zhang_deadtime_leahy_noise_subband(
                f_mid,
                total_det_rate,
                r1_hard_rate,
                dt,
                LAXPC_DEADTIME_SEC,
            );
            let noise_r_pow = 0.5 * p_dead_r * mean_n1r;
            let noise_h_pow = 0.5 * p_dead_h * mean_n1h;
            let raw_c = (c_avg.norm_sqr() / (pr_avg * ph_avg).max(1e-12)).clamp(0.0, 1.0);
            let n_sq = (pr_avg * noise_h_pow + ph_avg * noise_r_pow - noise_r_pow * noise_h_pow)
                .max(0.0)
                / m_tot;
            let sig_r = (pr_avg - noise_r_pow).max(1e-9);
            let sig_h = (ph_avg - noise_h_pow).max(1e-9);
            let int_c = ((c_avg.norm_sqr() - n_sq).max(0.0) / (sig_r * sig_h)).clamp(0.0, 1.0);
            let dphi = ((1.0 - raw_c).max(1e-5) / (2.0 * raw_c.max(1e-4) * m_tot))
                .sqrt()
                .min(PI);
            (c_avg, raw_c, int_c, dphi)
        };

        let phase_rad = c_norm.arg();
        let lag_ms = 1000.0 * phase_rad / (2.0 * PI * f_mid);
        let lag_err_ms = 1000.0 * phase_err / (2.0 * PI * f_mid);

        lag_vs_freq.push(LagFreqPoint {
            f_lo_hz: fa,
            f_hi_hz: fb,
            f_mid_hz: f_mid,
            phase_lag_rad: phase_rad,
            phase_err_rad: phase_err,
            time_lag_ms: lag_ms,
            time_lag_err_ms: lag_err_ms,
            raw_coherence: raw_coh,
            intrinsic_coherence: int_coh,
            n_freq_bins: nb,
        });
    }

    // -------------------------------------------------------------------------
    // 3. Centroid-Tracked QPO Lag-Energy Spectrum + GTI-Resolved Lag Drift
    // -------------------------------------------------------------------------
    let sub_bands = [
        (6.0, 9.0),
        (9.0, 12.0),
        (12.0, 16.0),
        (16.0, 22.0),
        (22.0, 35.0),
    ];
    let t1_subs: Vec<Vec<f64>> = sub_bands
        .iter()
        .map(|&(a, b)| filter_times_by_energy(primary, a, b))
        .collect();
    let t2_subs_opt: Option<Vec<Vec<f64>>> = secondary.map(|s| {
        sub_bands
            .iter()
            .map(|&(a, b)| filter_times_by_energy(s, a, b))
            .collect()
    });

    // Map GTI index -> tracked QPO centroid frequency (fallback to global qpo_freq_hz)
    let gti_qpo_map: std::collections::HashMap<usize, f64> = gti_evolution
        .iter()
        .map(|g| (g.gti_index, g.peak_freq_hz))
        .collect();

    let mut lag_vs_energy = Vec::new();
    let mut gti_qpo_lag_drift = Vec::new();

    if let Some(f0_global) = qpo_freq_hz {
        let mut cs_qpo = vec![Complex64::new(0.0, 0.0); sub_bands.len()];
        let mut pr_qpo = vec![0.0; sub_bands.len()];
        let mut ps_qpo = vec![0.0; sub_bands.len()];
        let mut cs_bln = vec![Complex64::new(0.0, 0.0); sub_bands.len()];
        let mut pr_bln = vec![0.0; sub_bands.len()];
        let mut ps_bln = vec![0.0; sub_bands.len()];
        let mut cs_h2 = vec![Complex64::new(0.0, 0.0); sub_bands.len()];
        let mut pr_h2 = vec![0.0; sub_bands.len()];
        let mut ps_h2 = vec![0.0; sub_bands.len()];
        let mut n_le_segs = 0usize;
        let mut f_weighted_sum = 0.0;
        let mut h2_bins_sum = 0.0;

        // Also track GTI-by-GTI lag between 3-6 keV and 10-30 keV at each GTI's own QPO peak!
        let mut gti_cs: std::collections::BTreeMap<usize, (Complex64, f64, f64, usize, f64)> =
            std::collections::BTreeMap::new();

        for &(t0, g_idx) in &segs {
            let f_pk = gti_qpo_map
                .get(&g_idx)
                .copied()
                .filter(|&f| (f - f0_global).abs() < 0.45 * f0_global)
                .unwrap_or(f0_global);

            let (l1r, n1r) = bin_segment(&t1_ref, t0, dt, n_bins);
            if n1r < 8.0 {
                continue;
            }
            let f1r = compute_rfft(&l1r, &fft);
            let f2r_opt = t2_ref_opt.as_ref().and_then(|t2r| {
                let (l2r, n2r) = bin_segment(t2r, t0, dt, n_bins);
                if n2r >= 8.0 {
                    Some((compute_rfft(&l2r, &fft), n2r))
                } else {
                    None
                }
            });

            // QPO window around instantaneous GTI centroid `f_pk +- 0.12 Hz`
            let hw_q = (0.08 * f_pk).max(0.11);
            let q_bins: Vec<usize> = (1..n_freq)
                .filter(|&k| (freqs[k] - f_pk).abs() <= hw_q)
                .collect();
            let h2_bins: Vec<usize> = (1..n_freq)
                .filter(|&k| (freqs[k] - 2.0 * f_pk).abs() <= 0.22)
                .collect();
            let bln_bins: Vec<usize> = (1..n_freq)
                .filter(|&k| freqs[k] >= 0.15 && freqs[k] <= 0.70)
                .collect();
            if q_bins.is_empty() {
                continue;
            }

            // Per-GTI hard-vs-soft lag at f_pk (efficiency-normalized symmetrized cross-unit)
            let (l1h, n1h) = bin_segment(&t1_hard, t0, dt, n_bins);
            if n1h >= 8.0 {
                let f1h = compute_rfft(&l1h, &fft);
                let f2h_opt = t2_hard_opt.as_ref().and_then(|t2h| {
                    let (l2h, n2h) = bin_segment(t2h, t0, dt, n_bins);
                    if n2h >= 8.0 {
                        Some((compute_rfft(&l2h, &fft), n2h))
                    } else {
                        None
                    }
                });
                let mut cq = Complex64::new(0.0, 0.0);
                let mut prq = 0.0;
                let mut phq = 0.0;
                for &k in &q_bins {
                    if let (Some((ref f2r, n2r)), Some((ref f2h, n2h))) = (&f2r_opt, &f2h_opt) {
                        let s1 = f1r[k] / n1r;
                        let s2 = f2r[k] / *n2r;
                        let h1 = f1h[k] / n1h;
                        let h2 = f2h[k] / *n2h;
                        cq += 0.5 * (s1 * h2.conj() + s2 * h1.conj());
                        prq += 0.5 * (s1.norm_sqr() + s2.norm_sqr());
                        phq += 0.5 * (h1.norm_sqr() + h2.norm_sqr());
                    } else {
                        let s1 = f1r[k] / n1r;
                        let h1 = f1h[k] / n1h;
                        cq += s1 * h1.conj();
                        prq += s1.norm_sqr();
                        phq += h1.norm_sqr();
                    }
                }
                let entry =
                    gti_cs
                        .entry(g_idx)
                        .or_insert((Complex64::new(0.0, 0.0), 0.0, 0.0, 0, f_pk));
                entry.0 += cq / q_bins.len() as f64;
                entry.1 += prq / q_bins.len() as f64;
                entry.2 += phq / q_bins.len() as f64;
                entry.3 += 1;
            }

            for bi in 0..sub_bands.len() {
                let (l1s, n1s) = bin_segment(&t1_subs[bi], t0, dt, n_bins);
                if n1s < 5.0 {
                    continue;
                }
                let f1s = compute_rfft(&l1s, &fft);
                let f2s_opt = t2_subs_opt.as_ref().and_then(|v| {
                    let (l2s, n2s) = bin_segment(&v[bi], t0, dt, n_bins);
                    if n2s >= 5.0 {
                        Some((compute_rfft(&l2s, &fft), n2s))
                    } else {
                        None
                    }
                });

                let mut cq = Complex64::new(0.0, 0.0);
                let mut prq = 0.0;
                let mut psq = 0.0;
                for &k in &q_bins {
                    if let (Some((ref f2r, n2r)), Some((ref f2s, n2s))) = (&f2r_opt, &f2s_opt) {
                        let r1 = f1r[k] / n1r;
                        let r2 = f2r[k] / *n2r;
                        let s1 = f1s[k] / n1s;
                        let s2 = f2s[k] / *n2s;
                        cq += 0.5 * (r1 * s2.conj() + r2 * s1.conj());
                        prq += 0.5 * (r1.norm_sqr() + r2.norm_sqr());
                        psq += 0.5 * (s1.norm_sqr() + s2.norm_sqr());
                    } else {
                        let r1 = f1r[k] / n1r;
                        let s1 = f1s[k] / n1s;
                        cq += r1 * s1.conj();
                        prq += r1.norm_sqr();
                        psq += s1.norm_sqr();
                    }
                }
                cs_qpo[bi] += cq / q_bins.len() as f64;
                pr_qpo[bi] += prq / q_bins.len() as f64;
                ps_qpo[bi] += psq / q_bins.len() as f64;

                if !bln_bins.is_empty() {
                    let mut cb = Complex64::new(0.0, 0.0);
                    let mut prb = 0.0;
                    let mut psb = 0.0;
                    for &k in &bln_bins {
                        if let (Some((ref f2r, n2r)), Some((ref f2s, n2s))) = (&f2r_opt, &f2s_opt) {
                            let r1 = f1r[k] / n1r;
                            let r2 = f2r[k] / *n2r;
                            let s1 = f1s[k] / n1s;
                            let s2 = f2s[k] / *n2s;
                            cb += 0.5 * (r1 * s2.conj() + r2 * s1.conj());
                            prb += 0.5 * (r1.norm_sqr() + r2.norm_sqr());
                            psb += 0.5 * (s1.norm_sqr() + s2.norm_sqr());
                        } else {
                            let r1 = f1r[k] / n1r;
                            let s1 = f1s[k] / n1s;
                            cb += r1 * s1.conj();
                            prb += r1.norm_sqr();
                            psb += s1.norm_sqr();
                        }
                    }
                    cs_bln[bi] += cb / bln_bins.len() as f64;
                    pr_bln[bi] += prb / bln_bins.len() as f64;
                    ps_bln[bi] += psb / bln_bins.len() as f64;
                }

                if !h2_bins.is_empty() {
                    let mut ch = Complex64::new(0.0, 0.0);
                    let mut prh = 0.0;
                    let mut psh = 0.0;
                    for &k in &h2_bins {
                        if let (Some((ref f2r, n2r)), Some((ref f2s, n2s))) = (&f2r_opt, &f2s_opt) {
                            let r1 = f1r[k] / n1r;
                            let r2 = f2r[k] / *n2r;
                            let s1 = f1s[k] / n1s;
                            let s2 = f2s[k] / *n2s;
                            ch += 0.5 * (r1 * s2.conj() + r2 * s1.conj());
                            prh += 0.5 * (r1.norm_sqr() + r2.norm_sqr());
                            psh += 0.5 * (s1.norm_sqr() + s2.norm_sqr());
                        } else {
                            let r1 = f1r[k] / n1r;
                            let s1 = f1s[k] / n1s;
                            ch += r1 * s1.conj();
                            prh += r1.norm_sqr();
                            psh += s1.norm_sqr();
                        }
                    }
                    cs_h2[bi] += ch / h2_bins.len() as f64;
                    pr_h2[bi] += prh / h2_bins.len() as f64;
                    ps_h2[bi] += psh / h2_bins.len() as f64;
                }
            }
            n_le_segs += 1;
            f_weighted_sum += f_pk;
            h2_bins_sum += h2_bins.len() as f64;
        }

        if n_le_segs > 0 {
            let f_mean = f_weighted_sum / n_le_segs as f64;
            let n_q_bins = ((2.0 * (0.08 * f_mean).max(0.11)) / df).max(1.0);
            let m_q = n_le_segs as f64 * n_q_bins;
            let m_b = n_le_segs as f64 * ((0.70 - 0.15) / df).max(1.0);
            let m_h2 = h2_bins_sum.max(1.0);
            // Symmetrized cross-unit halves uncorrelated noise variance
            let sym_factor = if cross_unit { 2.0 } else { 1.0 };

            for (bi, &(elo, ehi)) in sub_bands.iter().enumerate() {
                let g2_q =
                    (cs_qpo[bi].norm_sqr() / (pr_qpo[bi] * ps_qpo[bi]).max(1e-30)).clamp(0.0, 1.0);
                let dphi_q = ((1.0 - g2_q).max(1e-5) / (2.0 * g2_q.max(1e-4) * m_q * sym_factor))
                    .sqrt()
                    .min(PI);
                let lag_q = 1000.0 * cs_qpo[bi].arg() / (2.0 * PI * f_mean);
                let err_q = 1000.0 * dphi_q / (2.0 * PI * f_mean);

                let g2_b =
                    (cs_bln[bi].norm_sqr() / (pr_bln[bi] * ps_bln[bi]).max(1e-30)).clamp(0.0, 1.0);
                let dphi_b = ((1.0 - g2_b).max(1e-5) / (2.0 * g2_b.max(1e-4) * m_b * sym_factor))
                    .sqrt()
                    .min(PI);
                let lag_b = 1000.0 * cs_bln[bi].arg() / (2.0 * PI * 0.42);
                let err_b = 1000.0 * dphi_b / (2.0 * PI * 0.42);

                let g2_h2 =
                    (cs_h2[bi].norm_sqr() / (pr_h2[bi] * ps_h2[bi]).max(1e-30)).clamp(0.0, 1.0);
                let dphi_h2 = ((1.0 - g2_h2).max(1e-5)
                    / (2.0 * g2_h2.max(1e-4) * m_h2 * sym_factor))
                    .sqrt()
                    .min(PI);
                let lag_h2 = Some(1000.0 * cs_h2[bi].arg() / (2.0 * PI * (2.0 * f_mean)));
                let err_h2 = Some(1000.0 * dphi_h2 / (2.0 * PI * (2.0 * f_mean)));
                lag_vs_energy.push(LagEnergyPoint {
                    e_lo_kev: elo,
                    e_hi_kev: ehi,
                    e_mid_kev: 0.5 * (elo + ehi),
                    qpo_lag_ms: lag_q,
                    qpo_lag_err_ms: err_q,
                    qpo_raw_coherence: g2_q,
                    bln_lag_ms: lag_b,
                    bln_lag_err_ms: err_b,
                    h2_lag_ms: lag_h2,
                    h2_lag_err_ms: err_h2,
                    h2_raw_coherence: Some(g2_h2),
                });
            }

            for (g_idx, (c_acc, pr_acc, ph_acc, ns, f_pk)) in gti_cs {
                if ns < 5 {
                    continue;
                }
                let g2 = (c_acc.norm_sqr() / (pr_acc * ph_acc).max(1e-30)).clamp(0.0, 1.0);
                let m_g = ns as f64 * n_q_bins * sym_factor;
                let dphi = ((1.0 - g2).max(1e-5) / (2.0 * g2.max(1e-4) * m_g))
                    .sqrt()
                    .min(PI);
                let lag = 1000.0 * c_acc.arg() / (2.0 * PI * f_pk);
                let err = 1000.0 * dphi / (2.0 * PI * f_pk);
                gti_qpo_lag_drift.push(GtiLagPoint {
                    gti_index: g_idx,
                    qpo_freq_hz: f_pk,
                    qpo_lag_ms: lag,
                    qpo_lag_err_ms: err,
                    raw_coherence: g2,
                });
            }
        }
    }

    // -------------------------------------------------------------------------
    // 4. Physical Corona Geometry & Lense-Thirring Inner Disk Radius Inference
    // -------------------------------------------------------------------------
    let bln_lag_opt = lag_vs_freq
        .iter()
        .find(|p| p.f_mid_hz >= 0.35 && p.f_mid_hz <= 1.1)
        .map(|p| p.time_lag_ms);
    let qpo_lag_opt = qpo_freq_hz.and_then(|f0| {
        lag_vs_freq
            .iter()
            .min_by(|a, b| (a.f_mid_hz - f0).abs().total_cmp(&(b.f_mid_hz - f0).abs()))
            .map(|p| p.time_lag_ms)
    });
    let bln_light_km = bln_lag_opt.map(|ms| ms.abs() * 299.792458);
    let bln_light_rg = bln_light_km.map(|km| km / 14.77); // 10 M_sun BH: R_g = 14.77 km
    let soft_dip = match (qpo_lag_opt, bln_lag_opt) {
        (Some(ql), Some(bl)) => Some(ql - bl),
        _ => None,
    };

    let (lt_start, lt_end) = if qpo_freq_hz.is_some() && gti_evolution.len() >= 2 {
        let f_start = gti_evolution.first().unwrap().peak_freq_hz;
        let f_end = gti_evolution.last().unwrap().peak_freq_hz;
        if f_start > 0.3 && f_end > 0.3 {
            (
                Some(lense_thirring_radius_rg(f_start, 10.0, 0.7)),
                Some(lense_thirring_radius_rg(f_end, 10.0, 0.7)),
            )
        } else {
            (None, None)
        }
    } else if let Some(f0) = qpo_freq_hz {
        let r = lense_thirring_radius_rg(f0, 10.0, 0.7);
        (Some(r), Some(r))
    } else {
        (None, None)
    };

    SpectralTimingTomography {
        cross_unit_deadtime_free: cross_unit,
        ref_band_kev: ref_band,
        lag_freq_hard_band_kev: hard_band,
        broadband_rms_band_hz: (0.1, 16.0),
        qpo_rms_band_hz: q_lo_hi,
        rms_vs_energy,
        lag_vs_freq,
        lag_vs_energy,
        gti_qpo_lag_drift,
        corona_geometry: CoronaGeometryEstimate {
            bln_light_travel_km: bln_light_km,
            bln_light_travel_rg_10msun: bln_light_rg,
            qpo_relative_soft_dip_ms: soft_dip,
            lt_inner_radius_start_rg: lt_start,
            lt_inner_radius_end_rg: lt_end,
        },
    }
}
