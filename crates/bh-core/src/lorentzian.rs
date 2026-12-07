//! Automated Multi-Lorentzian Power Density Spectrum & QPO Decomposition (Belloni, Psaltis &
//! van der Klis 2002):
//! - Fits 2-component zero-centered Band-Limited Noise (BLN) continuum
//! - Scans continuum-subtracted residuals for quasi-periodic oscillations (`0.08-18 Hz`)
//! - Automatically tests fundamental QPO, 2nd harmonic (`2 * nu_0`), and sub-harmonic (`0.5 * nu_0`)
//! - Computes exact `delta_chi2`, `Q = nu_0 / FWHM`, fractional RMS (%), and 1-sigma covariance errors.

use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

use crate::linalg::levenberg_marquardt;
use crate::timing::{CoherentPulsation, RebinnedPdsBin};

/// One Lorentzian component in Belloni et al. (2002) normalization:
/// `L(nu) = r^2 * (fwhm / (2*pi)) / ((nu - nu_0)^2 + (fwhm / 2)^2)` (units: `RMS^2 / Hz`),
/// whose integral from `0` to `infinity` equals `r^2` (for `nu_0 >> fwhm`) or `r^2 * (0.5 + atan(2*nu_0/fwhm)/pi)`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LorentzianComponent {
    pub role: String,
    pub centroid_hz: f64,
    pub centroid_err_hz: f64,
    pub fwhm_hz: f64,
    pub fwhm_err_hz: f64,
    /// Characteristic peak frequency in `nu * P(nu)` space: `nu_max = sqrt(nu_0^2 + (FWHM/2)^2)`.
    pub nu_max_hz: f64,
    /// Quality factor `Q = nu_0 / FWHM` (`Q >= 2` defines a QPO; `Q = 0` for zero-centered BLN).
    pub quality_factor: f64,
    /// Integrated fractional RMS (`%`) from `0` to `infinity`.
    pub rms_pct: f64,
    pub rms_err_pct: f64,
    /// Raw Lorentzian normalization `N` (`integral_{-inf}^{+inf} = N`).
    pub norm_rms2: f64,
    pub norm_err_rms2: f64,
    /// Single-component detection significance `N / sigma_N` (and `sqrt(delta_chi2)`).
    pub significance_sigma: f64,
}

/// Complete automated multi-Lorentzian fit & QPO discovery report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QpoDecomposition {
    pub fit_band_hz: (f64, f64),
    pub continuum_chi2: f64,
    pub continuum_dof: usize,
    pub full_model_chi2: f64,
    pub full_model_dof: usize,
    pub full_reduced_chi2: f64,
    pub qpo_detected: bool,
    pub qpo_delta_chi2: f64,
    pub qpo_type_guess: String,
    pub fundamental_qpo: Option<LorentzianComponent>,
    pub second_harmonic: Option<LorentzianComponent>,
    pub sub_harmonic: Option<LorentzianComponent>,
    pub components: Vec<LorentzianComponent>,
    /// Model evaluation on the fit frequency grid (`freq_hz`, `model_rms2_per_hz`, `bln_only_rms2_per_hz`).
    pub fit_curve_freq_hz: Vec<f64>,
    pub fit_curve_total_rms2: Vec<f64>,
    pub fit_curve_bln_rms2: Vec<f64>,
}

/// Evaluate a Lorentzian `L(nu; norm, nu_0, fwhm)` whose integral over `(-inf, +inf)` is `norm`.
#[inline]
pub fn eval_lorentzian(nu: f64, norm: f64, nu0: f64, fwhm: f64) -> f64 {
    let h = (0.5 * fwhm).max(1e-5);
    norm * (h / PI) / ((nu - nu0).powi(2) + h * h)
}

/// Positive-frequency integrated fractional RMS (`%`) of a Lorentzian `L(nu; norm, nu0, fwhm)`.
#[inline]
pub fn lorentzian_rms_pct(norm: f64, nu0: f64, fwhm: f64) -> f64 {
    if norm <= 0.0 {
        return 0.0;
    }
    let h = (0.5 * fwhm).max(1e-5);
    let pos_frac = 0.5 + (nu0 / h).atan() / PI;
    (norm * pos_frac).max(0.0).sqrt() * 100.0
}

fn make_component(
    role: &str,
    norm: f64,
    norm_err: f64,
    nu0: f64,
    nu0_err: f64,
    fwhm: f64,
    fwhm_err: f64,
) -> LorentzianComponent {
    let h = 0.5 * fwhm;
    let nu_max = (nu0 * nu0 + h * h).sqrt();
    let q = if fwhm > 1e-6 { nu0 / fwhm } else { 0.0 };
    let rms_pct = lorentzian_rms_pct(norm, nu0, fwhm);
    let rms_err_pct = if norm > 1e-10 {
        0.5 * rms_pct * (norm_err / norm)
    } else {
        0.0
    };
    let sig = if norm_err > 1e-12 {
        (norm / norm_err).max(0.0)
    } else {
        0.0
    };
    LorentzianComponent {
        role: role.to_string(),
        centroid_hz: nu0,
        centroid_err_hz: nu0_err,
        fwhm_hz: fwhm,
        fwhm_err_hz: fwhm_err,
        nu_max_hz: nu_max,
        quality_factor: q,
        rms_pct,
        rms_err_pct,
        norm_rms2: norm,
        norm_err_rms2: norm_err,
        significance_sigma: sig,
    }
}

/// Fit an automated multi-Lorentzian model (`2 x BLN` + optional fundamental QPO + 2nd harmonic
/// + sub-harmonic) to a logarithmically rebinned PDS or cross-detector cospectrum.
pub fn decompose_pds_qpo(
    bins: &[RebinnedPdsBin],
    coherent: &CoherentPulsation,
) -> QpoDecomposition {
    let f_min = 0.03;
    let f_max = 25.0;

    // Filter usable bins inside [f_min, f_max], masking out confirmed coherent pulsar spikes
    // (`Q > 50`, e.g. Cen X-3 0.207 Hz) so a coherent spin line is never misclassified as a BH QPO!
    let usable: Vec<&RebinnedPdsBin> = bins
        .iter()
        .filter(|b| {
            if b.freq_hz < f_min
                || b.freq_hz > f_max
                || b.rms2_err <= 0.0
                || !b.rms2_per_hz.is_finite()
            {
                return false;
            }
            if coherent.detected && coherent.quality_factor_est >= 35.0 {
                let f0 = coherent.freq_hz;
                for m in 1..=6 {
                    let fm = f0 * m as f64;
                    if (b.freq_hz - fm).abs() < (0.04 * fm).max(0.03) {
                        return false;
                    }
                }
            }
            true
        })
        .collect();

    if usable.len() < 10 {
        return QpoDecomposition {
            fit_band_hz: (f_min, f_max),
            continuum_chi2: 0.0,
            continuum_dof: 0,
            full_model_chi2: 0.0,
            full_model_dof: 0,
            full_reduced_chi2: 0.0,
            qpo_detected: false,
            qpo_delta_chi2: 0.0,
            qpo_type_guess: "None".to_string(),
            fundamental_qpo: None,
            second_harmonic: None,
            sub_harmonic: None,
            components: Vec::new(),
            fit_curve_freq_hz: Vec::new(),
            fit_curve_total_rms2: Vec::new(),
            fit_curve_bln_rms2: Vec::new(),
        };
    }

    let freqs: Vec<f64> = usable.iter().map(|b| b.freq_hz).collect();
    let y: Vec<f64> = usable.iter().map(|b| b.rms2_per_hz).collect();
    let sig: Vec<f64> = usable.iter().map(|b| b.rms2_err).collect();

    // -------------------------------------------------------------------------
    // Step 1: Fit 2-component zero-centered Band-Limited Noise (BLN_low + BLN_high)
    // Params: [n1, fwhm1, n2, fwhm2]
    // -------------------------------------------------------------------------
    let bln_init = vec![0.02, 0.5, 0.015, 5.0];
    let bln_lo = vec![0.0, 0.05, 0.0, 0.8];
    let bln_hi = vec![2.0, 4.0, 2.0, 40.0];
    let bln_fit = levenberg_marquardt(&bln_init, &bln_lo, &bln_hi, &y, &sig, 60, |p| {
        freqs
            .iter()
            .map(|&f| eval_lorentzian(f, p[0], 0.0, p[1]) + eval_lorentzian(f, p[2], 0.0, p[3]))
            .collect()
    });

    let bln_model: Vec<f64> = freqs
        .iter()
        .map(|&f| {
            eval_lorentzian(f, bln_fit.params[0], 0.0, bln_fit.params[1])
                + eval_lorentzian(f, bln_fit.params[2], 0.0, bln_fit.params[3])
        })
        .collect();

    // -------------------------------------------------------------------------
    // Step 2: Scan positive residuals (`0.12 - 15 Hz`) for strongest QPO candidate
    // -------------------------------------------------------------------------
    let mut best_cand_f = 1.5;
    let mut best_cand_snr = 0.0;
    for i in 0..freqs.len() {
        if freqs[i] < 0.12 || freqs[i] > 15.0 {
            continue;
        }
        // 3-bin smoothed excess significance catches narrow and moderately broad QPOs cleanly
        let lo = i.saturating_sub(1);
        let hi = (i + 1).min(freqs.len() - 1);
        let mut num = 0.0;
        let mut den = 0.0;
        for k in lo..=hi {
            let w = 1.0 / (sig[k] * sig[k]);
            num += (y[k] - bln_model[k]) * w;
            den += w;
        }
        let snr = num / den.sqrt().max(1e-12);
        if snr > best_cand_snr {
            best_cand_snr = snr;
            best_cand_f = freqs[i];
        }
    }

    // -------------------------------------------------------------------------
    // Step 3: Fit `2 x BLN + Fundamental QPO` (`7 params`)
    // Params: [n1, w1, n2, w2, q_norm, q_nu0, q_fwhm]
    // -------------------------------------------------------------------------
    let mut q_init = bln_fit.params.clone();
    q_init.extend_from_slice(&[0.015, best_cand_f, (0.12 * best_cand_f).max(0.05)]);
    let q_lo = vec![
        0.0,
        0.05,
        0.0,
        0.8,
        0.0,
        (best_cand_f * 0.65).max(0.08),
        0.015,
    ];
    let q_hi = vec![
        2.0,
        4.0,
        2.0,
        40.0,
        1.0,
        (best_cand_f * 1.45).min(18.0),
        (best_cand_f * 0.75).max(0.5),
    ];

    let qpo_fit = levenberg_marquardt(&q_init, &q_lo, &q_hi, &y, &sig, 80, |p| {
        freqs
            .iter()
            .map(|&f| {
                eval_lorentzian(f, p[0], 0.0, p[1])
                    + eval_lorentzian(f, p[2], 0.0, p[3])
                    + eval_lorentzian(f, p[4], p[5], p[6])
            })
            .collect()
    });

    let delta_chi2_qpo = (bln_fit.chi2 - qpo_fit.chi2).max(0.0);
    let q_factor_cand = qpo_fit.params[5] / qpo_fit.params[6].max(1e-5);
    let q_norm_sig = if qpo_fit.errors_1sigma[4] > 1e-12 {
        qpo_fit.params[4] / qpo_fit.errors_1sigma[4]
    } else {
        0.0
    };

    // Strict physical QPO acceptance: delta_chi2 >= 25 (~4.5 sigma for 3 dof), Q >= 2.0, and RMS > 1.0%
    let q_rms_cand = lorentzian_rms_pct(qpo_fit.params[4], qpo_fit.params[5], qpo_fit.params[6]);
    let qpo_detected =
        delta_chi2_qpo >= 25.0 && q_factor_cand >= 2.0 && q_rms_cand >= 1.0 && q_norm_sig >= 3.0;

    if !qpo_detected {
        let mut comps = Vec::new();
        if bln_fit.params[0] > 1e-6 {
            comps.push(make_component(
                "BLN_Low",
                bln_fit.params[0],
                bln_fit.errors_1sigma[0],
                0.0,
                0.0,
                bln_fit.params[1],
                bln_fit.errors_1sigma[1],
            ));
        }
        if bln_fit.params[2] > 1e-6 {
            comps.push(make_component(
                "BLN_High",
                bln_fit.params[2],
                bln_fit.errors_1sigma[2],
                0.0,
                0.0,
                bln_fit.params[3],
                bln_fit.errors_1sigma[3],
            ));
        }
        return QpoDecomposition {
            fit_band_hz: (f_min, f_max),
            continuum_chi2: bln_fit.chi2,
            continuum_dof: bln_fit.dof,
            full_model_chi2: bln_fit.chi2,
            full_model_dof: bln_fit.dof,
            full_reduced_chi2: bln_fit.reduced_chi2,
            qpo_detected: false,
            qpo_delta_chi2: delta_chi2_qpo,
            qpo_type_guess: "None (Broadband Continuum Only)".to_string(),
            fundamental_qpo: None,
            second_harmonic: None,
            sub_harmonic: None,
            components: comps,
            fit_curve_freq_hz: freqs,
            fit_curve_total_rms2: bln_model.clone(),
            fit_curve_bln_rms2: bln_model,
        };
    }

    // -------------------------------------------------------------------------
    // Step 4: Test Second Harmonic (`~2 * nu_0`) and Sub-Harmonic (`~0.5 * nu_0`)
    // -------------------------------------------------------------------------
    let nu0 = qpo_fit.params[5];
    let fwhm0 = qpo_fit.params[6];

    let mut active_fit = qpo_fit.clone();
    let mut has_h2 = false;
    let mut has_sub = false;

    // Test 2nd harmonic if 2 * nu0 lies inside fit band
    if 2.0 * nu0 < f_max * 0.9 {
        let mut h2_init = active_fit.params.clone();
        h2_init.extend_from_slice(&[active_fit.params[4] * 0.25, 2.0 * nu0, fwhm0 * 2.0]);
        let mut h2_lo = q_lo.clone();
        h2_lo.extend_from_slice(&[0.0, 1.85 * nu0, (0.5 * fwhm0).max(0.03)]);
        let mut h2_hi = q_hi.clone();
        h2_hi.extend_from_slice(&[0.5, (2.15 * nu0).min(f_max), (6.0 * fwhm0).max(1.0)]);
        let h2_fit = levenberg_marquardt(&h2_init, &h2_lo, &h2_hi, &y, &sig, 80, |p| {
            freqs
                .iter()
                .map(|&f| {
                    eval_lorentzian(f, p[0], 0.0, p[1])
                        + eval_lorentzian(f, p[2], 0.0, p[3])
                        + eval_lorentzian(f, p[4], p[5], p[6])
                        + eval_lorentzian(f, p[7], p[8], p[9])
                })
                .collect()
        });
        let dchi2_h2 = active_fit.chi2 - h2_fit.chi2;
        let h2_q = h2_fit.params[8] / h2_fit.params[9].max(1e-5);
        if dchi2_h2 >= 12.0 && h2_q >= 1.5 && h2_fit.params[7] > 1e-5 {
            active_fit = h2_fit;
            has_h2 = true;
        }
    }

    // Test sub-harmonic (`~0.5 * nu0`) if 0.5 * nu0 >= 0.25 Hz
    if 0.5 * nu0 >= 0.25 {
        let mut sub_init = active_fit.params.clone();
        sub_init.extend_from_slice(&[active_fit.params[4] * 0.2, 0.5 * nu0, fwhm0 * 1.5]);
        let mut sub_lo = q_lo.clone();
        let mut sub_hi = q_hi.clone();
        if has_h2 {
            sub_lo.extend_from_slice(&[0.0, 1.85 * nu0, (0.5 * fwhm0).max(0.03)]);
            sub_hi.extend_from_slice(&[0.5, (2.15 * nu0).min(f_max), (6.0 * fwhm0).max(1.0)]);
        }
        sub_lo.extend_from_slice(&[0.0, 0.42 * nu0, (0.4 * fwhm0).max(0.03)]);
        sub_hi.extend_from_slice(&[0.5, 0.58 * nu0, (4.0 * fwhm0).max(0.5)]);

        let sub_fit = levenberg_marquardt(&sub_init, &sub_lo, &sub_hi, &y, &sig, 80, |p| {
            freqs
                .iter()
                .map(|&f| {
                    let mut v = eval_lorentzian(f, p[0], 0.0, p[1])
                        + eval_lorentzian(f, p[2], 0.0, p[3])
                        + eval_lorentzian(f, p[4], p[5], p[6]);
                    if has_h2 {
                        v += eval_lorentzian(f, p[7], p[8], p[9])
                            + eval_lorentzian(f, p[10], p[11], p[12]);
                    } else {
                        v += eval_lorentzian(f, p[7], p[8], p[9]);
                    }
                    v
                })
                .collect()
        });
        let idx_sub = if has_h2 { 10 } else { 7 };
        let dchi2_sub = active_fit.chi2 - sub_fit.chi2;
        let sub_q = sub_fit.params[idx_sub + 1] / sub_fit.params[idx_sub + 2].max(1e-5);
        if dchi2_sub >= 12.0 && sub_q >= 1.5 && sub_fit.params[idx_sub] > 1e-5 {
            active_fit = sub_fit;
            has_sub = true;
        }
    }

    let p = &active_fit.params;
    let pe = &active_fit.errors_1sigma;
    let mut comps = Vec::new();
    if p[0] > 1e-6 {
        comps.push(make_component(
            "BLN_Low", p[0], pe[0], 0.0, 0.0, p[1], pe[1],
        ));
    }
    if p[2] > 1e-6 {
        comps.push(make_component(
            "BLN_High", p[2], pe[2], 0.0, 0.0, p[3], pe[3],
        ));
    }
    let fund = make_component("QPO_Fundamental", p[4], pe[4], p[5], pe[5], p[6], pe[6]);
    comps.push(fund.clone());

    let h2_comp = if has_h2 {
        let c = make_component("QPO_2ndHarmonic", p[7], pe[7], p[8], pe[8], p[9], pe[9]);
        comps.push(c.clone());
        Some(c)
    } else {
        None
    };

    let sub_comp = if has_sub {
        let k = if has_h2 { 10 } else { 7 };
        let c = make_component(
            "QPO_SubHarmonic",
            p[k],
            pe[k],
            p[k + 1],
            pe[k + 1],
            p[k + 2],
            pe[k + 2],
        );
        comps.push(c.clone());
        Some(c)
    } else {
        None
    };

    // Classify QPO phenomenology (Casella, Belloni & Stella 2005):
    // Type-C: strong flat-top BLN + Q >= 3 + RMS ~ 3-20% (0.1-10 Hz)
    // Type-B: weak BLN + narrow 4-6 Hz QPO
    let bln_rms = (lorentzian_rms_pct(p[0], 0.0, p[1]).powi(2)
        + lorentzian_rms_pct(p[2], 0.0, p[3]).powi(2))
    .sqrt();
    let qpo_type = if fund.quality_factor >= 3.0 && bln_rms >= 6.0 {
        "Type-C QPO (Strong Flat-Top BLN + High-Q Oscillation)".to_string()
    } else if fund.centroid_hz >= 4.0 && fund.centroid_hz <= 7.0 && bln_rms < 6.0 {
        "Type-B QPO (Weak Continuum, SIMS Signature)".to_string()
    } else {
        "Low-Frequency QPO".to_string()
    };

    let fit_bln: Vec<f64> = freqs
        .iter()
        .map(|&f| eval_lorentzian(f, p[0], 0.0, p[1]) + eval_lorentzian(f, p[2], 0.0, p[3]))
        .collect();
    let fit_tot: Vec<f64> = freqs
        .iter()
        .map(|&f| {
            comps
                .iter()
                .map(|c| eval_lorentzian(f, c.norm_rms2, c.centroid_hz, c.fwhm_hz))
                .sum()
        })
        .collect();

    QpoDecomposition {
        fit_band_hz: (f_min, f_max),
        continuum_chi2: bln_fit.chi2,
        continuum_dof: bln_fit.dof,
        full_model_chi2: active_fit.chi2,
        full_model_dof: active_fit.dof,
        full_reduced_chi2: active_fit.reduced_chi2,
        qpo_detected: true,
        qpo_delta_chi2: (bln_fit.chi2 - active_fit.chi2).max(delta_chi2_qpo),
        qpo_type_guess: qpo_type,
        fundamental_qpo: Some(fund),
        second_harmonic: h2_comp,
        sub_harmonic: sub_comp,
        components: comps,
        fit_curve_freq_hz: freqs,
        fit_curve_total_rms2: fit_tot,
        fit_curve_bln_rms2: fit_bln,
    }
}
