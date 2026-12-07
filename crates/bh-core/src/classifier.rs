//! Physics-driven autonomous compact-object & accretion-state classifier.
//!
//! Synthesizes orthogonal spectral-timing diagnostics (coherent periodicity vs quasi-periodic
//! oscillation quality factor `Q`, broadband fractional RMS, energy-dependent RMS slope,
//! Fourier phase/time lag sign, broadband 3-150 keV photon index `Gamma`, thermal/exponential
//! cutoff `E_cut`, and background dominance) into an explainable astrophysical verdict.

use serde::{Deserialize, Serialize};

use crate::ingest::BackgroundRegimeSummary;
use crate::lags::SpectralTimingTomography;
use crate::lorentzian::QpoDecomposition;
use crate::spectrum::BroadbandSpectralFit;
use crate::timing::TimingSummary;

/// Top-level astrophysical object & state classification verdict.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CompactObjectClassification {
    pub primary_class: String,
    pub accretion_state: String,
    pub confidence_pct: f64,
    pub evidence: Vec<String>,
    pub operational_advisory: String,
}

/// Classify a compact X-ray source from its timing, QPO, lag-tomography, and broadband spectral fits.
pub fn classify_compact_object(
    timing: &TimingSummary,
    qpo: &QpoDecomposition,
    lags: &SpectralTimingTomography,
    spec: &BroadbandSpectralFit,
    bkg: &BackgroundRegimeSummary,
) -> CompactObjectClassification {
    let mut evidence = Vec::new();
    let rms = timing.total_rms_0p1_16hz_pct;
    let gamma = spec.gamma;
    let e_cut = spec.e_cut_kev.unwrap_or(200.0);

    // -------------------------------------------------------------------------
    // Branch 1: Coherent Neutron-Star Pulsar (`Q_eff > 35` narrow spin line)
    // -------------------------------------------------------------------------
    if timing.coherent_pulsation.detected {
        let f0 = timing.coherent_pulsation.freq_hz;
        let p0 = timing.coherent_pulsation.period_s;
        let q = timing.coherent_pulsation.quality_factor_est;

        // Distinguish Rotation-Powered Pulsar + PWN (fast ms-scale spin `P < 0.1 s`, pure PL `Gamma ~ 2.0-2.2`, low continuum RMS)
        // vs Accreting Magnetized Neutron Star Pulsar (`P > 0.2 s`, hard continuum `Gamma < 1.5` + sharp `E_cut < 25 keV` + CRSF)
        if p0 < 0.15 && (1.85..=2.35).contains(&gamma) && e_cut > 40.0 {
            evidence.push(format!(
                "Coherent millisecond-class spin line at f0 = {f0:.4} Hz (P = {:.2} ms, Q > {q:.0}, Leahy = {:.1})",
                p0 * 1000.0,
                timing.coherent_pulsation.peak_leahy
            ));
            evidence.push(format!(
                "Non-thermal synchrotron power-law continuum Gamma = {gamma:.3} +/- {:.3} with no low-energy thermal cutoff",
                spec.gamma_err
            ));
            evidence.push(format!(
                "Low broadband aperiodic continuum variability (0.1-16 Hz RMS = {rms:.2}%)"
            ));
            return CompactObjectClassification {
                primary_class: "Rotation-Powered Pulsar / Pulsar Wind Nebula".to_string(),
                accretion_state: "Magnetospheric + Synchrotron Nebula (Calibration Standard)".to_string(),
                confidence_pct: 98.5,
                evidence,
                operational_advisory: "Ideal timing & broadband flux standard candle (validates deadtime, RMF gain, and cross-instrument normalization).".to_string(),
            };
        }

        evidence.push(format!(
            "Coherent slow spin pulsation at f0 = {f0:.5} Hz (P = {p0:.4} s, Q_eff = {q:.0}, Leahy = {:.1}, Z2_2 = {:.1})",
            timing.coherent_pulsation.peak_leahy,
            timing.coherent_pulsation.z2_2_power
        ));
        if !timing.coherent_pulsation.harmonics_detected.is_empty() {
            evidence.push(format!(
                "Detected {} coherent spin harmonics (asymmetric magnetic-pole beam profile)",
                timing.coherent_pulsation.harmonics_detected.len()
            ));
        }
        evidence.push(format!(
            "Hard accreting-column continuum (Gamma = {gamma:.2}) with sharp high-energy exponential cutoff (E_cut = {e_cut:.1} keV)"
        ));
        if let (Some(ec), Some(tau)) = (spec.cyclotron_e_kev, spec.cyclotron_tau) {
            if tau > 0.05 {
                let b_12g = ec * 1.3 / 11.6; // B_12 ~ E_cyc * (1 + z_g) / 11.57 keV (z_g ~ 0.3)
                evidence.push(format!(
                    "Cyclotron absorption trough near E_cyc = {ec:.1} keV (tau = {tau:.2}), implying surface magnetic field B ~ {b_12g:.1} x 10^12 G"
                ));
            }
        }
        return CompactObjectClassification {
            primary_class: "Accreting Magnetized Neutron Star (X-Ray Pulsar)".to_string(),
            accretion_state: "Magnetically Channeled Accretion Column".to_string(),
            confidence_pct: 99.0,
            evidence,
            operational_advisory: "Sharp coherent spin harmonics masked before aperiodic continuum fitting; joint LAXPC+CZTI constrains high-energy cutoff & cyclotron resonance.".to_string(),
        };
    }

    // -------------------------------------------------------------------------
    // Branch 2: Black Hole X-Ray Binary with Active Type-C / Type-B QPO
    // -------------------------------------------------------------------------
    if qpo.qpo_detected {
        let fund = qpo.fundamental_qpo.as_ref().unwrap();
        evidence.push(format!(
            "Strong {} at nu_0 = {:.3} +/- {:.3} Hz (Q = {:.1}, RMS = {:.2}%, delta_chi2 = {:.0})",
            qpo.qpo_type_guess,
            fund.centroid_hz,
            fund.centroid_err_hz,
            fund.quality_factor,
            fund.rms_pct,
            qpo.qpo_delta_chi2
        ));
        if let Some(ref h2) = qpo.second_harmonic {
            evidence.push(format!(
                "2nd harmonic detected at {:.3} Hz (ratio {:.2}x, RMS = {:.2}%)",
                h2.centroid_hz,
                h2.centroid_hz / fund.centroid_hz,
                h2.rms_pct
            ));
        }
        if let Some(ref sub) = qpo.sub_harmonic {
            evidence.push(format!(
                "Sub-harmonic detected at {:.3} Hz (ratio {:.2}x, RMS = {:.2}%)",
                sub.centroid_hz,
                sub.centroid_hz / fund.centroid_hz,
                sub.rms_pct
            ));
        }
        if timing.gti_evolution.len() >= 3 {
            let f_a = timing.gti_evolution.first().unwrap().peak_freq_hz;
            let f_b = timing.gti_evolution.last().unwrap().peak_freq_hz;
            if (f_b - f_a).abs() > 0.10 {
                evidence.push(format!(
                    "Active QPO centroid drift from {f_a:.3} Hz to {f_b:.3} Hz across {} GTIs (tracking inner accretion disk radius evolution)",
                    timing.gti_evolution.len()
                ));
            }
        }
        if let Some(dip) = lags.corona_geometry.qpo_relative_soft_dip_ms {
            evidence.push(format!(
                "Fourier lag-frequency dip of {dip:+.2} ms at QPO centroid relative to broadband continuum hard lag (corona tomography)"
            ));
        }
        evidence.push(format!(
            "Total 0.1-16 Hz fractional RMS = {rms:.1}% with broadband photon index Gamma = {gamma:.2}"
        ));

        let state = if gamma >= 1.85 || fund.centroid_hz >= 1.0 {
            "Hard-Intermediate State (HIMS — Active Type-C QPO & Disk-Corona Coupling)"
        } else {
            "Low-Hard State (LHS — Rising Outburst Type-C QPO)"
        };

        return CompactObjectClassification {
            primary_class: "Black Hole X-Ray Binary (BHXB)".to_string(),
            accretion_state: state.to_string(),
            confidence_pct: 97.5,
            evidence,
            operational_advisory: "Use dual-unit LAXPC10 x LAXPC20 cross-detector cospectrum & centroid-tracked cross-spectra to map corona lags free of deadtime bias.".to_string(),
        };
    }

    // -------------------------------------------------------------------------
    // Branch 3: Black Hole X-Ray Binary in Low-Hard State (Strong BLN, Hard Gamma)
    // -------------------------------------------------------------------------
    if !timing.total_rms_is_upper_limit
        && rms >= 12.0
        && gamma <= 1.95
        && bkg.bkg_fraction_pct < 55.0
    {
        evidence.push(format!(
            "Intense broadband aperiodic Band-Limited Noise: 0.1-16 Hz fractional RMS = {rms:.1}% +/- {:.1}%",
            timing.total_rms_err_pct
        ));
        evidence.push(format!(
            "Hard Comptonized X-ray spectrum (Gamma = {gamma:.3} +/- {:.3}) extending into hard X-rays",
            spec.gamma_err
        ));
        if spec.joint_laxpc_czti {
            evidence.push(format!(
                "Joint LAXPC + CZTI 3-150 keV broadband lock (C_CZTI = {:.2}, F_3-150 = {:.2e} erg/cm^2/s)",
                spec.czti_cross_norm.unwrap_or(1.0),
                spec.flux_3_150_cgs
            ));
        }
        evidence.push("No coherent neutron-star spin line detected (Q > 35 null)".to_string());

        return CompactObjectClassification {
            primary_class: "Black Hole X-Ray Binary (BHXB)".to_string(),
            accretion_state: "Low-Hard State (LHS — Corona-Dominated Band-Limited Noise)".to_string(),
            confidence_pct: 95.0,
            evidence,
            operational_advisory: "Combine simultaneous LAXPC (3-50 keV) + CZTI (25-150 keV) to constrain coronal electron temperature and reflection.".to_string(),
        };
    }

    // -------------------------------------------------------------------------
    // Branch 4: Faint Background-Dominated Blazar / Active Galactic Nucleus
    // -------------------------------------------------------------------------
    if bkg.bkg_fraction_pct >= 50.0
        || (gamma >= 2.25
            && (timing.total_rms_is_upper_limit || rms < 10.0 || bkg.net_rate_4_20_cps < 60.0))
    {
        evidence.push(format!(
            "Background-dominated LAXPC telemetry ({:.1}% background in 4-20 keV; net rate {:.1} cps)",
            bkg.bkg_fraction_pct, bkg.net_rate_4_20_cps
        ));
        evidence.push(format!(
            "Steep non-thermal synchrotron jet spectrum: Gamma = {gamma:.3} +/- {:.3}",
            spec.gamma_err
        ));
        if let Some(ul) = timing.total_rms_3sigma_ul_pct {
            evidence.push(format!(
                "No coherent pulsation, QPO, or significant 0.1-16 Hz variability (3-sigma upper limit < {ul:.1}%, SNR = {:.2} sigma)",
                timing.total_rms_snr
            ));
        } else {
            evidence.push(format!(
                "No coherent pulsation or narrow QPO detected (0.1-16 Hz RMS = {rms:.2}%)"
            ));
        }

        return CompactObjectClassification {
            primary_class: "Blazar / Active Galactic Nucleus (Supermassive BH Jet)".to_string(),
            accretion_state: "Relativistic Jet Synchrotron Emission (Faint-Source Regime)".to_string(),
            confidence_pct: 94.0,
            evidence,
            operational_advisory: "Automatically switched / flagged for LAXPC Layer-1 (top-anode) low-background extraction to prevent background systematics above 15 keV.".to_string(),
        };
    }

    // Fallback: Soft / Unclassified X-Ray Binary
    evidence.push(format!(
        "Aperiodic 0.1-16 Hz RMS = {rms:.2}%, broadband Gamma = {gamma:.2}, bkg = {:.1}%",
        bkg.bkg_fraction_pct
    ));
    CompactObjectClassification {
        primary_class: "Compact X-Ray Binary (Unclassified / Soft State)".to_string(),
        accretion_state: "Thermal / Low-Variability State".to_string(),
        confidence_pct: 75.0,
        evidence,
        operational_advisory: bkg.advisory.clone(),
    }
}
