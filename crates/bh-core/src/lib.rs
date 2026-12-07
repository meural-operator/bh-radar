//! **BH-Radar (`bh-core`)**: Autonomous Broadband (`0.3-150 keV`) AstroSat Black Hole State,
//! QPO, Cross-Unit Fourier Lag Tomography, Relativistic Reflection, and Pulse-Phase Cyclotron
//! Spectroscopy Engine.
//!
//! Built atop the pure-Rust `astrosat-fits` FITS 4.0 / OGIP I/O engine from `astrosat-rs`.

pub mod classifier;
pub mod ingest;
pub mod lags;
pub mod linalg;
pub mod lorentzian;
pub mod phase_spec;
pub mod spectrum;
pub mod timing;

use std::path::PathBuf;
use std::time::Instant;

use anyhow::Result;
use serde::{Deserialize, Serialize};

pub use classifier::{classify_compact_object, CompactObjectClassification};
pub use ingest::{
    band_background_rate_cps, build_astrosat_sxt_benchmark_response, evaluate_background_regime,
    load_laxpc_events, load_ogip_arf, load_ogip_response, load_ogip_spectrum,
    BackgroundRegimeSummary, CalibratedEventStream, OgipArf, OgipResponse, OgipSpectrum,
};
pub use lags::{
    compute_spectral_timing_tomography, lense_thirring_freq_hz, lense_thirring_radius_rg,
    CoronaGeometryEstimate, GtiLagPoint, LagEnergyPoint, LagFreqPoint, RmsEnergyPoint,
    SpectralTimingTomography,
};
pub use lorentzian::{decompose_pds_qpo, eval_lorentzian, LorentzianComponent, QpoDecomposition};
pub use phase_spec::{
    f_test_survival_and_sigma, run_pulse_phase_spectroscopy, EnergyPulseProfile,
    PhaseBinSpectrumFit, PulsePhaseSpectroscopyReport,
};
pub use spectrum::{
    compton_reflection_albedo, diskbb_photon_flux, fit_broadband_spectrum, fit_reflection_nested,
    morrison_mccammon_sigma_1e22, phabs_factor, relativistic_fe_kalpha, BroadbandSpectralFit,
    FittedParam, SpectralDataset, SpectralModelKind, SpectralPlotBin,
};
pub use timing::{
    analyze_timing, scan_coherent_pulsation, zhang_deadtime_leahy_noise,
    zhang_deadtime_leahy_noise_subband, CoherentPulsation, GtiEvolutionPoint, RebinnedPdsBin,
    TimingConfig, TimingSummary, LAXPC_DEADTIME_SEC,
};

/// Input specification for a full single-, dual-, or tri-instrument (`SXT + LAXPC + CZTI`) analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TargetAnalysisRequest {
    pub target_name: String,
    pub obsid: String,
    /// Primary LAXPC Level-2 `.evn` file (e.g. `lxp2level2.evn`).
    pub laxpc_evn: PathBuf,
    pub laxpc_unit_label: String,
    /// Optional secondary simultaneous LAXPC `.evn` (e.g. `lxp1level2.evn`) unlocking deadtime-free cospectrum & cross-unit lags!
    pub laxpc_secondary_evn: Option<PathBuf>,
    pub laxpc_secondary_rmf: Option<PathBuf>,
    pub laxpc_secondary_label: Option<String>,
    /// Primary LAXPC OGIP `.spec`, shifted background `.spec`, and epoch `.rmf`.
    pub laxpc_spec: PathBuf,
    pub laxpc_bkg: Option<PathBuf>,
    pub laxpc_rmf: PathBuf,
    /// Optional simultaneous CZTI combined `.pha` (`Q0123.pha`) and `.rsp` (`Q0123.rsp`).
    pub czti_pha: Option<PathBuf>,
    pub czti_rsp: Option<PathBuf>,
    /// Optional simultaneous AstroSat SXT Level-2 `.pha`, background `.pha`, `.rmf`, and `.arf` (`0.3-7 keV`).
    #[serde(default)]
    pub sxt_pha: Option<PathBuf>,
    #[serde(default)]
    pub sxt_bkg: Option<PathBuf>,
    #[serde(default)]
    pub sxt_rmf: Option<PathBuf>,
    #[serde(default)]
    pub sxt_arf: Option<PathBuf>,
    /// Energy fit range for LAXPC (`(4.0, 30.0)` or `(4.0, 50.0)` keV).
    pub laxpc_fit_band_kev: (f64, f64),
    /// Energy fit range for CZTI (`(25.0, 150.0)` or `(30.0, 120.0)` keV).
    pub czti_fit_band_kev: (f64, f64),
    /// Energy fit range for SXT (`(0.7, 7.0)` keV).
    #[serde(default = "default_sxt_band")]
    pub sxt_fit_band_kev: (f64, f64),
    /// Optional fixed Galactic column density `N_H` (`10^22 cm^-2`).
    pub fixed_nh_1e22: Option<f64>,
    /// Optional explicit spectral model override (auto-selected from physics if `None`).
    pub force_model: Option<SpectralModelKind>,
    /// Force Layer-1 only event filtering for timing.
    pub layer1_only: bool,
}

fn default_sxt_band() -> (f64, f64) {
    (0.7, 7.0)
}

/// Complete end-to-end BH-Radar science report for one AstroSat observation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BhRadarReport {
    pub target_name: String,
    pub obsid: String,
    pub elapsed_ms: u64,
    pub primary_events_count: usize,
    pub secondary_events_count: Option<usize>,
    pub exposure_s: f64,
    pub background_regime: BackgroundRegimeSummary,
    pub timing: TimingSummary,
    pub qpo: QpoDecomposition,
    pub tomography: SpectralTimingTomography,
    pub spectral_fit: BroadbandSpectralFit,
    /// Secondary baseline comparison fit (`phabs * powerlaw`).
    pub baseline_pl_fit: BroadbandSpectralFit,
    /// Optional comparison broadband fit without Compton reflection (for exact reflection `Delta chi^2`).
    #[serde(default)]
    pub non_reflection_fit: Option<BroadbandSpectralFit>,
    /// Optional explicit relativistic reflection fit (stored whenever evaluated on BH targets).
    #[serde(default)]
    pub reflection_fit: Option<BroadbandSpectralFit>,
    /// Optional real-flight pulse-phase-resolved cyclotron spectroscopy (for accreting pulsars).
    #[serde(default)]
    pub pulse_phase_spectroscopy: Option<PulsePhaseSpectroscopyReport>,
    pub classification: CompactObjectClassification,
}

/// Execute complete end-to-end BH-Radar spectral-timing analysis on real AstroSat telemetry.
pub fn analyze_target(req: &TargetAnalysisRequest) -> Result<BhRadarReport> {
    let t0 = Instant::now();

    // 1. Load primary RMF, spectrum, and background
    let laxpc_resp = load_ogip_response(&req.laxpc_rmf)?;
    let laxpc_spec = load_ogip_spectrum(&req.laxpc_spec)?;
    let laxpc_bkg = match &req.laxpc_bkg {
        Some(p) => Some(load_ogip_spectrum(p)?),
        None => None,
    };
    let background_regime =
        evaluate_background_regime(&laxpc_spec, laxpc_bkg.as_ref(), &laxpc_resp);

    // 2. Load primary (and optional simultaneous secondary) LAXPC calibrated event streams
    let ebounds_mid = laxpc_resp.channel_mid_energies_kev();
    let use_l1 = req.layer1_only;
    let primary_ev =
        load_laxpc_events(&req.laxpc_evn, &ebounds_mid, &req.laxpc_unit_label, use_l1)?;
    let secondary_ev = if let (Some(ref ev2_p), Some(ref rmf2_p)) =
        (&req.laxpc_secondary_evn, &req.laxpc_secondary_rmf)
    {
        let r2 = load_ogip_response(rmf2_p)?;
        let eb2 = r2.channel_mid_energies_kev();
        let lbl = req.laxpc_secondary_label.as_deref().unwrap_or("LXP10");
        Some(load_laxpc_events(ev2_p, &eb2, lbl, use_l1)?)
    } else {
        None
    };

    // 3. Broadband deadtime-corrected Fourier timing + cross-unit cospectrum
    let bkg_3_30 = band_background_rate_cps(laxpc_bkg.as_ref(), &laxpc_resp, 3.0, 30.0);
    let timing_cfg = TimingConfig {
        e_min_kev: 3.0,
        e_max_kev: 30.0,
        dt_sec: 1.0 / 128.0,
        seg_sec: 32.0,
        log_rebin_factor: 1.045,
        deadtime_sec: LAXPC_DEADTIME_SEC,
        bkg_rate_cps: bkg_3_30,
    };
    let timing = analyze_timing(&primary_ev, secondary_ev.as_ref(), &timing_cfg);

    // 4. Automated Multi-Lorentzian QPO decomposition (prefer deadtime-free cospectrum if available!)
    let pds_for_qpo = timing
        .rebinned_cospectrum
        .as_ref()
        .unwrap_or(&timing.rebinned_pds);
    let qpo = decompose_pds_qpo(pds_for_qpo, &timing.coherent_pulsation);

    // 5. Spectral-timing corona tomography (RMS(E), Lag-Freq, Centroid-Tracked Lag-Energy)
    let qpo_f = qpo.fundamental_qpo.as_ref().map(|q| q.centroid_hz);
    let qpo_w = qpo.fundamental_qpo.as_ref().map(|q| q.fwhm_hz);
    let tomography = compute_spectral_timing_tomography(
        &primary_ev,
        secondary_ev.as_ref(),
        laxpc_bkg.as_ref(),
        &laxpc_resp,
        qpo_f,
        qpo_w,
        &timing.gti_evolution,
    );

    // 6. Pure-Rust Forward-Folding Broadband (`0.3-150 keV`) Spectral Fit (SXT + LAXPC + CZTI!)
    let czti_loaded = if let (Some(ref c_pha), Some(ref c_rsp)) = (&req.czti_pha, &req.czti_rsp) {
        Some((load_ogip_spectrum(c_pha)?, load_ogip_response(c_rsp)?))
    } else {
        None
    };

    let sxt_loaded = if let (Some(ref s_pha), Some(ref s_rmf)) = (&req.sxt_pha, &req.sxt_rmf) {
        let s_spec = load_ogip_spectrum(s_pha)?;
        let s_bkg = match &req.sxt_bkg {
            Some(p) => Some(load_ogip_spectrum(p)?),
            None => None,
        };
        let mut s_resp = load_ogip_response(s_rmf)?;
        if let Some(ref arf_p) = req.sxt_arf {
            let arf = load_ogip_arf(arf_p)?;
            s_resp.apply_arf(&arf);
        }
        Some((s_spec, s_bkg, s_resp))
    } else {
        None
    };

    let mut datasets = vec![SpectralDataset {
        label: req.laxpc_unit_label.clone(),
        src: &laxpc_spec,
        bkg: laxpc_bkg.as_ref(),
        resp: &laxpc_resp,
        e_min_kev: req.laxpc_fit_band_kev.0,
        e_max_kev: req.laxpc_fit_band_kev.1,
        sys_err_frac: 0.02,
        group_factor: 1,
    }];
    if let Some((ref c_spec, ref c_resp)) = czti_loaded {
        datasets.push(SpectralDataset {
            label: "CZTI".to_string(),
            src: c_spec,
            bkg: None, // CZTI mask-weighted `.pha` is already background-subtracted!
            resp: c_resp,
            e_min_kev: req.czti_fit_band_kev.0,
            e_max_kev: req.czti_fit_band_kev.1,
            sys_err_frac: 0.03,
            group_factor: 8,
        });
    }
    if let Some((ref s_spec, ref s_bkg, ref s_resp)) = sxt_loaded {
        datasets.push(SpectralDataset {
            label: "SXT".to_string(),
            src: s_spec,
            bkg: s_bkg.as_ref(),
            resp: s_resp,
            e_min_kev: req.sxt_fit_band_kev.0,
            e_max_kev: req.sxt_fit_band_kev.1,
            sys_err_frac: 0.03,
            group_factor: 4,
        });
    }

    let baseline_pl_fit = fit_broadband_spectrum(
        &datasets,
        SpectralModelKind::PhabsPowerLaw,
        req.fixed_nh_1e22,
    );

    // Select physically appropriate broadband model autonomously from timing & continuum phenomenology
    let chosen_model = if let Some(forced) = req.force_model {
        forced
    } else if timing.coherent_pulsation.detected && timing.coherent_pulsation.period_s > 0.2 {
        SpectralModelKind::PulsarCyclotron
    } else if background_regime.recommend_layer1
        || (timing.coherent_pulsation.detected && timing.coherent_pulsation.period_s < 0.15)
        || (timing.total_rms_is_upper_limit && baseline_pl_fit.gamma >= 2.2)
    {
        SpectralModelKind::PhabsPowerLaw
    } else {
        SpectralModelKind::BlackHoleReflection
    };

    let mut non_reflection_fit = None;
    let mut reflection_fit = None;
    let spectral_fit = if chosen_model == SpectralModelKind::PhabsPowerLaw {
        baseline_pl_fit.clone()
    } else if chosen_model == SpectralModelKind::BlackHoleReflection {
        // Strictly nested comparison: BlackHoleBroadband (R_refl = 0, sym. 6.65 keV Fe K-alpha)
        // vs warm-started BlackHoleReflection (2 extra dof: R_refl, Sigma_Fe_Red).
        // Promote reflection over standard broadband only if AIC improves decisively (Delta chi^2 > 4.0).
        let std_bh = fit_broadband_spectrum(
            &datasets,
            SpectralModelKind::BlackHoleBroadband,
            req.fixed_nh_1e22,
        );
        let refl_bh = fit_reflection_nested(&datasets, &std_bh, req.fixed_nh_1e22);
        non_reflection_fit = Some(std_bh.clone());
        reflection_fit = Some(refl_bh.clone());
        if refl_bh.chi2 + 4.0 < std_bh.chi2 && refl_bh.chi2 + 10.0 < baseline_pl_fit.chi2 {
            refl_bh
        } else if std_bh.chi2 + 10.0 < baseline_pl_fit.chi2 {
            std_bh
        } else {
            baseline_pl_fit.clone()
        }
    } else {
        let cand = fit_broadband_spectrum(&datasets, chosen_model, req.fixed_nh_1e22);
        if cand.chi2 + 10.0 < baseline_pl_fit.chi2 {
            cand
        } else {
            baseline_pl_fit.clone()
        }
    };

    // 7. Real-Flight Pulse-Phase-Resolved Cyclotron Spectroscopy for Slow Accreting Pulsars
    let pulse_phase_spectroscopy =
        if timing.coherent_pulsation.detected && timing.coherent_pulsation.period_s > 0.2 {
            Some(run_pulse_phase_spectroscopy(
                &primary_ev,
                &laxpc_spec,
                laxpc_bkg.as_ref(),
                &laxpc_resp,
                timing.coherent_pulsation.freq_hz,
                req.fixed_nh_1e22,
            ))
        } else {
            None
        };

    // 8. Autonomous Physics-Based Compact-Object & Accretion-State Classification
    let classification = classify_compact_object(
        &timing,
        &qpo,
        &tomography,
        &spectral_fit,
        &background_regime,
    );

    Ok(BhRadarReport {
        target_name: req.target_name.clone(),
        obsid: req.obsid.clone(),
        elapsed_ms: t0.elapsed().as_millis() as u64,
        primary_events_count: primary_ev.times_s.len(),
        secondary_events_count: secondary_ev.as_ref().map(|e| e.times_s.len()),
        exposure_s: primary_ev.exposure_s,
        background_regime,
        timing,
        qpo,
        tomography,
        spectral_fit,
        baseline_pl_fit,
        non_reflection_fit,
        reflection_fit,
        pulse_phase_spectroscopy,
        classification,
    })
}

/// Quantitative degeneracy-breaking benchmark comparing LAXPC+CZTI (`4-120 keV`) against
/// Tri-Instrument AstroSat SXT (`0.7-7 keV`, RMF+ARF) + LAXPC (`4-45 keV`) + CZTI (`25-120 keV`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SxtTriInstrumentBenchmark {
    pub true_nh_1e22: f64,
    pub true_kt_in_kev: f64,
    pub true_disk_norm: f64,
    pub true_gamma: f64,
    pub true_e_cut_kev: f64,
    pub true_r_refl: f64,
    pub true_c_sxt: f64,
    pub true_c_czti: f64,
    pub laxpc_czti_only: BroadbandSpectralFit,
    pub sxt_laxpc_czti: BroadbandSpectralFit,
    pub nh_err_reduction_factor: f64,
    pub kt_in_err_reduction_factor: f64,
    pub gamma_err_reduction_factor: f64,
    pub e_cut_err_reduction_factor: f64,
    pub passed: bool,
}

/// Run controlled tri-instrument (`SXT 0.7-7 + LAXPC 4-45 + CZTI 25-120 keV`) forward-folding
/// benchmark proving quantitatively that adding AstroSat SXT via OGIP ARF breaks the `>4 keV`
/// `N_H - kT_in - Gamma - E_cut` parameter degeneracy.
pub fn run_sxt_degeneracy_benchmark() -> SxtTriInstrumentBenchmark {
    let (sxt_resp, _sxt_arf) = build_astrosat_sxt_benchmark_response();

    let mk_diag = |n_ch: usize, e1: f64, e2: f64, area: f64| -> OgipResponse {
        let mut e_lo = Vec::with_capacity(n_ch);
        let mut e_hi = Vec::with_capacity(n_ch);
        let mut rows = Vec::with_capacity(n_ch);
        for j in 0..n_ch {
            let a = e1 * (e2 / e1).powf(j as f64 / n_ch as f64);
            let b = e1 * (e2 / e1).powf((j + 1) as f64 / n_ch as f64);
            e_lo.push(a);
            e_hi.push(b);
            rows.push(vec![(j, area)]);
        }
        OgipResponse {
            n_channels: n_ch,
            n_energy_bins: n_ch,
            ch_e_min_kev: e_lo.clone(),
            ch_e_max_kev: e_hi.clone(),
            energ_lo_kev: e_lo,
            energ_hi_kev: e_hi,
            first_channel_base: 0,
            rows,
        }
    };
    let lxp_resp = mk_diag(60, 3.8, 46.0, 1400.0);
    let czt_resp = mk_diag(32, 24.0, 125.0, 320.0);

    // Realistic Galactic HIMS black hole (e.g. Swift J1658 / GX 339-4 transitional state)
    let true_nh = 2.40;
    let true_kt = 0.88;
    let true_dnorm = 360.0;
    let true_gamma = 1.85;
    let true_ecut = 48.0;
    let true_plnorm = 0.85;
    let true_r = 0.65;
    let true_fe = 0.015;
    let true_sred = 1.05;
    let true_c_sxt = 0.96;
    let true_c_czti = 1.04;

    let eval_true = |e: f64| -> f64 {
        let disk = diskbb_photon_flux(e, true_kt, true_dnorm);
        let comp = true_plnorm * e.powf(-true_gamma) * (-e / true_ecut).exp();
        let refl = true_r * compton_reflection_albedo(e) * comp;
        let fe = relativistic_fe_kalpha(e, true_fe, true_sred);
        phabs_factor(e, true_nh) * (disk + comp + refl + fe)
    };

    // Deterministic pseudo-Poisson fluctuations so chi2/dof ~ 1 and realistic uncertainties emerge
    let mut seed: u64 = 0xA570_5A70_5871_2026;
    let mut next_gauss = || -> f64 {
        let mut u = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
    };

    let mut synth_from_resp =
        |resp: &OgipResponse, label: &str, exp_s: f64, c_mult: f64| -> OgipSpectrum {
            let mut ph_bins = Vec::with_capacity(resp.n_energy_bins);
            for j in 0..resp.n_energy_bins {
                let lo = resp.energ_lo_kev[j];
                let hi = resp.energ_hi_kev[j];
                let mid = 0.5 * (lo + hi);
                let de = (hi - lo).max(0.0);
                ph_bins.push((de / 6.0) * (eval_true(lo) + 4.0 * eval_true(mid) + eval_true(hi)));
            }
            let clean = resp.convolve(&ph_bins);
            let mut rate = Vec::with_capacity(resp.n_channels);
            let mut err = Vec::with_capacity(resp.n_channels);
            for &r0 in &clean {
                let r_true = (r0 * c_mult).max(0.0);
                let sig = (r_true / exp_s).sqrt().max(1.0 / exp_s);
                let r_obs = (r_true + sig * next_gauss()).max(0.0);
                rate.push(r_obs);
                err.push(sig);
            }
            OgipSpectrum {
                instrument: label.to_string(),
                object_name: "BH_TRI_BENCH".to_string(),
                exposure_s: exp_s,
                backscal: 1.0,
                areascal: 1.0,
                channels: (0..resp.n_channels as i32).collect(),
                rate_cps: rate,
                stat_err_cps: err,
                quality: vec![0; resp.n_channels],
            }
        };

    let spec_sxt = synth_from_resp(&sxt_resp, "SXT", 5000.0, true_c_sxt);
    let spec_lxp = synth_from_resp(&lxp_resp, "LXP20", 5000.0, 1.0);
    let spec_czt = synth_from_resp(&czt_resp, "CZTI", 5000.0, true_c_czti);

    let ds_two = [
        SpectralDataset {
            label: "LXP20".to_string(),
            src: &spec_lxp,
            bkg: None,
            resp: &lxp_resp,
            e_min_kev: 4.0,
            e_max_kev: 45.0,
            sys_err_frac: 0.01,
            group_factor: 1,
        },
        SpectralDataset {
            label: "CZTI".to_string(),
            src: &spec_czt,
            bkg: None,
            resp: &czt_resp,
            e_min_kev: 25.0,
            e_max_kev: 120.0,
            sys_err_frac: 0.015,
            group_factor: 1,
        },
    ];
    let ds_three = [
        SpectralDataset {
            label: "LXP20".to_string(),
            src: &spec_lxp,
            bkg: None,
            resp: &lxp_resp,
            e_min_kev: 4.0,
            e_max_kev: 45.0,
            sys_err_frac: 0.01,
            group_factor: 1,
        },
        SpectralDataset {
            label: "CZTI".to_string(),
            src: &spec_czt,
            bkg: None,
            resp: &czt_resp,
            e_min_kev: 25.0,
            e_max_kev: 120.0,
            sys_err_frac: 0.015,
            group_factor: 1,
        },
        SpectralDataset {
            label: "SXT".to_string(),
            src: &spec_sxt,
            bkg: None,
            resp: &sxt_resp,
            e_min_kev: 0.7,
            e_max_kev: 7.0,
            sys_err_frac: 0.015,
            group_factor: 2,
        },
    ];

    let fit_two = fit_broadband_spectrum(&ds_two, SpectralModelKind::BlackHoleReflection, None);
    let fit_three = fit_broadband_spectrum(&ds_three, SpectralModelKind::BlackHoleReflection, None);

    let err_of = |fit: &BroadbandSpectralFit, name: &str| -> f64 {
        fit.params
            .iter()
            .find(|p| p.name == name)
            .map(|p| p.err_1sigma)
            .unwrap_or(1.0)
    };

    let nh_red = err_of(&fit_two, "N_H") / err_of(&fit_three, "N_H").max(1e-6);
    let kt_red = err_of(&fit_two, "kT_in") / err_of(&fit_three, "kT_in").max(1e-6);
    let gm_red = err_of(&fit_two, "Gamma") / err_of(&fit_three, "Gamma").max(1e-6);
    let ec_red = err_of(&fit_two, "E_cut") / err_of(&fit_three, "E_cut").max(1e-6);

    let passed = (fit_three.nh_1e22 - true_nh).abs() < 0.25
        && (fit_three.kt_in_kev.unwrap_or(0.0) - true_kt).abs() < 0.08
        && (fit_three.gamma - true_gamma).abs() < 0.12
        && (fit_three.e_cut_kev.unwrap_or(0.0) - true_ecut).abs() < 8.0
        && (fit_three.sxt_cross_norm.unwrap_or(0.0) - true_c_sxt).abs() < 0.05
        && (fit_three.czti_cross_norm.unwrap_or(0.0) - true_c_czti).abs() < 0.05
        && nh_red > 5.0
        && kt_red > 2.0;

    SxtTriInstrumentBenchmark {
        true_nh_1e22: true_nh,
        true_kt_in_kev: true_kt,
        true_disk_norm: true_dnorm,
        true_gamma,
        true_e_cut_kev: true_ecut,
        true_r_refl: true_r,
        true_c_sxt,
        true_c_czti,
        laxpc_czti_only: fit_two,
        sxt_laxpc_czti: fit_three,
        nh_err_reduction_factor: nh_red,
        kt_in_err_reduction_factor: kt_red,
        gamma_err_reduction_factor: gm_red,
        e_cut_err_reduction_factor: ec_red,
        passed,
    }
}

/// Synthetic-truth verification results proving unbiased parameter recovery across
/// QPO decomposition, cross-unit millisecond Fourier lag recovery, and RMF forward-folding.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntheticVerificationReport {
    pub qpo_true_hz: f64,
    pub qpo_recovered_hz: f64,
    pub qpo_err_pct: f64,
    pub qpo_true_rms_pct: f64,
    pub qpo_recovered_rms_pct: f64,
    pub lag_true_ms: f64,
    pub lag_recovered_ms: f64,
    pub lag_err_ms: f64,
    pub spec_true_gamma: f64,
    pub spec_recovered_gamma: f64,
    pub spec_true_nh: f64,
    pub spec_recovered_nh: f64,
    pub all_passed: bool,
}

/// Run deterministic synthetic-truth end-to-end validation of the core timing, lag, and spectral math.
pub fn run_synthetic_verification() -> SyntheticVerificationReport {
    use std::f64::consts::PI;

    // 1. Synthetic QPO + BLN Lorentzian recovery test (known nu0 = 1.65 Hz, Q = 10, RMS = 12%)
    let true_nu0 = 1.65;
    let true_fwhm = 0.165;
    let true_rms = 12.0; // % -> norm = 0.12^2 = 0.0144
    let true_norm = (true_rms / 100.0_f64).powi(2);

    let mut bins = Vec::new();
    let mut f = 0.04;
    let mut rng_state: u64 = 0x5EED_CAFE_1234_5678;
    let mut next_gauss = || -> f64 {
        let mut u = || -> f64 {
            rng_state = rng_state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((rng_state >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        (-2.0 * u().ln()).sqrt() * (2.0 * PI * u()).cos()
    };

    while f < 22.0 {
        let df = f * 0.04;
        let model = eval_lorentzian(f, 0.025, 0.0, 0.6)
            + eval_lorentzian(f, 0.010, 0.0, 6.0)
            + eval_lorentzian(f, true_norm, true_nu0, true_fwhm);
        let err = (model * 0.04).max(1e-5);
        let obs = model + err * next_gauss() * 0.35;
        bins.push(RebinnedPdsBin {
            freq_hz: f,
            freq_lo_hz: f - 0.5 * df,
            freq_hi_hz: f + 0.5 * df,
            leahy_power: 2.0 + obs * 300.0,
            leahy_err: err * 300.0,
            deadtime_noise_leahy: 2.0,
            rms2_per_hz: obs,
            rms2_err: err,
            n_raw_bins: 4,
        });
        f *= 1.045;
    }

    let no_coh = CoherentPulsation {
        detected: false,
        freq_hz: 0.0,
        period_s: 0.0,
        peak_leahy: 0.0,
        z2_2_power: 0.0,
        quality_factor_est: 0.0,
        pulsed_fraction_rms_pct: 0.0,
        harmonics_detected: Vec::new(),
    };
    let qpo_res = decompose_pds_qpo(&bins, &no_coh);
    let rec_nu0 = qpo_res
        .fundamental_qpo
        .as_ref()
        .map(|q| q.centroid_hz)
        .unwrap_or(0.0);
    let rec_rms = qpo_res
        .fundamental_qpo
        .as_ref()
        .map(|q| q.rms_pct)
        .unwrap_or(0.0);

    // 2. Exact Fourier phase/time-lag sign & magnitude test (`true lag = -15.0 ms` SOFT lag!)
    //    If soft signal s(t) lags hard signal h(t) by 15 ms, then s(t) = A cos(2*pi*f*(t - 0.015)),
    //    h(t) = A cos(2*pi*f*t) => Uttley convention C = F_soft * conj(F_hard) has phase = -2*pi*f*(0.015) < 0!
    let true_lag_ms = -15.0;
    let dt = 1.0 / 128.0;
    let n = 4096usize;
    let f_sig = 1.625; // exact bin k = 52 (52 / 32.0 = 1.625 Hz)
    let tau_s = true_lag_ms * 1e-3;
    let mut lc_soft = vec![0.0; n];
    let mut lc_hard = vec![0.0; n];
    for i in 0..n {
        let t = i as f64 * dt;
        // Positive tau = hard lags soft -> h(t) = s(t - tau)
        // Negative tau = soft lags hard -> h(t) = s(t - tau) = s(t + |tau|) (hard arrives earlier!)
        lc_soft[i] = 100.0 + 30.0 * (2.0 * PI * f_sig * t).cos();
        lc_hard[i] = 100.0 + 30.0 * (2.0 * PI * f_sig * (t - tau_s)).cos();
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    let fs = timing::compute_rfft(&lc_soft, &fft);
    let fh = timing::compute_rfft(&lc_hard, &fft);
    let k_sig = (f_sig * (n as f64 * dt)).round() as usize;
    let cross = fs[k_sig] * fh[k_sig].conj();
    let rec_lag_ms = 1000.0 * cross.arg() / (2.0 * PI * f_sig);

    // 3. Synthetic forward-folding `phabs * powerlaw` recovery through a diagonal test RMF
    let n_ch = 64usize;
    let mut e_lo = Vec::with_capacity(n_ch);
    let mut e_hi = Vec::with_capacity(n_ch);
    let mut rows = Vec::with_capacity(n_ch);
    for j in 0..n_ch {
        let a = 3.0 * (50.0 / 3.0_f64).powf(j as f64 / n_ch as f64);
        let b = 3.0 * (50.0 / 3.0_f64).powf((j + 1) as f64 / n_ch as f64);
        e_lo.push(a);
        e_hi.push(b);
        rows.push(vec![(j, 1200.0)]); // 1200 cm^2 effective area diagonal response
    }
    let test_resp = OgipResponse {
        n_channels: n_ch,
        n_energy_bins: n_ch,
        ch_e_min_kev: e_lo.clone(),
        ch_e_max_kev: e_hi.clone(),
        energ_lo_kev: e_lo,
        energ_hi_kev: e_hi,
        first_channel_base: 0,
        rows,
    };
    let true_nh = 8.5;
    let true_gamma = 1.92;
    let true_norm_pl = 1.25;
    let mut synth_rate = Vec::with_capacity(n_ch);
    let mut synth_err = Vec::with_capacity(n_ch);
    for j in 0..n_ch {
        let em = 0.5 * (test_resp.energ_lo_kev[j] + test_resp.energ_hi_kev[j]);
        let de = test_resp.energ_hi_kev[j] - test_resp.energ_lo_kev[j];
        let r = 1200.0 * de * phabs_factor(em, true_nh) * true_norm_pl * em.powf(-true_gamma);
        synth_rate.push(r);
        synth_err.push((r / 5000.0).sqrt().max(1e-3));
    }
    let test_spec = OgipSpectrum {
        instrument: "SYNTH".to_string(),
        object_name: "SYNTH_BH".to_string(),
        exposure_s: 5000.0,
        backscal: 1.0,
        areascal: 1.0,
        channels: (0..n_ch as i32).collect(),
        rate_cps: synth_rate,
        stat_err_cps: synth_err,
        quality: vec![0; n_ch],
    };
    let ds = [SpectralDataset {
        label: "SYNTH".to_string(),
        src: &test_spec,
        bkg: None,
        resp: &test_resp,
        e_min_kev: 3.5,
        e_max_kev: 45.0,
        sys_err_frac: 0.0,
        group_factor: 1,
    }];
    let sfit = fit_broadband_spectrum(&ds, SpectralModelKind::PhabsPowerLaw, None);

    let qpo_err_pct = ((rec_nu0 - true_nu0).abs() / true_nu0) * 100.0;
    let lag_err_ms = (rec_lag_ms - true_lag_ms).abs();
    let all_passed = qpo_res.qpo_detected
        && qpo_err_pct < 1.5
        && (rec_rms - true_rms).abs() < 1.0
        && lag_err_ms < 0.05
        && (sfit.gamma - true_gamma).abs() < 0.02
        && (sfit.nh_1e22 - true_nh).abs() < 0.25;

    SyntheticVerificationReport {
        qpo_true_hz: true_nu0,
        qpo_recovered_hz: rec_nu0,
        qpo_err_pct,
        qpo_true_rms_pct: true_rms,
        qpo_recovered_rms_pct: rec_rms,
        lag_true_ms: true_lag_ms,
        lag_recovered_ms: rec_lag_ms,
        lag_err_ms,
        spec_true_gamma: true_gamma,
        spec_recovered_gamma: sfit.gamma,
        spec_true_nh: true_nh,
        spec_recovered_nh: sfit.nh_1e22,
        all_passed,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn synthetic_qpo_lag_and_spectral_recovery_passes() {
        let rep = run_synthetic_verification();
        assert!(rep.all_passed, "Synthetic verification failed: {rep:?}");
    }

    #[test]
    fn zhang_deadtime_reduces_leahy_noise_monotonically() {
        let n0 = zhang_deadtime_leahy_noise(1.0, 0.0, 1.0 / 128.0, LAXPC_DEADTIME_SEC);
        let n500 = zhang_deadtime_leahy_noise(1.0, 500.0, 1.0 / 128.0, LAXPC_DEADTIME_SEC);
        let n2500 = zhang_deadtime_leahy_noise(1.0, 2500.0, 1.0 / 128.0, LAXPC_DEADTIME_SEC);
        assert!((n0 - 2.0).abs() < 1e-12);
        assert!(n500 < 2.0 && n500 > 1.9);
        assert!(n2500 < n500 && n2500 > 1.5);
    }

    #[test]
    fn diskbb_and_phabs_physics_sanity() {
        // Morrison & McCammon cross-section falls steeply with energy (~E^-3)
        let s3 = morrison_mccammon_sigma_1e22(3.0);
        let s10 = morrison_mccammon_sigma_1e22(10.0);
        assert!(s3 > 10.0 * s10 && s10 > 0.0);
        // diskbb peaks around ~2-3 kT_in and drops exponentially at high E
        let d2 = diskbb_photon_flux(2.0, 1.0, 100.0);
        let d20 = diskbb_photon_flux(20.0, 1.0, 100.0);
        assert!(d2 > 1e-2 && d20 < d2 * 1e-6);
    }

    #[test]
    fn lense_thirring_radius_decreases_as_qpo_rises() {
        let r1 = lense_thirring_radius_rg(1.50, 10.0, 0.7);
        let r2 = lense_thirring_radius_rg(1.84, 10.0, 0.7);
        assert!(r1 > r2 && r1 > 10.0 && r2 > 8.0);
    }

    #[test]
    fn symmetrized_cross_unit_lag_cancels_inter_unit_clock_offset() {
        use std::f64::consts::PI;
        let dt = 1.0 / 128.0;
        let n = 4096usize;
        let f_sig = 1.625; // exact bin k = 52
        let true_astro_lag_s = 0.0085; // +8.5 ms hard lag
        let clock_offset_u2_s = 0.0022; // +2.2 ms instrumental clock skew on Unit 2
        let mut s1 = vec![0.0; n];
        let mut h1 = vec![0.0; n];
        let mut s2 = vec![0.0; n];
        let mut h2 = vec![0.0; n];
        for i in 0..n {
            let t = i as f64 * dt;
            s1[i] = 100.0 + 30.0 * (2.0 * PI * f_sig * t).cos();
            h1[i] = 100.0 + 30.0 * (2.0 * PI * f_sig * (t - true_astro_lag_s)).cos();
            s2[i] = 100.0 + 30.0 * (2.0 * PI * f_sig * (t - clock_offset_u2_s)).cos();
            h2[i] = 100.0
                + 30.0 * (2.0 * PI * f_sig * (t - true_astro_lag_s - clock_offset_u2_s)).cos();
        }
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let fft = planner.plan_fft_forward(n);
        let fs1 = timing::compute_rfft(&s1, &fft);
        let fh1 = timing::compute_rfft(&h1, &fft);
        let fs2 = timing::compute_rfft(&s2, &fft);
        let fh2 = timing::compute_rfft(&h2, &fft);
        let k = (f_sig * (n as f64 * dt)).round() as usize;
        // One-way cross-unit (s1 * h2*) is BIASED by +2.2 ms clock skew!
        let one_way_ms = 1000.0 * (fs1[k] * fh2[k].conj()).arg() / (2.0 * PI * f_sig);
        assert!((one_way_ms - 10.7).abs() < 0.02);
        // Symmetrized cross-unit 0.5*(s1*h2* + s2*h1*) cancels clock skew IDENTICALLY!
        let sym = (fs1[k] * fh2[k].conj() + fs2[k] * fh1[k].conj()) * 0.5;
        let sym_ms = 1000.0 * sym.arg() / (2.0 * PI * f_sig);
        assert!(
            (sym_ms - 8.5).abs() < 1e-4,
            "Symmetrized lag failed to cancel clock skew: {sym_ms:.6} ms vs 8.5 ms"
        );
    }

    #[test]
    fn joint_broadband_cutoff_and_pulsar_cyclotron_recovery() {
        // Build two diagonal synthetic RMFs: soft (3-45 keV) + hard (25-140 keV)
        let mk_resp = |n_ch: usize, e1: f64, e2: f64, area: f64| -> OgipResponse {
            let mut e_lo = Vec::with_capacity(n_ch);
            let mut e_hi = Vec::with_capacity(n_ch);
            let mut rows = Vec::with_capacity(n_ch);
            for j in 0..n_ch {
                let a = e1 * (e2 / e1).powf(j as f64 / n_ch as f64);
                let b = e1 * (e2 / e1).powf((j + 1) as f64 / n_ch as f64);
                e_lo.push(a);
                e_hi.push(b);
                rows.push(vec![(j, area)]);
            }
            OgipResponse {
                n_channels: n_ch,
                n_energy_bins: n_ch,
                ch_e_min_kev: e_lo.clone(),
                ch_e_max_kev: e_hi.clone(),
                energ_lo_kev: e_lo,
                energ_hi_kev: e_hi,
                first_channel_base: 0,
                rows,
            }
        };
        let r_lxp = mk_resp(50, 3.5, 45.0, 1200.0);
        let r_czt = mk_resp(30, 25.0, 140.0, 300.0);

        // 1) Synthetic Joint BlackHoleBroadband (diskbb + cutoffpl + symmetric 6.65 keV Fe K-alpha + C_CZTI=0.92)
        let eval_bh = |e: f64| -> f64 {
            let disk = diskbb_photon_flux(e, 0.85, 40.0);
            let comp = 0.60 * e.powf(-1.60) * (-e / 65.0).exp();
            let fe = relativistic_fe_kalpha(e, 0.015, 0.65);
            phabs_factor(e, 0.5) * (disk + comp + fe)
        };
        let mk_spec =
            |resp: &OgipResponse, area: f64, scale: f64, f: &dyn Fn(f64) -> f64| -> OgipSpectrum {
                let mut rate = Vec::with_capacity(resp.n_channels);
                let mut err = Vec::with_capacity(resp.n_channels);
                for j in 0..resp.n_channels {
                    let em = 0.5 * (resp.energ_lo_kev[j] + resp.energ_hi_kev[j]);
                    let de = resp.energ_hi_kev[j] - resp.energ_lo_kev[j];
                    let r = area * scale * de * f(em);
                    rate.push(r);
                    err.push((r / 4000.0).sqrt().max(1e-4));
                }
                OgipSpectrum {
                    instrument: "SYNTH".to_string(),
                    object_name: "SYNTH".to_string(),
                    exposure_s: 4000.0,
                    backscal: 1.0,
                    areascal: 1.0,
                    channels: (0..resp.n_channels as i32).collect(),
                    rate_cps: rate,
                    stat_err_cps: err,
                    quality: vec![0; resp.n_channels],
                }
            };
        let s_lxp = mk_spec(&r_lxp, 1200.0, 1.0, &eval_bh);
        let s_czt = mk_spec(&r_czt, 300.0, 0.92, &eval_bh);
        let ds_bh = [
            SpectralDataset {
                label: "LXP".to_string(),
                src: &s_lxp,
                bkg: None,
                resp: &r_lxp,
                e_min_kev: 4.0,
                e_max_kev: 40.0,
                sys_err_frac: 0.0,
                group_factor: 1,
            },
            SpectralDataset {
                label: "CZTI".to_string(),
                src: &s_czt,
                bkg: None,
                resp: &r_czt,
                e_min_kev: 28.0,
                e_max_kev: 130.0,
                sys_err_frac: 0.0,
                group_factor: 1,
            },
        ];
        let fit_bh =
            fit_broadband_spectrum(&ds_bh, SpectralModelKind::BlackHoleBroadband, Some(0.5));
        assert!(
            (fit_bh.gamma - 1.60).abs() < 0.04,
            "BH Gamma={}",
            fit_bh.gamma
        );
        assert!(
            (fit_bh.e_cut_kev.unwrap_or(0.0) - 65.0).abs() < 5.0,
            "BH E_cut={:?}",
            fit_bh.e_cut_kev
        );
        assert!(
            (fit_bh.czti_cross_norm.unwrap_or(0.0) - 0.92).abs() < 0.03,
            "BH C_CZTI={:?}",
            fit_bh.czti_cross_norm
        );

        // 2) Synthetic PulsarCyclotron recovery (E_break=14 keV, E_fold=8.5 keV, E_cyc=28.0 keV)
        let eval_psr = |e: f64| -> f64 {
            let hc = if e > 14.0 {
                (-(e - 14.0) / 8.5).exp()
            } else {
                1.0
            };
            let gabs = (-0.45 * (-0.5 * ((e - 28.0) / 3.5).powi(2)).exp()).exp();
            let fe = 0.02 / (0.45 * (2.0 * std::f64::consts::PI).sqrt())
                * (-0.5 * ((e - 6.4) / 0.45).powi(2)).exp();
            phabs_factor(e, 1.5) * (0.40 * e.powf(-1.20) * hc * gabs + fe)
        };
        let sp_lxp = mk_spec(&r_lxp, 1200.0, 1.0, &eval_psr);
        let sp_czt = mk_spec(&r_czt, 300.0, 0.90, &eval_psr);
        let ds_psr = [
            SpectralDataset {
                label: "LXP".to_string(),
                src: &sp_lxp,
                bkg: None,
                resp: &r_lxp,
                e_min_kev: 4.0,
                e_max_kev: 42.0,
                sys_err_frac: 0.0,
                group_factor: 1,
            },
            SpectralDataset {
                label: "CZTI".to_string(),
                src: &sp_czt,
                bkg: None,
                resp: &r_czt,
                e_min_kev: 28.0,
                e_max_kev: 75.0,
                sys_err_frac: 0.0,
                group_factor: 1,
            },
        ];
        let fit_psr =
            fit_broadband_spectrum(&ds_psr, SpectralModelKind::PulsarCyclotron, Some(1.5));
        assert!(
            (fit_psr.gamma - 1.20).abs() < 0.05,
            "PSR Gamma={}",
            fit_psr.gamma
        );
        assert!(
            (fit_psr.cyclotron_e_kev.unwrap_or(0.0) - 28.0).abs() < 1.5,
            "PSR E_cyc={:?}",
            fit_psr.cyclotron_e_kev
        );
    }

    #[test]
    fn compton_reflection_albedo_exhibits_fe_edge_and_hump() {
        // Fe K-edge jump at 7.111 keV reduces reflection albedo just above edge vs just below
        let a_pre = compton_reflection_albedo(7.0);
        let a_post = compton_reflection_albedo(7.3);
        let a_hump = compton_reflection_albedo(26.0);
        let a_hi = compton_reflection_albedo(120.0);
        assert!(
            a_pre > a_post,
            "Expected Fe K-edge drop: pre={a_pre} post={a_post}"
        );
        assert!(
            a_hump > 2.5 * a_post,
            "Expected 20-35 keV Compton hump: hump={a_hump} post={a_post}"
        );
        assert!(
            a_hump > a_hi,
            "Expected recoil rollover above 45 keV: hump={a_hump} hi={a_hi}"
        );
    }

    #[test]
    fn sxt_arf_application_and_tri_instrument_benchmark_break_degeneracy() {
        let (sxt_resp, sxt_arf) = build_astrosat_sxt_benchmark_response();
        assert!(sxt_arf.effective_area_cm2(1.5) > 80.0);
        assert!(sxt_arf.effective_area_cm2(6.5) < 40.0);
        assert_eq!(sxt_resp.n_channels, 120);

        let bench = run_sxt_degeneracy_benchmark();
        assert!(
            bench.passed,
            "SXT tri-instrument benchmark failed: N_H={:.3} (red={:.1}x), kT={:?} (red={:.1}x), Gamma={:.3} (red={:.1}x), E_cut={:?}, C_SXT={:?}, C_CZTI={:?}",
            bench.sxt_laxpc_czti.nh_1e22,
            bench.nh_err_reduction_factor,
            bench.sxt_laxpc_czti.kt_in_kev,
            bench.kt_in_err_reduction_factor,
            bench.sxt_laxpc_czti.gamma,
            bench.gamma_err_reduction_factor,
            bench.sxt_laxpc_czti.e_cut_kev,
            bench.sxt_laxpc_czti.sxt_cross_norm,
            bench.sxt_laxpc_czti.czti_cross_norm
        );
    }

    #[test]
    fn ogip_arf_fits_file_loads_cleanly() {
        use astrosat_fits::{write_fits, BinTableBuilder, Hdu};

        // 1. Offline round-trip test via synthetic OGIP SPECRESP FITS (.arf)
        let (_sxt_resp, sxt_arf) = build_astrosat_sxt_benchmark_response();
        let e_lo_f32: Vec<f32> = sxt_arf.energ_lo_kev.iter().map(|&v| v as f32).collect();
        let e_hi_f32: Vec<f32> = sxt_arf.energ_hi_kev.iter().map(|&v| v as f32).collect();
        let area_f32: Vec<f32> = sxt_arf.specresp_cm2.iter().map(|&v| v as f32).collect();

        let dir = tempfile::tempdir().expect("create tempdir");
        let arf_path = dir.path().join("synthetic_sxt.arf");
        let primary = Hdu::empty_primary();
        let bt = BinTableBuilder::new("SPECRESP")
            .add_f32("ENERG_LO", Some("keV"), e_lo_f32)
            .add_f32("ENERG_HI", Some("keV"), e_hi_f32)
            .add_f32("SPECRESP", Some("cm**2"), area_f32)
            .build()
            .expect("build SPECRESP BINTABLE");
        let mut hdus = vec![primary, bt];
        write_fits(&arf_path, &mut hdus, true).expect("write synthetic OGIP ARF");

        let loaded = load_ogip_arf(&arf_path).expect("load_ogip_arf failed on synthetic OGIP ARF");
        assert_eq!(loaded.specresp_cm2.len(), sxt_arf.specresp_cm2.len());
        assert!(
            (loaded.effective_area_cm2(1.5) - sxt_arf.effective_area_cm2(1.5)).abs() < 1e-3,
            "ARF effective area mismatch at 1.5 keV"
        );

        // 2. Optional user-supplied real archival OGIP ARF test via BH_RADAR_TEST_ARF
        if let Some(raw_path) = std::env::var_os("BH_RADAR_TEST_ARF") {
            let sample = std::path::PathBuf::from(raw_path);
            if sample.is_file() {
                let arf =
                    load_ogip_arf(&sample).expect("load_ogip_arf failed on BH_RADAR_TEST_ARF");
                assert!(!arf.specresp_cm2.is_empty());
                assert!(arf.effective_area_cm2(1.5) >= 0.0);
            }
        }
    }

    #[test]
    fn subband_zhang_deadtime_thinning_matches_exact_formula() {
        let dt = 1.0 / 128.0;
        // Full-band (f = 1) vs half-band (f = 0.5) vs zero-band (f = 0)
        let p_full =
            zhang_deadtime_leahy_noise_subband(1.0, 2950.0, 2950.0, dt, LAXPC_DEADTIME_SEC);
        let p_crab =
            zhang_deadtime_leahy_noise_subband(1.0, 2950.0, 2281.6, dt, LAXPC_DEADTIME_SEC);
        let p_half =
            zhang_deadtime_leahy_noise_subband(1.0, 2950.0, 1475.0, dt, LAXPC_DEADTIME_SEC);
        let p_zero = zhang_deadtime_leahy_noise_subband(1.0, 2950.0, 0.0, dt, LAXPC_DEADTIME_SEC);
        assert!((p_zero - 2.0).abs() < 1e-12);
        // Sub-band thinning strictly raises deadtime noise toward 2.0 as f decreases
        assert!(p_full < p_crab && p_crab < p_half && p_half < 2.0);
        // Crab 3-30 keV thinned level ~ 1.633 (vs old unthinned ~ 1.492)
        assert!((p_crab - 1.633).abs() < 0.01, "p_crab={p_crab:.5}");
    }

    #[test]
    fn exact_stella_vietri_lense_thirring_inversion_matches_forward_eq() {
        for &nu in &[0.5, 1.50, 1.625, 1.84375, 5.0] {
            let r = lense_thirring_radius_rg(nu, 10.0, 0.7);
            let nu_back = lense_thirring_freq_hz(r, 10.0, 0.7);
            assert!(
                (nu_back - nu).abs() < 1e-9,
                "Exact LT inversion mismatch at nu={nu}: r={r}, nu_back={nu_back}"
            );
        }
        // Exact Kerr r(1.50 Hz, 10 Msun, a*=0.7) ~ 13.723 R_g (strictly smaller than weak-field 14.45 R_g)
        let r_1p5 = lense_thirring_radius_rg(1.50, 10.0, 0.7);
        assert!((r_1p5 - 13.7226).abs() < 0.01, "r(1.50 Hz)={r_1p5:.4}");
    }

    #[test]
    fn null_variability_white_noise_triggers_rms_upper_limit() {
        // Generate pure Poisson white-noise timestamps at Mrk 421 Layer-1 rate (~63 cps, 800 s)
        let mut seed: u64 = 0xDEAD_BEEF_9988_7766;
        let mut next_u = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        let rate = 63.0;
        let mut t = 0.0;
        let mut times = Vec::new();
        let mut energies = Vec::new();
        let mut channels = Vec::new();
        while t < 800.0 {
            t += -next_u().ln() / rate;
            if t < 800.0 {
                times.push(t);
                energies.push(8.0);
                channels.push(10);
            }
        }
        let n = times.len();
        let ev = CalibratedEventStream {
            unit_label: "LXP20-SYNTH".to_string(),
            object_name: "NULL_BLAZAR".to_string(),
            obsid: "TEST".to_string(),
            times_s: times,
            energies_kev: energies,
            channels,
            layers: vec![1; n],
            gtis: vec![(0.0, 800.0)],
            exposure_s: 800.0,
        };
        let cfg = TimingConfig {
            bkg_rate_cps: 23.0,
            ..TimingConfig::default()
        };
        let summary = analyze_timing(&ev, None, &cfg);
        assert!(
            summary.total_rms_is_upper_limit,
            "Pure Poisson noise falsely triggered variability detection: snr={:.2}, rms={:.2}%",
            summary.total_rms_snr, summary.total_rms_0p1_16hz_pct
        );
        assert!(summary.total_rms_3sigma_ul_pct.is_some());
    }

    #[test]
    fn pulse_phase_crsf_folding_and_ftest_significance_recovery() {
        // 1) Verify F-test survival probability & Gaussian sigma against exact scipy values
        let (f_val, p_val, sig) = f_test_survival_and_sigma(90.28, 3, 57.56, 57);
        assert!((f_val - 29.80).abs() < 0.05, "F={f_val}");
        assert!((p_val - 1.02e-11).abs() < 2e-12, "p_F={p_val:.3e}");
        assert!((sig - 6.80).abs() < 0.05, "sigma_F={sig:.3}");

        let (f3, p3, sig3) = f_test_survival_and_sigma(31.78, 3, 146.74, 57);
        assert!((f3 - 4.115).abs() < 0.05, "F3={f3}");
        assert!((p3 - 0.0104).abs() < 0.001, "p3={p3:.4}");
        assert!((sig3 - 2.56).abs() < 0.05, "sig3={sig3:.2}");

        // 2) Verify uninflated Z_2^2 + phase-resolved CRSF recovery on synthetic pulsar stream
        let n_ch = 64usize;
        let mut e_lo = Vec::with_capacity(n_ch);
        let mut e_hi = Vec::with_capacity(n_ch);
        let mut rows = Vec::with_capacity(n_ch);
        for j in 0..n_ch {
            let a = 3.5 * (48.0 / 3.5_f64).powf(j as f64 / n_ch as f64);
            let b = 3.5 * (48.0 / 3.5_f64).powf((j + 1) as f64 / n_ch as f64);
            e_lo.push(a);
            e_hi.push(b);
            rows.push(vec![(j, 1200.0)]);
        }
        let resp = OgipResponse {
            n_channels: n_ch,
            n_energy_bins: n_ch,
            ch_e_min_kev: e_lo.clone(),
            ch_e_max_kev: e_hi.clone(),
            energ_lo_kev: e_lo,
            energ_hi_kev: e_hi,
            first_channel_base: 0,
            rows,
        };
        let eval_psr = |e: f64, tau: f64| -> f64 {
            let hc = if e > 14.5 {
                (-(e - 14.5) / 9.0).exp()
            } else {
                1.0
            };
            let gabs = (-tau * (-0.5 * ((e - 28.0) / 3.5).powi(2)).exp()).exp();
            phabs_factor(e, 1.5) * 0.40 * e.powf(-1.20) * hc * gabs
        };
        // Precompute channel CDFs for unabsorbed (tau=0) and absorbed (tau=0.45) spectra
        let build_cdf = |tau: f64| -> (Vec<f64>, Vec<f64>) {
            let mut r = Vec::with_capacity(n_ch);
            let mut cdf = Vec::with_capacity(n_ch);
            let mut acc = 0.0;
            for j in 0..n_ch {
                let em = 0.5 * (resp.ch_e_min_kev[j] + resp.ch_e_max_kev[j]);
                let de = resp.ch_e_max_kev[j] - resp.ch_e_min_kev[j];
                let val = 1200.0 * de * eval_psr(em, tau);
                r.push(val);
                acc += val;
                cdf.push(acc);
            }
            for v in &mut cdf {
                *v /= acc;
            }
            (r, cdf)
        };
        let (r0, cdf0) = build_cdf(0.0);
        let (_r1, cdf1) = build_cdf(0.55);

        let f0_true = 0.2080_f64;
        let exp_s = 1200.0_f64;
        let mut seed: u64 = 0x1234_5678_9ABC_DEF0;
        let mut next_u = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        let mut times = Vec::with_capacity(420_000);
        let mut energies = Vec::with_capacity(420_000);
        let mut channels = Vec::with_capacity(420_000);
        let mut t = 0.0;
        let max_rate = r0.iter().sum::<f64>() * 1.4;
        while t < exp_s {
            t += -next_u().ln() / max_rate;
            if t >= exp_s {
                break;
            }
            let ph = (f0_true * t).rem_euclid(1.0);
            // Smooth sinusoidal pulse peaking at ph=0.5, minimum at ph=0.0
            let mod_fac = 1.0 - 0.35 * (std::f64::consts::TAU * ph).cos();
            if next_u() * 1.4 > mod_fac {
                continue;
            }
            let use_crsf = ph >= 0.8;
            let cdf = if use_crsf { &cdf1 } else { &cdf0 };
            let u = next_u();
            let ch = cdf.partition_point(|&c| c < u).min(n_ch - 1);
            times.push(t);
            energies.push(0.5 * (resp.ch_e_min_kev[ch] + resp.ch_e_max_kev[ch]));
            channels.push(ch as u16);
        }
        let n_ev = times.len();
        let mut avg_counts = vec![0.0; n_ch];
        for &c in &channels {
            avg_counts[c as usize] += 1.0;
        }
        let avg_spec = OgipSpectrum {
            instrument: "SYNTH".to_string(),
            object_name: "SYNTH_PSR".to_string(),
            exposure_s: exp_s,
            backscal: 1.0,
            areascal: 1.0,
            channels: (0..n_ch as i32).collect(),
            rate_cps: avg_counts.iter().map(|&c| c / exp_s).collect(),
            stat_err_cps: avg_counts
                .iter()
                .map(|&c| c.max(1.0).sqrt() / exp_s)
                .collect(),
            quality: vec![0; n_ch],
        };
        let ev = CalibratedEventStream {
            unit_label: "LXP20".to_string(),
            object_name: "SYNTH_PSR".to_string(),
            obsid: "TEST".to_string(),
            times_s: times,
            energies_kev: energies,
            channels,
            layers: vec![1; n_ev],
            gtis: vec![(0.0, exp_s)],
            exposure_s: exp_s,
        };
        let rep = run_pulse_phase_spectroscopy(&ev, &avg_spec, None, &resp, 0.2078, Some(1.5));
        assert!(
            (rep.f0_refined_hz - f0_true).abs() < 2e-4,
            "Refined f0 mismatch: {} vs {}",
            rep.f0_refined_hz,
            f0_true
        );
        assert!(
            rep.max_delta_chi2_crsf > 25.0,
            "Synthetic CRSF not recovered: max_dchi2={:.1}",
            rep.max_delta_chi2_crsf
        );
        let peak_bin = &rep.phase_fits[rep.peak_crsf_phase_bin];
        assert!(
            (peak_bin.e_cyc_kev - 28.0).abs() < 2.0 && peak_bin.f_sigma_crsf > 4.0,
            "Synthetic CRSF energy/F-test failed: E={:.2}, F_sig={:.2}",
            peak_bin.e_cyc_kev,
            peak_bin.f_sigma_crsf
        );
        // Also verify unabsorbed main pulse peak has low CRSF significance
        let min_dchi2 = rep
            .phase_fits
            .iter()
            .map(|p| p.delta_chi2_crsf)
            .fold(f64::INFINITY, f64::min);
        assert!(
            min_dchi2 < 10.0,
            "Expected null bin with dChi2 < 10, got {min_dchi2:.1}"
        );
    }
}
