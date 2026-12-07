//! BH-Radar CLI (`bh-radar`): Autonomous Broadband (`0.3-150 keV`) AstroSat Black Hole State,
//! QPO, Cross-Unit Fourier Lag Tomography, Relativistic Reflection & Pulse-Phase Cyclotron Suite.

use std::path::PathBuf;

use anyhow::Result;
use bh_core::{
    analyze_target, run_sxt_degeneracy_benchmark, run_synthetic_verification, BhRadarReport,
    TargetAnalysisRequest,
};
use clap::{Parser, Subcommand};

#[derive(Debug, Parser)]
#[command(
    name = "bh-radar",
    version,
    about = "BH-Radar: Autonomous Broadband (0.3-150 keV) AstroSat Black Hole & Compact-Object Discovery Engine"
)]
struct Cli {
    #[arg(long, global = true)]
    json: bool,

    #[command(subcommand)]
    command: Command,
}

#[derive(Debug, clap::Args)]
struct AnalyzeArgs {
    #[arg(long)]
    name: String,
    #[arg(long, default_value = "UNKNOWN")]
    obsid: String,
    #[arg(long)]
    laxpc_evn: PathBuf,
    #[arg(long, default_value = "LXP20")]
    unit: String,
    #[arg(long)]
    laxpc2_evn: Option<PathBuf>,
    #[arg(long)]
    laxpc2_rmf: Option<PathBuf>,
    #[arg(long)]
    unit2: Option<String>,
    #[arg(long)]
    laxpc_spec: PathBuf,
    #[arg(long)]
    laxpc_bkg: Option<PathBuf>,
    #[arg(long)]
    laxpc_rmf: PathBuf,
    #[arg(long)]
    czti_pha: Option<PathBuf>,
    #[arg(long)]
    czti_rsp: Option<PathBuf>,
    #[arg(long)]
    sxt_pha: Option<PathBuf>,
    #[arg(long)]
    sxt_bkg: Option<PathBuf>,
    #[arg(long)]
    sxt_rmf: Option<PathBuf>,
    #[arg(long)]
    sxt_arf: Option<PathBuf>,
    #[arg(long, default_value_t = 4.0)]
    laxpc_emin: f64,
    #[arg(long, default_value_t = 35.0)]
    laxpc_emax: f64,
    #[arg(long, default_value_t = 25.0)]
    czti_emin: f64,
    #[arg(long, default_value_t = 150.0)]
    czti_emax: f64,
    #[arg(long, default_value_t = 0.7)]
    sxt_emin: f64,
    #[arg(long, default_value_t = 7.0)]
    sxt_emax: f64,
    #[arg(long)]
    fixed_nh: Option<f64>,
    #[arg(long)]
    layer1_only: bool,
    #[arg(short, long)]
    output: Option<PathBuf>,
}

#[derive(Debug, Subcommand)]
enum Command {
    /// Analyze a single AstroSat observation (LAXPC + optional 2nd LAXPC unit + optional CZTI/SXT).
    Analyze(Box<AnalyzeArgs>),

    /// Run the 5-target (6-configuration) archival ISRO AstroSat validation catalog under --data-root.
    #[command(visible_alias = "catalog")]
    CatalogRun {
        #[arg(long, default_value = "./data")]
        data_root: PathBuf,
        #[arg(short, long)]
        output_dir: Option<PathBuf>,
    },

    /// Execute deterministic synthetic-truth verification (QPO, Fourier lag, RMF forward-folding).
    SelfTest,

    /// Run controlled tri-instrument AstroSat SXT (0.7-7 keV, ARF) + LAXPC + CZTI degeneracy benchmark.
    SxtBenchmark {
        #[arg(short, long)]
        output: Option<PathBuf>,
    },
}

fn print_report_summary(r: &BhRadarReport) {
    println!("\n===============================================================================");
    println!(
        "  BH-RADAR REPORT: {}  (ObsID {} | {:.2} s wall-clock)",
        r.target_name,
        r.obsid,
        r.elapsed_ms as f64 / 1000.0
    );
    println!("===============================================================================");
    println!(
        "  CLASSIFICATION : {}  [{:.1}% confidence]",
        r.classification.primary_class, r.classification.confidence_pct
    );
    println!("  ACCRETION STATE: {}", r.classification.accretion_state);
    println!(
        "  TELEMETRY      : {} primary ev ({} secondary) | Exp = {:.1} s | Bkg(4-20) = {:.1}%",
        r.primary_events_count,
        r.secondary_events_count
            .map(|v| v.to_string())
            .unwrap_or_else(|| "none".to_string()),
        r.exposure_s,
        r.background_regime.bkg_fraction_pct
    );
    if let Some(ul) = r.timing.total_rms_3sigma_ul_pct {
        println!(
            "  TIMING MODE    : {} ({} segs) | 0.1-16 Hz RMS < {:.2}% (3-sigma UL; raw {:.2}%, SNR {:.2}s)",
            r.timing.mode,
            r.timing.n_segments,
            ul,
            r.timing.total_rms_0p1_16hz_pct,
            r.timing.total_rms_snr
        );
    } else {
        println!(
            "  TIMING MODE    : {} ({} segs) | 0.1-16 Hz RMS = {:.2} +/- {:.2}% (SNR {:.1}s)",
            r.timing.mode,
            r.timing.n_segments,
            r.timing.total_rms_0p1_16hz_pct,
            r.timing.total_rms_err_pct,
            r.timing.total_rms_snr
        );
    }
    if let Some(hf) = r.timing.cospectrum_hf_residual {
        println!(
            "  COSPECTRUM QA  : HF noise residual = {:+.4} (vs 2.00 Leahy) | inter-unit gamma^2 = {:.3}",
            hf,
            r.timing.cospectrum_inter_unit_coherence.unwrap_or(0.0)
        );
    }
    if r.timing.coherent_pulsation.detected {
        let c = &r.timing.coherent_pulsation;
        println!(
            "  COHERENT SPIN  : f0 = {:.5} Hz (P = {:.4} s) | Leahy = {:.1} | Q_eff = {:.0} | Z2_2 = {:.1}",
            c.freq_hz, c.period_s, c.peak_leahy, c.quality_factor_est, c.z2_2_power
        );
    }
    if let Some(ref q) = r.qpo.fundamental_qpo {
        println!(
            "  QPO DETECTED   : nu0 = {:.3} +/- {:.3} Hz | FWHM = {:.3} Hz | Q = {:.2} | RMS = {:.2}% | dChi2 = {:.0}",
            q.centroid_hz, q.centroid_err_hz, q.fwhm_hz, q.quality_factor, q.rms_pct, r.qpo.qpo_delta_chi2
        );
        if let Some(ref h2) = r.qpo.second_harmonic {
            println!(
                "    2nd Harmonic : nu = {:.3} Hz | Q = {:.2} | RMS = {:.2}%",
                h2.centroid_hz, h2.quality_factor, h2.rms_pct
            );
        }
        if let Some(ref sub) = r.qpo.sub_harmonic {
            println!(
                "    Sub-Harmonic : nu = {:.3} Hz | Q = {:.2} | RMS = {:.2}%",
                sub.centroid_hz, sub.quality_factor, sub.rms_pct
            );
        }
    }
    let s = &r.spectral_fit;
    println!(
        "  SPECTRUM ({}) : Gamma = {:.3} +/- {:.3} | N_H = {:.2}e22 | E_cut = {} | chi2/dof = {:.1}/{} ({:.2})",
        s.model_name,
        s.gamma,
        s.gamma_err,
        s.nh_1e22,
        s.e_cut_kev
            .map(|v| format!("{v:.1} keV"))
            .unwrap_or_else(|| "none".to_string()),
        s.chi2,
        s.dof,
        s.reduced_chi2
    );
    if s.joint_laxpc_czti {
        println!(
            "  JOINT 3-150keV : C_CZTI = {:.3} | F(3-30) = {:.2e} | F(30-150) = {:.2e} erg/cm^2/s",
            s.czti_cross_norm.unwrap_or(1.0),
            s.flux_3_30_cgs,
            s.flux_30_150_cgs
        );
    }
    if let Some(rf) = s.reflection_fraction {
        let dchi2_refl = r
            .non_reflection_fit
            .as_ref()
            .map(|nr| nr.chi2 - s.chi2)
            .unwrap_or(0.0);
        println!(
            "  REFLECTION     : R_refl = {:.2} +/- {:.2} (Omega/2pi) | dChi2 vs non-refl = {:+.1}",
            rf,
            s.reflection_fraction_err.unwrap_or(0.0),
            dchi2_refl
        );
    }
    if let Some(ref pps) = r.pulse_phase_spectroscopy {
        println!(
            "  PULSE-PHASE    : f0_ref = {:.6} Hz (fdot = {:+.2e} Hz/s) | Peak CRSF dChi2 = {:.1} (Bin {}, E_cyc = {:.1} keV, B ~ {:.2}e12 G)",
            pps.f0_refined_hz,
            pps.fdot_orbital_hz_per_s,
            pps.max_delta_chi2_crsf,
            pps.peak_crsf_phase_bin,
            pps.peak_crsf_e_kev,
            pps.peak_crsf_b_1e12_g
        );
        for pf in &pps.phase_fits {
            let peg = if pf.e_cyc_bound_pegged { "*" } else { " " };
            println!(
                "    Phase [{:.1}-{:.1}] {:25} | Rate={:5.1} | Gamma={:.2} | E_fold={:4.1} | E_cyc={:4.1}{} tau={:.2} | dChi2={:4.1} F={:4.1} ({:.1}s) (chi2={:.1}/{})",
                pf.phase_lo,
                pf.phase_hi,
                pf.phase_label,
                pf.net_rate_3_30_cps,
                pf.gamma,
                pf.e_fold_kev,
                pf.e_cyc_kev,
                peg,
                pf.tau_cyc,
                pf.delta_chi2_crsf,
                pf.f_stat_crsf,
                pf.f_sigma_crsf,
                pf.chi2_crsf,
                pf.dof_crsf
            );
        }
    }
    for ev in &r.classification.evidence {
        println!("    * {ev}");
    }
    println!(
        "  ADVISORY       : {}",
        r.classification.operational_advisory
    );
}

fn main() -> Result<()> {
    tracing_subscriber::fmt()
        .with_env_filter(
            tracing_subscriber::EnvFilter::try_from_default_env()
                .unwrap_or_else(|_| tracing_subscriber::EnvFilter::new("warn")),
        )
        .with_writer(std::io::stderr)
        .init();

    let cli = Cli::parse();

    match cli.command {
        Command::SelfTest => {
            let rep = run_synthetic_verification();
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                println!("=== BH-Radar Synthetic-Truth Verification ===");
                println!(
                    "  QPO Centroid : true = {:.3} Hz  | recovered = {:.4} Hz  (err = {:.3}%)",
                    rep.qpo_true_hz, rep.qpo_recovered_hz, rep.qpo_err_pct
                );
                println!(
                    "  QPO Frac RMS : true = {:.2}%    | recovered = {:.2}%",
                    rep.qpo_true_rms_pct, rep.qpo_recovered_rms_pct
                );
                println!(
                    "  Fourier Lag  : true = {:+.2} ms | recovered = {:+.4} ms (err = {:.4} ms)",
                    rep.lag_true_ms, rep.lag_recovered_ms, rep.lag_err_ms
                );
                println!(
                    "  Spectral Fit : Gamma {:.2}->{:.4} | N_H {:.2}->{:.3}e22",
                    rep.spec_true_gamma,
                    rep.spec_recovered_gamma,
                    rep.spec_true_nh,
                    rep.spec_recovered_nh
                );
                println!(
                    "  STATUS       : {}",
                    if rep.all_passed { "PASS" } else { "FAIL" }
                );
            }
            if !rep.all_passed {
                anyhow::bail!("synthetic verification failed");
            }
        }

        Command::SxtBenchmark { output } => {
            let b = run_sxt_degeneracy_benchmark();
            if let Some(out) = output {
                std::fs::write(&out, serde_json::to_string_pretty(&b)?)?;
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&b)?);
            } else {
                println!("=== Tri-Instrument AstroSat SXT (0.7-7 keV) + LAXPC + CZTI Degeneracy Benchmark ===");
                println!(
                    "  TRUE MODEL    : N_H = {:.2}e22 | kT_in = {:.2} keV | Gamma = {:.2} | E_cut = {:.1} keV | R_refl = {:.2} | C_SXT = {:.2} | C_CZTI = {:.2}",
                    b.true_nh_1e22, b.true_kt_in_kev, b.true_gamma, b.true_e_cut_kev, b.true_r_refl, b.true_c_sxt, b.true_c_czti
                );
                println!(
                    "  LAXPC+CZTI    : N_H = {:.2}e22 | kT_in = {:.2} keV | Gamma = {:.3} +/- {:.3} | E_cut = {:.1} +/- {:.1} keV | chi2/dof = {:.1}/{}",
                    b.laxpc_czti_only.nh_1e22,
                    b.laxpc_czti_only.kt_in_kev.unwrap_or(0.0),
                    b.laxpc_czti_only.gamma,
                    b.laxpc_czti_only.gamma_err,
                    b.laxpc_czti_only.e_cut_kev.unwrap_or(0.0),
                    b.laxpc_czti_only.e_cut_err_kev.unwrap_or(0.0),
                    b.laxpc_czti_only.chi2,
                    b.laxpc_czti_only.dof
                );
                println!(
                    "  SXT+LXP+CZTI  : N_H = {:.2}e22 | kT_in = {:.2} keV | Gamma = {:.3} +/- {:.3} | E_cut = {:.1} +/- {:.1} keV | C_SXT = {:.3} | C_CZTI = {:.3} | chi2/dof = {:.1}/{}",
                    b.sxt_laxpc_czti.nh_1e22,
                    b.sxt_laxpc_czti.kt_in_kev.unwrap_or(0.0),
                    b.sxt_laxpc_czti.gamma,
                    b.sxt_laxpc_czti.gamma_err,
                    b.sxt_laxpc_czti.e_cut_kev.unwrap_or(0.0),
                    b.sxt_laxpc_czti.e_cut_err_kev.unwrap_or(0.0),
                    b.sxt_laxpc_czti.sxt_cross_norm.unwrap_or(1.0),
                    b.sxt_laxpc_czti.czti_cross_norm.unwrap_or(1.0),
                    b.sxt_laxpc_czti.chi2,
                    b.sxt_laxpc_czti.dof
                );
                println!(
                    "  1-SIGMA GAIN  : N_H {:.1}x tighter | kT_in {:.1}x tighter | Gamma {:.1}x tighter | E_cut {:.1}x tighter | PASS = {}",
                    b.nh_err_reduction_factor,
                    b.kt_in_err_reduction_factor,
                    b.gamma_err_reduction_factor,
                    b.e_cut_err_reduction_factor,
                    b.passed
                );
            }
        }

        Command::Analyze(args) => {
            let AnalyzeArgs {
                name,
                obsid,
                laxpc_evn,
                unit,
                laxpc2_evn,
                laxpc2_rmf,
                unit2,
                laxpc_spec,
                laxpc_bkg,
                laxpc_rmf,
                czti_pha,
                czti_rsp,
                sxt_pha,
                sxt_bkg,
                sxt_rmf,
                sxt_arf,
                laxpc_emin,
                laxpc_emax,
                czti_emin,
                czti_emax,
                sxt_emin,
                sxt_emax,
                fixed_nh,
                layer1_only,
                output,
            } = *args;
            let req = TargetAnalysisRequest {
                target_name: name,
                obsid,
                laxpc_evn,
                laxpc_unit_label: unit,
                laxpc_secondary_evn: laxpc2_evn,
                laxpc_secondary_rmf: laxpc2_rmf,
                laxpc_secondary_label: unit2,
                laxpc_spec,
                laxpc_bkg,
                laxpc_rmf,
                czti_pha,
                czti_rsp,
                sxt_pha,
                sxt_bkg,
                sxt_rmf,
                sxt_arf,
                laxpc_fit_band_kev: (laxpc_emin, laxpc_emax),
                czti_fit_band_kev: (czti_emin, czti_emax),
                sxt_fit_band_kev: (sxt_emin, sxt_emax),
                fixed_nh_1e22: fixed_nh,
                force_model: None,
                layer1_only,
            };
            let rep = analyze_target(&req)?;
            if let Some(out) = output {
                std::fs::write(&out, serde_json::to_string_pretty(&rep)?)?;
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&rep)?);
            } else {
                print_report_summary(&rep);
            }
        }

        Command::CatalogRun {
            data_root,
            output_dir,
        } => {
            let cal = data_root.join("caldb/laxpc");

            // 5 real archival ISRO AstroSat targets (6 processing configurations) reduced with astrosat-rs
            let requests = vec![
                // 1. Swift J1658.2-4242 (BHXB HIMS, Type-C QPO 1.50->1.84 Hz, Dual-Unit LXP20 x LXP10)
                TargetAnalysisRequest {
                    target_name: "Swift J1658.2-4242".to_string(),
                    obsid: "9000001910".to_string(),
                    laxpc_evn: data_root.join("swift_j1658/lxp20/lxp2level2.evn"),
                    laxpc_unit_label: "LXP20".to_string(),
                    laxpc_secondary_evn: Some(data_root.join("swift_j1658/lxp10/lxp1level2.evn")),
                    laxpc_secondary_rmf: Some(cal.join("lx10cshp01v1.1.rmf")),
                    laxpc_secondary_label: Some("LXP10".to_string()),
                    laxpc_spec: data_root.join("swift_j1658/lxp20/lxp2level2.spec"),
                    laxpc_bkg: Some(
                        data_root.join("swift_j1658/lxp20/lxp2level2back_shifted.spec"),
                    ),
                    laxpc_rmf: cal.join("lx20cshp01v1.0.rmf"),
                    czti_pha: None,
                    czti_rsp: None,
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 45.0),
                    czti_fit_band_kev: (25.0, 150.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: None,
                    force_model: None,
                    layer1_only: false,
                },
                // 2. GX 339-4 (BHXB Rising Hard State, SIMULTANEOUS LAXPC20 4-30 keV + CZTI 25-120 keV + Relativistic Reflection)
                TargetAnalysisRequest {
                    target_name: "GX 339-4".to_string(),
                    obsid: "9000004222".to_string(),
                    laxpc_evn: data_root.join("gx339_4/lxp20/lxp2level2.evn"),
                    laxpc_unit_label: "LXP20".to_string(),
                    laxpc_secondary_evn: None,
                    laxpc_secondary_rmf: None,
                    laxpc_secondary_label: None,
                    laxpc_spec: data_root.join("gx339_4/lxp20/lxp2level2.spec"),
                    laxpc_bkg: Some(data_root.join("gx339_4/lxp20/lxp2level2back_shifted.spec")),
                    laxpc_rmf: cal.join("lx20cshm05v1.0.rmf"),
                    czti_pha: Some(data_root.join("gx339_4/czti/gx339_Q0123.pha")),
                    czti_rsp: Some(data_root.join("gx339_4/czti/gx339_Q0123.rsp")),
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 30.0),
                    czti_fit_band_kev: (25.0, 120.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: Some(0.5),
                    force_model: None,
                    layer1_only: false,
                },
                // 3. Cen X-3 (Accreting Magnetized Neutron Star Pulsar, SIMULTANEOUS LXP20+LXP10 + CZTI + Pulse-Phase CRSF)
                TargetAnalysisRequest {
                    target_name: "Cen X-3".to_string(),
                    obsid: "9000000954".to_string(),
                    laxpc_evn: data_root.join("cenx3/lxp20/lxp2level2.evn"),
                    laxpc_unit_label: "LXP20".to_string(),
                    laxpc_secondary_evn: Some(data_root.join("cenx3/lxp10/lxp1level2.evn")),
                    laxpc_secondary_rmf: Some(cal.join("lx10cshm07v1.1.rmf")),
                    laxpc_secondary_label: Some("LXP10".to_string()),
                    laxpc_spec: data_root.join("cenx3/lxp20/lxp2level2.spec"),
                    laxpc_bkg: Some(data_root.join("cenx3/lxp20/lxp2level2back_shifted.spec")),
                    laxpc_rmf: cal.join("lx20cshm07v1.0.rmf"),
                    czti_pha: Some(data_root.join("cenx3/czti/cenx3_Q0123.pha")),
                    czti_rsp: Some(data_root.join("cenx3/czti/cenx3_Q0123.rsp")),
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 45.0),
                    czti_fit_band_kev: (25.0, 80.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: Some(1.5),
                    force_model: None,
                    layer1_only: false,
                },
                // 4a. Mrk 421 Standard Full-Detector (Background-Dominated -> Triggers Layer-1 Advisory!)
                TargetAnalysisRequest {
                    target_name: "Mrk 421 (Full Detector)".to_string(),
                    obsid: "9000002650".to_string(),
                    laxpc_evn: data_root.join("mrk421/full/lxp2level2.evn"),
                    laxpc_unit_label: "LXP20".to_string(),
                    laxpc_secondary_evn: None,
                    laxpc_secondary_rmf: None,
                    laxpc_secondary_label: None,
                    laxpc_spec: data_root.join("mrk421/full/lxp2level2.spec"),
                    laxpc_bkg: Some(data_root.join("mrk421/full/lxp2level2back_shifted.spec")),
                    laxpc_rmf: cal.join("lx20cshm01v1.0.rmf"),
                    czti_pha: None,
                    czti_rsp: None,
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 20.0),
                    czti_fit_band_kev: (25.0, 150.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: Some(0.02),
                    force_model: None,
                    layer1_only: false,
                },
                // 4b. Mrk 421 Layer-1 Low-Background Mode (Validates Automated Layer-1 SNR Boost!)
                TargetAnalysisRequest {
                    target_name: "Mrk 421 (Layer-1 Mode)".to_string(),
                    obsid: "9000002650".to_string(),
                    laxpc_evn: data_root.join("mrk421/layer1/lxp2level2.evn"),
                    laxpc_unit_label: "LXP20-L1".to_string(),
                    laxpc_secondary_evn: None,
                    laxpc_secondary_rmf: None,
                    laxpc_secondary_label: None,
                    laxpc_spec: data_root.join("mrk421/layer1/lxp2level2.spec"),
                    laxpc_bkg: Some(data_root.join("mrk421/layer1/lxp2level2back_shifted.spec")),
                    laxpc_rmf: cal.join("lx20cshm01L1v1.0.rmf"),
                    czti_pha: None,
                    czti_rsp: None,
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 20.0),
                    czti_fit_band_kev: (25.0, 150.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: Some(0.02),
                    force_model: None,
                    layer1_only: true,
                },
                // 5. Crab Pulsar + Nebula (Rotation-Powered Pulsar Calibration Standard, LXP10 + CZTI)
                TargetAnalysisRequest {
                    target_name: "Crab Pulsar + Nebula".to_string(),
                    obsid: "9000000252".to_string(),
                    laxpc_evn: data_root.join("crab/laxpc/level2.event.fits"),
                    laxpc_unit_label: "LXP10".to_string(),
                    laxpc_secondary_evn: Some(data_root.join("crab/laxpc/level2.event.fits")),
                    laxpc_secondary_rmf: Some(cal.join("lx20v1.0.rmf")),
                    laxpc_secondary_label: Some("LXP20".to_string()),
                    laxpc_spec: data_root.join("crab/laxpc/lxp1level2.spec"),
                    laxpc_bkg: Some(data_root.join("crab/laxpc/lxp1back_shifted.spec")),
                    laxpc_rmf: cal.join("lx10v1.1.rmf"),
                    czti_pha: Some(data_root.join("crab/czti/crab_Q0123.pha")),
                    czti_rsp: Some(data_root.join("crab/czti/crab_Q0123.rsp")),
                    sxt_pha: None,
                    sxt_bkg: None,
                    sxt_rmf: None,
                    sxt_arf: None,
                    laxpc_fit_band_kev: (4.0, 50.0),
                    czti_fit_band_kev: (30.0, 150.0),
                    sxt_fit_band_kev: (0.7, 7.0),
                    fixed_nh_1e22: Some(0.36),
                    force_model: None,
                    layer1_only: false,
                },
            ];

            if let Some(ref od) = output_dir {
                std::fs::create_dir_all(od)?;
            }

            let mut all_reports = Vec::new();
            for req in requests {
                // Skip optional CZTI if file doesn't exist in custom data_root
                let mut r_clean = req.clone();
                if let Some(ref cp) = r_clean.czti_pha {
                    if !cp.is_file() {
                        r_clean.czti_pha = None;
                        r_clean.czti_rsp = None;
                    }
                }
                let rep = analyze_target(&r_clean)?;
                if let Some(ref od) = output_dir {
                    let slug = rep
                        .target_name
                        .to_lowercase()
                        .replace([' ', '/', '.', '(', ')', '+'], "_");
                    let p = od.join(format!("{slug}.json"));
                    std::fs::write(&p, serde_json::to_string_pretty(&rep)?)?;
                }
                if !cli.json {
                    print_report_summary(&rep);
                }
                all_reports.push(rep);
            }
            if cli.json {
                println!("{}", serde_json::to_string_pretty(&all_reports)?);
            }
        }
    }

    Ok(())
}
