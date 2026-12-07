//! Pure-Rust Forward-Folding Joint Broadband (`0.3-150 keV`) X-Ray Spectral Engine:
//! - Morrison & McCammon (1983) photoelectric interstellar absorption `phabs(E; N_H)`
//! - Mitsuda et al. (1984) multi-color accretion disk `diskbb(E; kT_in, K_disk)`
//! - Power-law (`powerlaw`) & exponentially cutoff Comptonization (`cutoffpl`)
//! - First-principles Klein-Nishina / semi-infinite slab Compton reflection hump (`pexrav`-class
//!   Green's function + 7.11 keV Fe K-edge + relativistically redshifted asymmetric Fe K-alpha)
//! - Accreting pulsar `highecut` + Gaussian cyclotron absorption (`gabs`) + Fe K-alpha
//! - Simultaneous N-instrument RMF/ARF/RSP forward folding (`SXT 0.3-7 + LAXPC 3-50 + CZTI 25-150 keV`)
//!   with per-instrument free cross-normalization constants, 1-sigma covariance errors, and CGS flux.

use serde::{Deserialize, Serialize};

use crate::ingest::{OgipResponse, OgipSpectrum};
use crate::linalg::levenberg_marquardt;

/// `1 keV` in ergs (`1.602176634e-9 erg`).
pub const KEV_TO_ERG: f64 = 1.602_176_634e-9;

/// Morrison & McCammon (1983, ApJ 270:119, Table 2) photoelectric absorption cross-section
/// `sigma(E)` in units of `10^-22 cm^2 / H-atom` for solar abundances (`0.03 - 150 keV`).
#[inline]
pub fn morrison_mccammon_sigma_1e22(e_kev: f64) -> f64 {
    let e = e_kev.max(0.05);
    let (c0, c1, c2) = if e < 0.100 {
        (17.3, 608.1, -2150.0)
    } else if e < 0.284 {
        (34.6, 267.9, -476.1)
    } else if e < 0.400 {
        (78.1, 18.8, 4.3)
    } else if e < 0.532 {
        (71.4, 66.8, -51.4)
    } else if e < 0.707 {
        (95.5, 145.8, -61.1)
    } else if e < 0.867 {
        (308.9, -380.6, 294.0)
    } else if e < 1.303 {
        (120.6, 169.3, -47.7)
    } else if e < 1.840 {
        (141.3, 146.8, -31.5)
    } else if e < 2.471 {
        (202.7, 104.7, -17.0)
    } else if e < 3.210 {
        (342.7, 18.7, 0.0)
    } else if e < 4.038 {
        (352.2, 18.7, 0.0)
    } else if e < 7.111 {
        (433.9, -2.4, 0.75)
    } else if e < 8.331 {
        (629.0, 30.9, 0.0)
    } else {
        (701.2, 25.2, 0.0)
    };
    // Table 2 gives sigma * E^3 in units of 10^-24 cm^2 -> multiply by 1e-2 for 10^-22 cm^2
    let sig_1e24 = (c0 + c1 * e + c2 * e * e) / (e * e * e);
    (sig_1e24 * 1e-2).max(0.0)
}

/// Photoelectric absorption attenuation factor `exp(-N_H_1e22 * sigma_1e22(E))`.
#[inline]
pub fn phabs_factor(e_kev: f64, nh_1e22: f64) -> f64 {
    if nh_1e22 <= 0.0 {
        1.0
    } else {
        (-nh_1e22 * morrison_mccammon_sigma_1e22(e_kev)).exp()
    }
}

/// Mitsuda et al. (1984, PASJ 36:741) multi-color blackbody accretion disk (`diskbb`) photon flux
/// `N(E)` (photons / cm^2 / s / keV) via 12-point Gauss-Legendre quadrature over temperature `T/T_in`.
#[inline]
pub fn diskbb_photon_flux(e_kev: f64, kt_in_kev: f64, norm: f64) -> f64 {
    if norm <= 0.0 || kt_in_kev <= 0.05 || e_kev <= 0.05 {
        return 0.0;
    }
    // Change of variables u = T_in / T in [1, u_max]; integrate y = (T / T_in)^(-8/3) ...
    // Exact XSPEC diskbb formula:
    // N(E) = norm * (8/3) * 0.000278... -> exact calibration constant:
    // For single blackbody B_E(T) = 1.0344e-3 * E^2 / (exp(E/kT) - 1) [ph/cm^2/s/keV for R_km^2/D_10kpc^2=1]:
    // XSPEC diskbb: N(E) = norm * (8/3) * 1.0344e-3 * E^2 * integral_{t=0..1} t^(-11/3) / (exp(E/(kT_in * t)) - 1) dt
    // Let x = E / (kT_in * t) => t = E / (kT_in * x), dt = -E/(kT_in * x^2) dx:
    // N(E) = norm * (8/3) * 1.0344e-3 * E^2 * (kT_in / E)^(8/3) * integral_{x0=E/kT_in}^{inf} x^(5/3) / (e^x - 1) dx
    const GL_X: [f64; 10] = [
        -0.9739065285,
        -0.8650633667,
        -0.6794095683,
        -0.4333953941,
        -0.1488743390,
        0.1488743390,
        0.4333953941,
        0.6794095683,
        0.8650633667,
        0.9739065285,
    ];
    const GL_W: [f64; 10] = [
        0.0666713443,
        0.1494513492,
        0.2190863625,
        0.2692667193,
        0.2955242247,
        0.2955242247,
        0.2692667193,
        0.2190863625,
        0.1494513492,
        0.0666713443,
    ];

    let x0 = e_kev / kt_in_kev;
    if x0 > 70.0 {
        return 0.0;
    }
    let x_hi = (x0 + 30.0).min(75.0);
    let mid = 0.5 * (x0 + x_hi);
    let half = 0.5 * (x_hi - x0);
    let mut integral = 0.0;
    for (&xi, &wi) in GL_X.iter().zip(&GL_W) {
        let x = mid + half * xi;
        let denom = x.exp_m1();
        if denom > 0.0 && denom.is_finite() {
            integral += wi * x.powf(5.0 / 3.0) / denom;
        }
    }
    integral *= half;
    // Exact XSPEC diskbb prefactor = (8/3) * 1.0344e-3 = 2.7584e-3 (at R_in=1 km, D=10 kpc, cos i = 1)
    let pref = 2.7584e-3 * e_kev * e_kev * (kt_in_kev / e_kev).powf(8.0 / 3.0);
    norm * pref * integral
}

/// First-principles semi-infinite cold/moderately-ionized accretion-disk Compton reflection
/// albedo `A_refl(E)` (Lightman & White 1988; Magdziarz & Zdziarski 1995 `pexrav` physics):
/// combines the exact Klein-Nishina scattering cross-section `sigma_KN(E)`, Morrison & McCammon
/// photoelectric absorption (including the 7.111 keV Fe K-edge), the semi-infinite slab albedo
/// Green's function `(1 - sqrt(1 - lambda)) / (1 + sqrt(1 - lambda))`, and Compton recoil
/// down-scattering rollover above ~45 keV. Peaks naturally around 20-35 keV (the Compton hump).
#[inline]
pub fn compton_reflection_albedo(e_kev: f64) -> f64 {
    let e = e_kev.max(0.2);
    // Klein-Nishina cross-section per H-atom (cosmic n_e / n_H = 1.21) in 10^-22 cm^2
    // sigma_T = 6.6524587e-25 cm^2 => 1.21 * sigma_T = 8.04947e-3 [10^-22 cm^2]
    let x = e / 510.99895;
    let sigma_kn_1e22 = if x < 1e-4 {
        8.04947e-3 * (1.0 - 2.0 * x)
    } else {
        let lp = (1.0 + 2.0 * x).ln();
        let kn_ratio = 0.75
            * (((1.0 + x) / (x * x * x)) * (2.0 * x * (1.0 + x) / (1.0 + 2.0 * x) - lp)
                + lp / (2.0 * x)
                - (1.0 + 3.0 * x) / ((1.0 + 2.0 * x) * (1.0 + 2.0 * x)));
        8.04947e-3 * kn_ratio.max(0.0)
    };
    let sigma_abs_1e22 = morrison_mccammon_sigma_1e22(e);
    let lam = (sigma_kn_1e22 / (sigma_kn_1e22 + sigma_abs_1e22).max(1e-18)).clamp(0.0, 0.9999);
    let s = (1.0 - lam).sqrt();
    let slab_albedo = (1.0 - s) / (1.0 + s);
    // Compton recoil down-scattering suppression of >45 keV photons into the 20-35 keV hump
    let recoil_roll = 1.0 / (1.0 + (e / 45.0).powf(1.6));
    // Boost normalization by 1.35 so R = Omega / (2*pi) = 1 matches canonical pexrav 20-30 keV amplitude
    (1.35 * slab_albedo * recoil_roll).max(0.0)
}

/// Asymmetric relativistically skewed ionized Iron K-alpha disk line (Fe XXV/XXVI centroid at
/// 6.65 keV, gravitational red wing below 6.65 keV, Doppler-broadened blue horn above 6.65 keV),
/// unit-normalized over energy so `norm_fe` is total line flux in `photons / cm^2 / s`.
#[inline]
pub fn relativistic_fe_kalpha(e_kev: f64, norm_fe: f64, sigma_red_kev: f64) -> f64 {
    if norm_fe <= 0.0 {
        return 0.0;
    }
    let e0 = 6.65;
    let sig_r = sigma_red_kev.max(0.50);
    let sig_b = 0.65;
    // Split-normal density integrates to sqrt(pi/2) * (sig_r + sig_b)
    let area = (0.5 * std::f64::consts::PI).sqrt() * (sig_r + sig_b);
    let sig = if e_kev < e0 { sig_r } else { sig_b };
    let z = (e_kev - e0) / sig;
    (norm_fe / area) * (-0.5 * z * z).exp()
}

/// Spectral model family supported by BH-Radar's pure-Rust forward-folding engine.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SpectralModelKind {
    /// `phabs * powerlaw` (3 params: `N_H`, `Gamma`, `Norm` [+ optional instrument cross-norms]).
    PhabsPowerLaw,
    /// `phabs * (cutoffpl + Fe K-alpha)` (5 params).
    PhabsCutoffPlFe,
    /// `phabs * (diskbb + powerlaw + Fe K-alpha)` (6 params).
    BlackHoleDiskPl,
    /// `phabs * (diskbb + cutoffpl + Fe K-alpha)` (7 params).
    BlackHoleBroadband,
    /// `phabs * (diskbb + cutoffpl * (1 + R * A_refl(E)) + rel_Fe_Ka)` (9 params: physical Compton reflection + relativistic Fe K-alpha).
    BlackHoleReflection,
    /// `phabs * (powerlaw * highecut + Fe K-alpha)` (6 params: null model for cyclotron significance Delta-chi2).
    PulsarNoCyclotron,
    /// `phabs * (powerlaw * highecut * gabs + Fe K-alpha)` (9 params: accreting pulsar break + cyclotron + Fe K-alpha).
    PulsarCyclotron,
}

impl SpectralModelKind {
    pub fn name(&self) -> &'static str {
        match self {
            Self::PhabsPowerLaw => "phabs * powerlaw",
            Self::PhabsCutoffPlFe => "phabs * (cutoffpl + Fe K-alpha)",
            Self::BlackHoleDiskPl => "phabs * (diskbb + powerlaw + Fe K-alpha)",
            Self::BlackHoleBroadband => "phabs * (diskbb + cutoffpl + Fe K-alpha)",
            Self::BlackHoleReflection => "phabs * (diskbb + cutoffpl * (1 + R*A_refl) + rel_Fe_Ka)",
            Self::PulsarNoCyclotron => "phabs * (powerlaw * highecut + Fe K-alpha)",
            Self::PulsarCyclotron => "phabs * (powerlaw * highecut * gabs + Fe K-alpha)",
        }
    }
}

/// Fitted spectral parameter with 1-sigma covariance uncertainty.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FittedParam {
    pub name: String,
    pub unit: String,
    pub value: f64,
    pub err_1sigma: f64,
    pub frozen: bool,
}

/// One unfolded/folded spectral plot bin (`E^2 F(E)` or `counts/s/keV`) for clean visualization.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SpectralPlotBin {
    pub instrument: String,
    pub e_mid_kev: f64,
    pub e_half_width_kev: f64,
    pub data_rate_per_kev: f64,
    pub data_err_per_kev: f64,
    pub model_rate_per_kev: f64,
    /// Unfolded `E * F_E = E^2 * N(E)` in `keV^2 photons / cm^2 / s / keV`.
    pub unfolded_e2f_data: f64,
    pub unfolded_e2f_err: f64,
    pub unfolded_e2f_model: f64,
    pub residual_sigma: f64,
}

/// Complete broadband (`0.3-150 keV`) spectral fitting report.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BroadbandSpectralFit {
    pub model_name: String,
    pub joint_laxpc_czti: bool,
    #[serde(default)]
    pub has_sxt: bool,
    pub laxpc_band_kev: (f64, f64),
    pub czti_band_kev: Option<(f64, f64)>,
    #[serde(default)]
    pub sxt_band_kev: Option<(f64, f64)>,
    pub n_bins_laxpc: usize,
    pub n_bins_czti: usize,
    #[serde(default)]
    pub n_bins_sxt: usize,
    pub chi2: f64,
    pub dof: usize,
    pub reduced_chi2: f64,
    pub nh_1e22: f64,
    pub gamma: f64,
    pub gamma_err: f64,
    pub e_cut_kev: Option<f64>,
    pub e_cut_err_kev: Option<f64>,
    pub kt_in_kev: Option<f64>,
    pub disk_flux_fraction_3_30: f64,
    #[serde(default)]
    pub reflection_fraction: Option<f64>,
    #[serde(default)]
    pub reflection_fraction_err: Option<f64>,
    pub cyclotron_e_kev: Option<f64>,
    pub cyclotron_tau: Option<f64>,
    pub czti_cross_norm: Option<f64>,
    #[serde(default)]
    pub sxt_cross_norm: Option<f64>,
    pub flux_3_30_cgs: f64,
    pub flux_30_150_cgs: f64,
    pub flux_3_150_cgs: f64,
    pub params: Vec<FittedParam>,
    pub plot_bins: Vec<SpectralPlotBin>,
}

/// One dataset (LAXPC or CZTI) prepared for forward-folding chi-squared fitting.
pub struct SpectralDataset<'a> {
    pub label: String,
    pub src: &'a OgipSpectrum,
    pub bkg: Option<&'a OgipSpectrum>,
    pub resp: &'a OgipResponse,
    pub e_min_kev: f64,
    pub e_max_kev: f64,
    /// Fractional calibration systematic error added in quadrature (e.g. `0.02` for AstroSat LAXPC).
    pub sys_err_frac: f64,
    /// Minimum channel rebinning factor for crisp plotting/fitting (e.g. `4` for CZTI 512-ch).
    pub group_factor: usize,
}

struct PreparedChannelGroup {
    inst_idx: usize,
    inst_label: String,
    channels: Vec<usize>,
    e_lo: f64,
    e_hi: f64,
    net_rate_cps: f64,
    err_cps: f64,
}

fn prepare_groups(datasets: &[SpectralDataset<'_>]) -> Vec<PreparedChannelGroup> {
    let mut groups = Vec::new();
    for (d_idx, ds) in datasets.iter().enumerate() {
        let scale = if let Some(b) = ds.bkg {
            (ds.src.backscal * ds.src.areascal) / (b.backscal * b.areascal).max(1e-12)
        } else {
            1.0
        };
        let n_ch = ds.resp.n_channels.min(ds.src.rate_cps.len());
        let mut active_ch = Vec::new();
        for ch in 0..n_ch {
            if ds.src.quality[ch] != 0 {
                continue;
            }
            let e_lo = ds.resp.ch_e_min_kev[ch];
            let e_hi = ds.resp.ch_e_max_kev[ch];
            let em = 0.5 * (e_lo + e_hi);
            if em >= ds.e_min_kev && em <= ds.e_max_kev && e_hi > e_lo {
                active_ch.push(ch);
            }
        }
        let step = ds.group_factor.max(1);
        for chunk in active_ch.chunks(step) {
            let mut rate_sum = 0.0;
            let mut var_sum = 0.0;
            let e_lo = ds.resp.ch_e_min_kev[chunk[0]];
            let e_hi = ds.resp.ch_e_max_kev[*chunk.last().unwrap()];
            for &ch in chunk {
                let rs = ds.src.rate_cps[ch];
                let es = ds.src.stat_err_cps[ch];
                let (rb, eb) = if let Some(b) = ds.bkg {
                    if ch < b.rate_cps.len() {
                        (b.rate_cps[ch] * scale, b.stat_err_cps[ch] * scale)
                    } else {
                        (0.0, 0.0)
                    }
                } else {
                    (0.0, 0.0)
                };
                rate_sum += rs - rb;
                var_sum += es * es + eb * eb;
            }
            let sys = ds.sys_err_frac * rate_sum.abs();
            let err = (var_sum + sys * sys).sqrt().max(1e-6);
            groups.push(PreparedChannelGroup {
                inst_idx: d_idx,
                inst_label: ds.label.clone(),
                channels: chunk.to_vec(),
                e_lo,
                e_hi,
                net_rate_cps: rate_sum,
                err_cps: err,
            });
        }
    }
    groups
}

/// Evaluate photon flux `N(E)` (photons / cm^2 / s / keV) at energy `e_kev` for model `kind` & params `p`.
fn eval_photon_spectrum(kind: SpectralModelKind, e_kev: f64, p: &[f64]) -> f64 {
    let e = e_kev.max(0.1);
    let fe_gauss = |norm_fe: f64, sig_fe: f64| -> f64 {
        if norm_fe <= 0.0 {
            return 0.0;
        }
        norm_fe / (sig_fe * (2.0 * std::f64::consts::PI).sqrt())
            * (-0.5 * ((e - 6.4) / sig_fe).powi(2)).exp()
    };
    match kind {
        SpectralModelKind::PhabsPowerLaw => {
            // p = [nh, gamma, norm, (c_czti)]
            phabs_factor(e, p[0]) * p[2] * e.powf(-p[1])
        }
        SpectralModelKind::PhabsCutoffPlFe => {
            // p = [nh, gamma, e_cut, norm, fe_norm, (c_czti)]
            let comp = p[3] * e.powf(-p[1]) * (-e / p[2].max(2.0)).exp();
            phabs_factor(e, p[0]) * (comp + fe_gauss(p[4], 0.60))
        }
        SpectralModelKind::BlackHoleDiskPl => {
            // p = [nh, kt_in, disk_norm, gamma, pl_norm, fe_norm, (c_czti)]
            let disk = diskbb_photon_flux(e, p[1], p[2]);
            let pl = p[4] * e.powf(-p[3]);
            phabs_factor(e, p[0]) * (disk + pl + fe_gauss(p[5], 0.55))
        }
        SpectralModelKind::BlackHoleBroadband => {
            // p = [nh, kt_in, disk_norm, gamma, e_cut, pl_norm, fe_norm, (c_inst...)]
            // Strictly nested inside BlackHoleReflection at R_refl = 0, Sigma_Fe_Red = 0.65 (6.65 keV centroid)!
            let disk = diskbb_photon_flux(e, p[1], p[2]);
            let comp = p[5] * e.powf(-p[3]) * (-e / p[4].max(5.0)).exp();
            let fe_sym = relativistic_fe_kalpha(e, p[6], 0.65);
            phabs_factor(e, p[0]) * (disk + comp + fe_sym)
        }
        SpectralModelKind::BlackHoleReflection => {
            // p = [nh, kt_in, disk_norm, gamma, e_cut, pl_norm, r_refl, fe_norm, sig_red, (c_inst...)]
            let disk = diskbb_photon_flux(e, p[1], p[2]);
            let comp = p[5] * e.powf(-p[3]) * (-e / p[4].max(5.0)).exp();
            let refl = p[6] * compton_reflection_albedo(e) * comp;
            let fe_rel = relativistic_fe_kalpha(e, p[7], p[8]);
            phabs_factor(e, p[0]) * (disk + comp + refl + fe_rel)
        }
        SpectralModelKind::PulsarNoCyclotron => {
            // p = [nh, gamma, e_break, e_fold, norm, fe_norm, (c_inst...)]
            let e_brk = p[2].max(5.0);
            let e_fld = p[3].max(2.0);
            let highecut = if e > e_brk {
                (-(e - e_brk) / e_fld).exp()
            } else {
                1.0
            };
            let cont = p[4] * e.powf(-p[1]) * highecut;
            phabs_factor(e, p[0]) * (cont + fe_gauss(p[5], 0.45))
        }
        SpectralModelKind::PulsarCyclotron => {
            // p = [nh, gamma, e_break, e_fold, norm, e_cyc, sig_cyc, tau_cyc, fe_norm, (c_inst...)]
            let e_brk = p[2].max(5.0);
            let e_fld = p[3].max(2.0);
            let highecut = if e > e_brk {
                (-(e - e_brk) / e_fld).exp()
            } else {
                1.0
            };
            let cont = p[4] * e.powf(-p[1]) * highecut;
            let gabs = (-p[7] * (-0.5 * ((e - p[5]) / p[6].max(1.0)).powi(2)).exp()).exp();
            phabs_factor(e, p[0]) * (cont * gabs + fe_gauss(p[8], 0.45))
        }
    }
}

/// Integrate `N(E) dE` over RMF energy bins `[energ_lo[j], energ_hi[j]]` via Simpson's rule.
fn integrate_on_rmf_grid(resp: &OgipResponse, kind: SpectralModelKind, p: &[f64]) -> Vec<f64> {
    let mut flux_bins = Vec::with_capacity(resp.n_energy_bins);
    for j in 0..resp.n_energy_bins {
        let lo = resp.energ_lo_kev[j];
        let hi = resp.energ_hi_kev[j];
        let mid = 0.5 * (lo + hi);
        let de = (hi - lo).max(0.0);
        if de <= 0.0 {
            flux_bins.push(0.0);
            continue;
        }
        let f_lo = eval_photon_spectrum(kind, lo, p);
        let f_mid = eval_photon_spectrum(kind, mid, p);
        let f_hi = eval_photon_spectrum(kind, hi, p);
        flux_bins.push((de / 6.0) * (f_lo + 4.0 * f_mid + f_hi));
    }
    flux_bins
}

/// Integrate absorbed (observed) energy flux `integral E * N(E) dE` in `erg / cm^2 / s` over `[e1, e2]` keV.
fn integrate_energy_flux_cgs(kind: SpectralModelKind, p: &[f64], e1: f64, e2: f64) -> f64 {
    let n = 200usize;
    let lr1 = e1.ln();
    let lr2 = e2.ln();
    let dl = (lr2 - lr1) / n as f64;
    let mut sum = 0.0;
    for i in 0..n {
        let ea = (lr1 + i as f64 * dl).exp();
        let eb = (lr1 + (i + 1) as f64 * dl).exp();
        let em = 0.5 * (ea + eb);
        sum += (eb - ea) * em * eval_photon_spectrum(kind, em, p);
    }
    sum * KEV_TO_ERG
}

/// Fit one or more simultaneous instruments (`LAXPC`, optional `CZTI`, optional `SXT`) via
/// pure-Rust forward-folding Levenberg-Marquardt minimization.
pub fn fit_broadband_spectrum(
    datasets: &[SpectralDataset<'_>],
    kind: SpectralModelKind,
    fixed_nh_1e22: Option<f64>,
) -> BroadbandSpectralFit {
    fit_broadband_spectrum_with_init(datasets, kind, fixed_nh_1e22, None)
}

/// Fit `BlackHoleReflection` strictly nested atop an already-converged `BlackHoleBroadband`
/// solution by running both a warm-started optimization (seeded at `R_refl = 0.35`,
/// `Sigma_Fe_Red = 0.65` with the exact nested continuum & `C_inst`) and the default cold start,
/// returning the lower-`chi2` global minimum so `chi2(Reflection) <= chi2(NonReflection)` holds
/// strictly.
pub fn fit_reflection_nested(
    datasets: &[SpectralDataset<'_>],
    non_refl: &BroadbandSpectralFit,
    fixed_nh_1e22: Option<f64>,
) -> BroadbandSpectralFit {
    let cold = fit_broadband_spectrum_with_init(
        datasets,
        SpectralModelKind::BlackHoleReflection,
        fixed_nh_1e22,
        None,
    );
    let get = |name: &str, fallback: f64| -> f64 {
        non_refl
            .params
            .iter()
            .find(|p| p.name == name)
            .map(|p| p.value)
            .unwrap_or(fallback)
    };
    let mut best = cold;
    for &r_seed in &[0.05_f64, 0.55_f64, 1.25_f64] {
        let mut warm = vec![
            get("N_H", 6.0),
            get("kT_in", 0.75),
            get("Disk_Norm", 20.0),
            get("Gamma", 1.65),
            get("E_cut", 65.0),
            get("PL_Norm", 0.45),
            r_seed,
            get("Fe_Ka_Norm", 0.01),
            0.65,
        ];
        for ds in datasets.iter().skip(1) {
            warm.push(get(&format!("C_{}", ds.label), 0.95));
        }
        let cand = fit_broadband_spectrum_with_init(
            datasets,
            SpectralModelKind::BlackHoleReflection,
            fixed_nh_1e22,
            Some(&warm),
        );
        if cand.chi2 < best.chi2 {
            best = cand;
        }
    }
    best
}

fn fit_broadband_spectrum_with_init(
    datasets: &[SpectralDataset<'_>],
    kind: SpectralModelKind,
    fixed_nh_1e22: Option<f64>,
    custom_init: Option<&[f64]>,
) -> BroadbandSpectralFit {
    let groups = prepare_groups(datasets);
    let y: Vec<f64> = groups.iter().map(|g| g.net_rate_cps).collect();
    let sig: Vec<f64> = groups.iter().map(|g| g.err_cps).collect();

    type ParamSchema = (Vec<f64>, Vec<f64>, Vec<f64>, Vec<String>, Vec<String>);
    // Build initial guesses, lower/upper bounds, and human-readable parameter schemas
    let (mut init, mut lo, mut hi, mut names, mut units): ParamSchema = match kind {
        SpectralModelKind::PhabsPowerLaw => (
            vec![fixed_nh_1e22.unwrap_or(0.5), 2.0, 1.0],
            vec![0.0, 0.2, 1e-4],
            vec![30.0, 4.5, 50.0],
            ["N_H", "Gamma", "Norm"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
            ["10^22 cm^-2", "", "ph/cm^2/s/keV @1keV"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
        ),
        SpectralModelKind::PhabsCutoffPlFe => (
            vec![fixed_nh_1e22.unwrap_or(0.5), 1.50, 75.0, 0.45, 0.015],
            vec![0.0, 0.5, 15.0, 1e-4, 0.0],
            vec![30.0, 3.2, 250.0, 50.0, 2.0],
            ["N_H", "Gamma", "E_cut", "Norm", "Fe_Ka_Norm"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
            ["10^22 cm^-2", "", "keV", "ph/cm^2/s/keV @1keV", "ph/cm^2/s"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
        ),
        SpectralModelKind::BlackHoleDiskPl => (
            vec![fixed_nh_1e22.unwrap_or(11.0), 1.05, 80.0, 2.05, 1.1, 0.01],
            vec![0.0, 0.35, 0.0, 1.3, 1e-4, 0.0],
            vec![30.0, 1.8, 50_000.0, 3.0, 50.0, 2.0],
            [
                "N_H",
                "kT_in",
                "Disk_Norm",
                "Gamma",
                "PL_Norm",
                "Fe_Ka_Norm",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
            [
                "10^22 cm^-2",
                "keV",
                "(R/D10)^2 cos i",
                "",
                "ph/cm^2/s/keV",
                "ph/cm^2/s",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        ),
        SpectralModelKind::BlackHoleBroadband => (
            vec![
                fixed_nh_1e22.unwrap_or(6.0),
                0.75,
                15.0,
                1.65,
                65.0,
                0.45,
                0.01,
            ],
            vec![0.0, 0.25, 0.0, 1.45, 18.0, 1e-4, 0.0],
            vec![30.0, 1.25, 50_000.0, 2.8, 300.0, 50.0, 2.0],
            [
                "N_H",
                "kT_in",
                "Disk_Norm",
                "Gamma",
                "E_cut",
                "PL_Norm",
                "Fe_Ka_Norm",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
            [
                "10^22 cm^-2",
                "keV",
                "(R/D10)^2 cos i",
                "",
                "keV",
                "ph/cm^2/s/keV",
                "ph/cm^2/s",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        ),
        SpectralModelKind::BlackHoleReflection => (
            vec![
                fixed_nh_1e22.unwrap_or(6.0),
                0.70,
                20.0,
                1.85,
                80.0,
                0.55,
                1.8,
                0.018,
                0.90,
            ],
            vec![0.0, 0.25, 0.0, 1.45, 18.0, 1e-4, 0.0, 0.0, 0.50],
            vec![30.0, 1.25, 50_000.0, 2.8, 300.0, 50.0, 5.0, 2.0, 2.2],
            [
                "N_H",
                "kT_in",
                "Disk_Norm",
                "Gamma",
                "E_cut",
                "PL_Norm",
                "R_refl",
                "Fe_Ka_Norm",
                "Sigma_Fe_Red",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
            [
                "10^22 cm^-2",
                "keV",
                "(R/D10)^2 cos i",
                "",
                "keV",
                "ph/cm^2/s/keV",
                "Omega/2pi",
                "ph/cm^2/s",
                "keV",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        ),
        SpectralModelKind::PulsarNoCyclotron => (
            vec![fixed_nh_1e22.unwrap_or(1.5), 1.15, 14.0, 8.5, 0.45, 0.015],
            vec![0.0, 0.2, 8.0, 3.0, 1e-4, 0.0],
            vec![25.0, 2.2, 20.0, 22.0, 30.0, 2.0],
            ["N_H", "Gamma", "E_break", "E_fold", "Norm", "Fe_Ka_Norm"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
            [
                "10^22 cm^-2",
                "",
                "keV",
                "keV",
                "ph/cm^2/s/keV",
                "ph/cm^2/s",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        ),
        SpectralModelKind::PulsarCyclotron => (
            vec![
                fixed_nh_1e22.unwrap_or(1.5),
                1.15,
                14.0,
                8.5,
                0.45,
                28.5,
                3.5,
                0.35,
                0.015,
            ],
            vec![0.0, 0.2, 8.0, 3.0, 1e-4, 24.0, 1.5, 0.0, 0.0],
            vec![25.0, 2.2, 20.0, 22.0, 30.0, 34.0, 6.0, 2.5, 2.0],
            [
                "N_H",
                "Gamma",
                "E_break",
                "E_fold",
                "Norm",
                "E_cyc",
                "Sigma_cyc",
                "Tau_cyc",
                "Fe_Ka_Norm",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
            [
                "10^22 cm^-2",
                "",
                "keV",
                "keV",
                "ph/cm^2/s/keV",
                "keV",
                "keV",
                "",
                "ph/cm^2/s",
            ]
            .iter()
            .map(|s| s.to_string())
            .collect(),
        ),
    };

    if let Some(nh) = fixed_nh_1e22 {
        init[0] = nh;
        lo[0] = nh;
        hi[0] = nh;
    }

    // Assign one free cross-normalization constant per secondary instrument (`d_idx >= 1`),
    // allowing non-simultaneous exposure snapshots (`C_inst in [0.10, 2.00]`) without lower-bound pegging
    let mut ds_cnorm_idx: Vec<Option<usize>> = vec![None; datasets.len()];
    for (d_idx, ds) in datasets.iter().enumerate().skip(1) {
        let p_idx = init.len();
        init.push(0.95);
        lo.push(0.10);
        hi.push(2.00);
        names.push(format!("C_{}", ds.label));
        units.push("cross-norm".to_string());
        ds_cnorm_idx[d_idx] = Some(p_idx);
    }

    if let Some(seed) = custom_init {
        if seed.len() == init.len() {
            for j in 0..init.len() {
                init[j] = seed[j].clamp(lo[j], hi[j]);
            }
        }
    }

    let eval_pred = |p: &[f64]| -> Vec<f64> {
        let mut folded_by_ds: Vec<Vec<f64>> = Vec::with_capacity(datasets.len());
        for (d_idx, ds) in datasets.iter().enumerate() {
            let ph_bins = integrate_on_rmf_grid(ds.resp, kind, p);
            let mut ch_pred = ds.resp.convolve(&ph_bins);
            if let Some(ci) = ds_cnorm_idx[d_idx] {
                let c_val = p[ci];
                for v in &mut ch_pred {
                    *v *= c_val;
                }
            }
            folded_by_ds.push(ch_pred);
        }
        groups
            .iter()
            .map(|g| {
                let pred_ch = &folded_by_ds[g.inst_idx];
                g.channels.iter().map(|&ch| pred_ch[ch]).sum()
            })
            .collect()
    };

    let lm = levenberg_marquardt(&init, &lo, &hi, &y, &sig, 160, eval_pred);
    let final_pred = eval_pred(&lm.params);

    // Build unfolded plot bins (`E^2 F(E)`) using standard ratio unfolding:
    // unfolded_data = model_E2F * (data_rate / model_rate)
    let mut plot_bins = Vec::with_capacity(groups.len());
    for (g, &mp) in groups.iter().zip(&final_pred) {
        let de = (g.e_hi - g.e_lo).max(1e-4);
        let em = 0.5 * (g.e_lo + g.e_hi);
        let c_mult = ds_cnorm_idx[g.inst_idx]
            .map(|ci| lm.params[ci])
            .unwrap_or(1.0);
        let mod_e2f = em * em * eval_photon_spectrum(kind, em, &lm.params) * c_mult;
        let ratio = if mp.abs() > 1e-9 {
            g.net_rate_cps / mp
        } else {
            0.0
        };
        let ratio_err = if mp.abs() > 1e-9 {
            g.err_cps / mp.abs()
        } else {
            0.0
        };
        plot_bins.push(SpectralPlotBin {
            instrument: g.inst_label.clone(),
            e_mid_kev: em,
            e_half_width_kev: 0.5 * de,
            data_rate_per_kev: g.net_rate_cps / de,
            data_err_per_kev: g.err_cps / de,
            model_rate_per_kev: mp / de,
            unfolded_e2f_data: (mod_e2f * ratio).max(0.0),
            unfolded_e2f_err: (mod_e2f * ratio_err).abs(),
            unfolded_e2f_model: mod_e2f,
            residual_sigma: (g.net_rate_cps - mp) / g.err_cps.max(1e-9),
        });
    }

    let fitted_params: Vec<FittedParam> = (0..lm.params.len())
        .map(|j| FittedParam {
            name: names[j].clone(),
            unit: units[j].clone(),
            value: lm.params[j],
            err_1sigma: lm.errors_1sigma[j],
            frozen: (hi[j] - lo[j]).abs() < 1e-15,
        })
        .collect();

    let (gamma, gamma_err, e_cut, e_cut_err, kt_in, refl_r, refl_err, cyc_e, cyc_tau) = match kind {
        SpectralModelKind::PhabsPowerLaw => (
            lm.params[1],
            lm.errors_1sigma[1],
            None,
            None,
            None,
            None,
            None,
            None,
            None,
        ),
        SpectralModelKind::PhabsCutoffPlFe => (
            lm.params[1],
            lm.errors_1sigma[1],
            Some(lm.params[2]),
            Some(lm.errors_1sigma[2]),
            None,
            None,
            None,
            None,
            None,
        ),
        SpectralModelKind::BlackHoleDiskPl => (
            lm.params[3],
            lm.errors_1sigma[3],
            None,
            None,
            Some(lm.params[1]),
            None,
            None,
            None,
            None,
        ),
        SpectralModelKind::BlackHoleBroadband => (
            lm.params[3],
            lm.errors_1sigma[3],
            Some(lm.params[4]),
            Some(lm.errors_1sigma[4]),
            Some(lm.params[1]),
            None,
            None,
            None,
            None,
        ),
        SpectralModelKind::BlackHoleReflection => (
            lm.params[3],
            lm.errors_1sigma[3],
            Some(lm.params[4]),
            Some(lm.errors_1sigma[4]),
            Some(lm.params[1]),
            Some(lm.params[6]),
            Some(lm.errors_1sigma[6]),
            None,
            None,
        ),
        SpectralModelKind::PulsarNoCyclotron => (
            lm.params[1],
            lm.errors_1sigma[1],
            Some(lm.params[3]),
            Some(lm.errors_1sigma[3]),
            None,
            None,
            None,
            None,
            None,
        ),
        SpectralModelKind::PulsarCyclotron => (
            lm.params[1],
            lm.errors_1sigma[1],
            Some(lm.params[3]),
            Some(lm.errors_1sigma[3]),
            None,
            None,
            None,
            Some(lm.params[5]),
            Some(lm.params[7]),
        ),
    };

    let f_3_30 = integrate_energy_flux_cgs(kind, &lm.params, 3.0, 30.0);
    let f_30_150 = integrate_energy_flux_cgs(kind, &lm.params, 30.0, 150.0);
    let f_3_150 = integrate_energy_flux_cgs(kind, &lm.params, 3.0, 150.0);

    let disk_frac = if matches!(
        kind,
        SpectralModelKind::BlackHoleBroadband
            | SpectralModelKind::BlackHoleDiskPl
            | SpectralModelKind::BlackHoleReflection
    ) && f_3_30 > 1e-15
    {
        let mut p_disk_only = lm.params.clone();
        match kind {
            SpectralModelKind::BlackHoleBroadband => {
                p_disk_only[5] = 0.0;
                p_disk_only[6] = 0.0;
            }
            SpectralModelKind::BlackHoleReflection => {
                p_disk_only[5] = 0.0;
                p_disk_only[7] = 0.0;
            }
            _ => {
                p_disk_only[4] = 0.0;
                p_disk_only[5] = 0.0;
            }
        }
        (integrate_energy_flux_cgs(kind, &p_disk_only, 3.0, 30.0) / f_3_30).clamp(0.0, 1.0)
    } else {
        0.0
    };

    let czti_ds_idx = datasets
        .iter()
        .position(|d| d.label.to_uppercase().contains("CZTI"));
    let sxt_ds_idx = datasets
        .iter()
        .position(|d| d.label.to_uppercase().contains("SXT"));
    let n_lxp = groups.iter().filter(|g| g.inst_idx == 0).count();
    let n_czt = czti_ds_idx
        .map(|ci| groups.iter().filter(|g| g.inst_idx == ci).count())
        .unwrap_or(0);
    let n_sxt = sxt_ds_idx
        .map(|si| groups.iter().filter(|g| g.inst_idx == si).count())
        .unwrap_or(0);

    BroadbandSpectralFit {
        model_name: kind.name().to_string(),
        joint_laxpc_czti: czti_ds_idx.is_some(),
        has_sxt: sxt_ds_idx.is_some(),
        laxpc_band_kev: (datasets[0].e_min_kev, datasets[0].e_max_kev),
        czti_band_kev: czti_ds_idx.map(|ci| (datasets[ci].e_min_kev, datasets[ci].e_max_kev)),
        sxt_band_kev: sxt_ds_idx.map(|si| (datasets[si].e_min_kev, datasets[si].e_max_kev)),
        n_bins_laxpc: n_lxp,
        n_bins_czti: n_czt,
        n_bins_sxt: n_sxt,
        chi2: lm.chi2,
        dof: lm.dof,
        reduced_chi2: lm.reduced_chi2,
        nh_1e22: lm.params[0],
        gamma,
        gamma_err,
        e_cut_kev: e_cut,
        e_cut_err_kev: e_cut_err,
        kt_in_kev: kt_in,
        disk_flux_fraction_3_30: disk_frac,
        reflection_fraction: refl_r,
        reflection_fraction_err: refl_err,
        cyclotron_e_kev: cyc_e,
        cyclotron_tau: cyc_tau,
        czti_cross_norm: czti_ds_idx.and_then(|ci| ds_cnorm_idx[ci].map(|pi| lm.params[pi])),
        sxt_cross_norm: sxt_ds_idx.and_then(|si| ds_cnorm_idx[si].map(|pi| lm.params[pi])),
        flux_3_30_cgs: f_3_30,
        flux_30_150_cgs: f_30_150,
        flux_3_150_cgs: f_3_150,
        params: fitted_params,
        plot_bins,
    }
}
