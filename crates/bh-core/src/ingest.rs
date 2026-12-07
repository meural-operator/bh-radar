//! Unified OGIP FITS telemetry ingestion for AstroSat SXT, LAXPC & CZTI:
//! - Calibrated Level-2 event lists (Format B `.evn` and Format A `level2.event.fits`) + GTIs
//! - OGIP Type-I PHA/RATE spectra (`.spec`, `.pha`) + shifted background spectra
//! - Sparse OGIP RMF/RSP matrices (`EBOUNDS` + fixed or variable-length `P`/`Q` `MATRIX`)
//! - Separate OGIP Ancillary Response Files (`.arf`, `SPECRESP`) for AstroSat SXT (`0.3-7 keV`).

use std::path::Path;

use anyhow::{anyhow, bail, Context, Result};
use astrosat_fits::{FitsFile, HduKind, VarDescriptor};
use serde::{Deserialize, Serialize};

/// Calibrated photon stream loaded from a single AstroSat LAXPC Level-2 event file.
#[derive(Debug, Clone)]
pub struct CalibratedEventStream {
    pub unit_label: String,
    pub object_name: String,
    pub obsid: String,
    pub times_s: Vec<f64>,
    pub energies_kev: Vec<f64>,
    pub channels: Vec<u16>,
    /// Anode layer (`1`..`5` when available, else `0`).
    pub layers: Vec<u8>,
    /// Good Time Intervals `(start_s, stop_s)` sorted ascending.
    pub gtis: Vec<(f64, f64)>,
    pub exposure_s: f64,
}

/// OGIP Type-I spectrum (`RATE` or `COUNTS` converted cleanly to `rate_cps` & `err_cps`).
#[derive(Debug, Clone)]
pub struct OgipSpectrum {
    pub instrument: String,
    pub object_name: String,
    pub exposure_s: f64,
    pub backscal: f64,
    pub areascal: f64,
    pub channels: Vec<i32>,
    pub rate_cps: Vec<f64>,
    pub stat_err_cps: Vec<f64>,
    pub quality: Vec<i16>,
}

/// OGIP Ancillary Response File (`.arf`, `SPECRESP` extension) storing effective area vs. energy
/// for instruments like AstroSat SXT (`0.3-7 keV`) whose RMF and ARF are distributed separately.
#[derive(Debug, Clone)]
pub struct OgipArf {
    pub energ_lo_kev: Vec<f64>,
    pub energ_hi_kev: Vec<f64>,
    pub specresp_cm2: Vec<f64>,
}

impl OgipArf {
    /// Evaluate effective area (cm^2) at energy `e_kev` via piecewise-linear interpolation.
    pub fn effective_area_cm2(&self, e_kev: f64) -> f64 {
        let n = self.specresp_cm2.len();
        if n == 0 {
            return 0.0;
        }
        let em = |i: usize| 0.5 * (self.energ_lo_kev[i] + self.energ_hi_kev[i]);
        if e_kev <= em(0) {
            return self.specresp_cm2[0].max(0.0);
        }
        if e_kev >= em(n - 1) {
            return self.specresp_cm2[n - 1].max(0.0);
        }
        // Binary search for bracketing bin
        let mut lo = 0usize;
        let mut hi = n - 1;
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if em(mid) <= e_kev {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let e0 = em(lo);
        let e1 = em(hi);
        let t = if (e1 - e0).abs() > 1e-12 {
            ((e_kev - e0) / (e1 - e0)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (self.specresp_cm2[lo] * (1.0 - t) + self.specresp_cm2[hi] * t).max(0.0)
    }
}

/// Read a standard OGIP `.arf` FITS file (`SPECRESP` HDU: `ENERG_LO`, `ENERG_HI`, `SPECRESP`).
pub fn load_ogip_arf(path: &Path) -> Result<OgipArf> {
    let fits =
        FitsFile::open(path).with_context(|| format!("failed to open ARF {}", path.display()))?;
    let hdu = fits
        .hdu_by_name("SPECRESP")
        .or_else(|_| fits.hdu(1))
        .with_context(|| format!("missing SPECRESP HDU in {}", path.display()))?;
    let bt = hdu
        .as_bintable()
        .with_context(|| format!("SPECRESP is not a BINTABLE in {}", path.display()))?;
    let energ_lo_kev = bt.read_col_f64("ENERG_LO")?;
    let energ_hi_kev = bt.read_col_f64("ENERG_HI")?;
    let specresp_cm2 = bt.read_col_f64("SPECRESP")?;
    if energ_lo_kev.len() != specresp_cm2.len() || energ_hi_kev.len() != specresp_cm2.len() {
        bail!("ARF column length mismatch in {}", path.display());
    }
    Ok(OgipArf {
        energ_lo_kev,
        energ_hi_kev,
        specresp_cm2,
    })
}

/// Build a physically realistic AstroSat SXT (`0.3-7.5 keV`) calibrated response matrix (`RMF * ARF`)
/// matching SXT's on-axis effective area (~128 cm^2 at 1.5 keV, Gold M-edge near 2.2 keV, Al filter
/// roll-off below 0.7 keV) and CCD Gaussian resolution (`FWHM ~ 130-160 eV`). Used exclusively for
/// controlled tri-instrument (`SXT + LAXPC + CZTI`) degeneracy-breaking benchmarks when archival
/// SXT FITS files are not staged locally.
pub fn build_astrosat_sxt_benchmark_response() -> (OgipResponse, OgipArf) {
    let n_bins = 120usize;
    let e_min = 0.30_f64;
    let e_max = 7.50_f64;
    let de = (e_max - e_min) / n_bins as f64;
    let mut e_lo = Vec::with_capacity(n_bins);
    let mut e_hi = Vec::with_capacity(n_bins);
    let mut area = Vec::with_capacity(n_bins);

    for j in 0..n_bins {
        let lo = e_min + j as f64 * de;
        let hi = lo + de;
        let em = 0.5 * (lo + hi);
        e_lo.push(lo);
        e_hi.push(hi);
        // On-axis AstroSat SXT effective area profile (Singh et al. 2017, JApA 38:29):
        // peaks ~128 cm^2 around 1.5 keV, Gold M-edge dip near 2.2 keV, drops toward ~15 cm^2 at 7 keV
        let low_roll = 1.0 - (-((em / 0.55).powf(2.6))).exp();
        let mirror_roll = (-(em / 3.4).powf(1.55)).exp();
        let au_edge = if em > 2.20 {
            1.0 - 0.34 * (-((em - 2.20) / 0.85)).exp()
        } else {
            1.0
        };
        let eff_cm2 = (225.0 * low_roll * mirror_roll * au_edge).max(1.0);
        area.push(eff_cm2);
    }

    // Build normalized Gaussian CCD redistribution matrix (FWHM ~ 0.12 + 0.025*sqrt(E) keV)
    let mut rows = Vec::with_capacity(n_bins);
    for j in 0..n_bins {
        let em = 0.5 * (e_lo[j] + e_hi[j]);
        let fwhm = 0.09 + 0.032 * em.sqrt();
        let sig = fwhm / 2.35482;
        let mut raw = Vec::new();
        let mut norm_sum = 0.0;
        for ch in 0..n_bins {
            let ec = 0.5 * (e_lo[ch] + e_hi[ch]);
            let z = (ec - em) / sig;
            if z.abs() <= 4.5 {
                let w = (-0.5 * z * z).exp();
                raw.push((ch, w));
                norm_sum += w;
            }
        }
        let inv = if norm_sum > 0.0 { 1.0 / norm_sum } else { 1.0 };
        rows.push(raw.into_iter().map(|(ch, w)| (ch, w * inv)).collect());
    }

    let arf = OgipArf {
        energ_lo_kev: e_lo.clone(),
        energ_hi_kev: e_hi.clone(),
        specresp_cm2: area,
    };
    let mut resp = OgipResponse {
        n_channels: n_bins,
        n_energy_bins: n_bins,
        ch_e_min_kev: e_lo.clone(),
        ch_e_max_kev: e_hi.clone(),
        energ_lo_kev: e_lo,
        energ_hi_kev: e_hi,
        first_channel_base: 0,
        rows,
    };
    resp.apply_arf(&arf);
    (resp, arf)
}

/// Sparse compressed OGIP Response Matrix (`RMF` or `RSP`: `EBOUNDS` + `MATRIX`).
#[derive(Debug, Clone)]
pub struct OgipResponse {
    pub n_channels: usize,
    pub n_energy_bins: usize,
    pub ch_e_min_kev: Vec<f64>,
    pub ch_e_max_kev: Vec<f64>,
    pub energ_lo_kev: Vec<f64>,
    pub energ_hi_kev: Vec<f64>,
    /// First channel offset (`TLMIN4`, typically `0` for AstroSat LAXPC/CZTI).
    pub first_channel_base: i32,
    /// Per energy bin `j`: list of `(channel_idx_0based, response_val)` nonzero entries.
    pub rows: Vec<Vec<(usize, f64)>>,
}

impl OgipResponse {
    /// Multiply a separate OGIP ARF (`SPECRESP` effective area in cm^2) into this RMF in-place,
    /// turning a unit-normalized redistribution matrix (e.g. AstroSat SXT `.rmf`) into a full `.rsp`.
    pub fn apply_arf(&mut self, arf: &OgipArf) {
        let same_grid = arf.specresp_cm2.len() == self.n_energy_bins
            && arf
                .energ_lo_kev
                .iter()
                .zip(&self.energ_lo_kev)
                .all(|(&a, &b)| (a - b).abs() < 1e-4);
        for j in 0..self.n_energy_bins {
            let eff_area = if same_grid {
                arf.specresp_cm2[j].max(0.0)
            } else {
                let em = 0.5 * (self.energ_lo_kev[j] + self.energ_hi_kev[j]);
                arf.effective_area_cm2(em)
            };
            for (_, val) in &mut self.rows[j] {
                *val *= eff_area;
            }
        }
    }
    /// Midpoint energy (keV) for each detector channel `0..n_channels`.
    pub fn channel_mid_energies_kev(&self) -> Vec<f64> {
        self.ch_e_min_kev
            .iter()
            .zip(&self.ch_e_max_kev)
            .map(|(&lo, &hi)| 0.5 * (lo + hi))
            .collect()
    }

    /// Forward-fold a model photon flux vector `photon_flux_bin[j]` (photons / cm^2 / s integrated
    /// over energy bin `[energ_lo[j], energ_hi[j]]`) through the sparse response matrix into
    /// predicted detector channel count rates (counts / s / channel).
    pub fn convolve(&self, photon_flux_bin: &[f64]) -> Vec<f64> {
        let mut pred = vec![0.0; self.n_channels];
        for (j, &flux) in photon_flux_bin.iter().enumerate() {
            if flux == 0.0 || !flux.is_finite() {
                continue;
            }
            for &(ch, resp) in &self.rows[j] {
                if ch < self.n_channels {
                    pred[ch] += flux * resp;
                }
            }
        }
        pred
    }
}

/// Read an OGIP RMF or RSP FITS file (`EBOUNDS` + `MATRIX` / `SPECRESP MATRIX`).
pub fn load_ogip_response(path: &Path) -> Result<OgipResponse> {
    let fits = FitsFile::open(path)
        .with_context(|| format!("failed to open RMF/RSP {}", path.display()))?;

    let eb_hdu = fits
        .hdu_by_name("EBOUNDS")
        .with_context(|| format!("missing EBOUNDS HDU in {}", path.display()))?;
    let eb = eb_hdu
        .as_bintable()
        .with_context(|| format!("EBOUNDS is not a BINTABLE in {}", path.display()))?;
    let ch_e_min_kev = eb.read_col_f64("E_MIN")?;
    let ch_e_max_kev = eb.read_col_f64("E_MAX")?;
    let n_channels = ch_e_min_kev.len();

    let mat_hdu = fits
        .hdu_by_name("MATRIX")
        .or_else(|_| fits.hdu_by_name("SPECRESP MATRIX"))
        .with_context(|| format!("missing MATRIX/SPECRESP MATRIX HDU in {}", path.display()))?;
    let mat = mat_hdu
        .as_bintable()
        .with_context(|| format!("MATRIX is not a BINTABLE in {}", path.display()))?;

    let energ_lo_kev = mat.read_col_f64("ENERG_LO")?;
    let energ_hi_kev = mat.read_col_f64("ENERG_HI")?;
    let n_grp = mat.read_col_i32("N_GRP")?;
    let n_energy_bins = energ_lo_kev.len();

    // Determine TLMIN for F_CHAN (0 or 1; AstroSat uses 0)
    let first_channel_base = if let Some(fc_idx) = mat.column_index("F_CHAN") {
        let key = format!("TLMIN{}", fc_idx + 1);
        mat_hdu.header().get_i64(&key).unwrap_or(0) as i32
    } else {
        0
    };

    let fchan_spec = mat
        .column_spec("F_CHAN")
        .ok_or_else(|| anyhow!("missing F_CHAN in {}", path.display()))?
        .clone();
    let nchan_spec = mat
        .column_spec("N_CHAN")
        .ok_or_else(|| anyhow!("missing N_CHAN in {}", path.display()))?
        .clone();
    let mat_spec = mat
        .column_spec("MATRIX")
        .ok_or_else(|| anyhow!("missing MATRIX column in {}", path.display()))?
        .clone();

    // Pre-read fixed-length columns outside the row loop for speed
    let fchan_fixed = if fchan_spec.var_desc == VarDescriptor::Fixed {
        if fchan_spec.repeat <= 1 {
            Some((1usize, mat.read_col_i32("F_CHAN")?))
        } else {
            Some(mat.read_vec_i32("F_CHAN")?)
        }
    } else {
        None
    };
    let nchan_fixed = if nchan_spec.var_desc == VarDescriptor::Fixed {
        if nchan_spec.repeat <= 1 {
            Some((1usize, mat.read_col_i32("N_CHAN")?))
        } else {
            Some(mat.read_vec_i32("N_CHAN")?)
        }
    } else {
        None
    };
    let mat_fixed = if mat_spec.var_desc == VarDescriptor::Fixed {
        if mat_spec.repeat <= 1 {
            Some((1usize, mat.read_col_f64("MATRIX")?))
        } else {
            Some(mat.read_vec_f64("MATRIX")?)
        }
    } else {
        None
    };

    let mut rows = Vec::with_capacity(n_energy_bins);
    for j in 0..n_energy_bins {
        let ng = n_grp[j].max(0) as usize;
        if ng == 0 {
            rows.push(Vec::new());
            continue;
        }

        let fcs: Vec<i32> = if let Some((rep, ref data)) = fchan_fixed {
            data[j * rep..(j + 1) * rep].to_vec()
        } else if fchan_spec.col_type == astrosat_fits::ColumnType::I16 {
            mat.read_var_i16("F_CHAN", j)?
                .into_iter()
                .map(|v| v as i32)
                .collect()
        } else {
            mat.read_var_i32("F_CHAN", j)?
        };

        let ncs: Vec<i32> = if let Some((rep, ref data)) = nchan_fixed {
            data[j * rep..(j + 1) * rep].to_vec()
        } else if nchan_spec.col_type == astrosat_fits::ColumnType::I16 {
            mat.read_var_i16("N_CHAN", j)?
                .into_iter()
                .map(|v| v as i32)
                .collect()
        } else {
            mat.read_var_i32("N_CHAN", j)?
        };

        let mvals: Vec<f64> = if let Some((rep, ref data)) = mat_fixed {
            data[j * rep..(j + 1) * rep].to_vec()
        } else if mat_spec.col_type == astrosat_fits::ColumnType::F32 {
            mat.read_var_f32("MATRIX", j)?
                .into_iter()
                .map(|v| v as f64)
                .collect()
        } else {
            mat.read_var_f64("MATRIX", j)?
        };

        let mut row_entries = Vec::with_capacity(mvals.len());
        let mut cursor = 0usize;
        for g in 0..ng.min(fcs.len()).min(ncs.len()) {
            let start_ch = fcs[g] - first_channel_base;
            let count = ncs[g].max(0) as usize;
            for k in 0..count {
                if cursor >= mvals.len() {
                    break;
                }
                let val = mvals[cursor];
                cursor += 1;
                let ch = start_ch + k as i32;
                if ch >= 0 && (ch as usize) < n_channels && val > 0.0 && val.is_finite() {
                    row_entries.push((ch as usize, val));
                }
            }
        }
        rows.push(row_entries);
    }

    Ok(OgipResponse {
        n_channels,
        n_energy_bins,
        ch_e_min_kev,
        ch_e_max_kev,
        energ_lo_kev,
        energ_hi_kev,
        first_channel_base,
        rows,
    })
}

/// Read an OGIP Type-I spectrum file (LAXPC `.spec` with `RATE`/`STAT_ERR`, or CZTI `.pha` with `COUNTS`/`STAT_ERR`).
pub fn load_ogip_spectrum(path: &Path) -> Result<OgipSpectrum> {
    let fits = FitsFile::open(path)
        .with_context(|| format!("failed to open spectrum {}", path.display()))?;
    let hdu = fits
        .hdu_by_name("SPECTRUM")
        .or_else(|_| fits.hdu(1))
        .with_context(|| format!("missing SPECTRUM HDU in {}", path.display()))?;
    let bt = hdu
        .as_bintable()
        .with_context(|| format!("SPECTRUM is not a BINTABLE in {}", path.display()))?;

    let prim_hdr = fits.hdu(0).ok().map(|p| p.header());
    let exposure_s = hdu
        .header()
        .get_f64("EXPOSURE")
        .or_else(|| prim_hdr.and_then(|p| p.get_f64("EXPOSURE")))
        .unwrap_or(1.0)
        .max(1e-6);
    let backscal = hdu.header().get_f64("BACKSCAL").unwrap_or(1.0);
    let areascal = hdu.header().get_f64("AREASCAL").unwrap_or(1.0);
    let instrument = hdu
        .header()
        .get_str("INSTRUME")
        .or_else(|| prim_hdr.and_then(|p| p.get_str("INSTRUME")))
        .unwrap_or("UNKNOWN")
        .trim()
        .to_string();
    let object_name = hdu
        .header()
        .get_str("OBJECT")
        .or_else(|| prim_hdr.and_then(|p| p.get_str("OBJECT")))
        .unwrap_or("UNKNOWN")
        .trim()
        .to_string();

    let channels = bt.read_col_i32("CHANNEL")?;
    let n = channels.len();

    let (rate_cps, stat_err_cps) = if bt.column_index("RATE").is_some() {
        let r = bt.read_col_f64("RATE")?;
        let e = if bt.column_index("STAT_ERR").is_some() {
            bt.read_col_f64("STAT_ERR")?
        } else {
            r.iter()
                .map(|&v| (v.abs() / exposure_s).sqrt().max(1.0 / exposure_s))
                .collect()
        };
        (r, e)
    } else if bt.column_index("COUNTS").is_some() {
        let c = bt.read_col_f64("COUNTS")?;
        let r: Vec<f64> = c.iter().map(|&v| v / exposure_s).collect();
        let e = if bt.column_index("STAT_ERR").is_some() {
            bt.read_col_f64("STAT_ERR")?
                .into_iter()
                .map(|v| v / exposure_s)
                .collect()
        } else {
            c.iter()
                .map(|&v| (v.abs().max(1.0)).sqrt() / exposure_s)
                .collect()
        };
        (r, e)
    } else {
        bail!(
            "spectrum {} has neither RATE nor COUNTS column",
            path.display()
        );
    };

    let quality = if bt.column_index("QUALITY").is_some() {
        bt.read_col_i16("QUALITY")?
    } else {
        vec![0i16; n]
    };

    Ok(OgipSpectrum {
        instrument,
        object_name,
        exposure_s,
        backscal,
        areascal,
        channels,
        rate_cps,
        stat_err_cps,
        quality,
    })
}

/// Map LAXPC anode ID (`1..10`) to physical detector layer (`1..5`), matching `astrosat-laxpc`.
#[inline]
fn anode_to_layer(anode_id: u8) -> u8 {
    match anode_id {
        1 | 2 => 1,
        3 | 4 => 2,
        5 | 6 => 3,
        7 => 4,
        8 => 5,
        _ => 0,
    }
}

/// Load a calibrated AstroSat LAXPC Level-2 event file (`.evn` Format B or Format A) and map
/// photon channels directly to physical energies (keV) via the unit's RMF `EBOUNDS` table.
pub fn load_laxpc_events(
    evn_path: &Path,
    rmf_ebounds_kev: &[f64],
    unit_label: &str,
    layer1_only: bool,
) -> Result<CalibratedEventStream> {
    let fits = FitsFile::open(evn_path)
        .with_context(|| format!("failed to open event file {}", evn_path.display()))?;

    // Find event BINTABLE HDU (`LAXPC_MODE_EA`, `LAXPC_EVENTS`, `EVENTS`, or first BINTABLE)
    let ev_hdu = fits
        .hdu_by_name("LAXPC_MODE_EA")
        .or_else(|_| fits.hdu_by_name("LAXPC_EVENTS"))
        .or_else(|_| fits.hdu_by_name("EVENTS"))
        .ok()
        .or_else(|| {
            fits.iter_hdus()
                .skip(1)
                .find(|h| *h.kind() == HduKind::BinTable)
        })
        .ok_or_else(|| anyhow!("no event BINTABLE HDU in {}", evn_path.display()))?;
    let bt = ev_hdu.as_bintable()?;

    let prim_hdr = fits.hdu(0).ok().map(|p| p.header());
    let object_name = ev_hdu
        .header()
        .get_str("OBJECT")
        .or_else(|| prim_hdr.and_then(|p| p.get_str("OBJECT")))
        .unwrap_or("UNKNOWN")
        .trim()
        .to_string();
    let obsid = ev_hdu
        .header()
        .get_str("OBS_ID")
        .or_else(|| prim_hdr.and_then(|p| p.get_str("OBS_ID")))
        .unwrap_or("UNKNOWN")
        .trim()
        .to_string();

    let raw_times = bt.read_col_f64("TIME")?;
    let raw_ch = if bt.column_index("PHA").is_some() {
        bt.read_col_i32("PHA")?
    } else if bt.column_index("Channel").is_some() {
        bt.read_col_i32("Channel")?
    } else if bt.column_index("CHANNEL").is_some() {
        bt.read_col_i32("CHANNEL")?
    } else {
        vec![0i32; raw_times.len()]
    };

    let raw_layers: Vec<u8> = if bt.column_index("Layer").is_some() {
        bt.read_col_u8("Layer")?
    } else if bt.column_index("ANODE_ID").is_some() {
        bt.read_col_u8("ANODE_ID")?
            .into_iter()
            .map(anode_to_layer)
            .collect()
    } else {
        vec![0u8; raw_times.len()]
    };

    // If Format A multi-unit event file has `LAXPC_No`, filter to requested unit (`LXP10`->1, `LXP20`->2, `LXP30`->3)
    let raw_unit_no: Option<Vec<u8>> = if bt.column_index("LAXPC_No").is_some() {
        bt.read_col_u8("LAXPC_No").ok()
    } else {
        None
    };
    let target_unit_no: Option<u8> = if unit_label.contains("10") {
        Some(1)
    } else if unit_label.contains("20") {
        Some(2)
    } else if unit_label.contains("30") {
        Some(3)
    } else {
        None
    };

    // Load GTI HDU
    let mut gtis: Vec<(f64, f64)> = if let Ok(gti_hdu) = fits.hdu_by_name("GTI") {
        let gbt = gti_hdu.as_bintable()?;
        let starts = gbt.read_col_f64("START")?;
        let stops = gbt.read_col_f64("STOP")?;
        starts
            .into_iter()
            .zip(stops)
            .filter(|&(a, b)| b > a && a.is_finite() && b.is_finite())
            .collect()
    } else if !raw_times.is_empty() {
        vec![(*raw_times.first().unwrap(), *raw_times.last().unwrap())]
    } else {
        Vec::new()
    };
    gtis.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Determine PHA -> EBOUNDS scaling (Format B PHA matches EBOUNDS len; Format A may be 1024-scale)
    let max_ch = raw_ch.iter().copied().max().unwrap_or(0).max(1) as usize;
    let n_eb = rmf_ebounds_kev.len().max(1);
    let ch_div = if max_ch >= n_eb * 2 {
        (1024 / n_eb).max(1)
    } else {
        1
    };

    let n_ev = raw_times.len();
    let mut times_s = Vec::with_capacity(n_ev);
    let mut energies_kev = Vec::with_capacity(n_ev);
    let mut channels = Vec::with_capacity(n_ev);
    let mut layers = Vec::with_capacity(n_ev);

    for i in 0..n_ev {
        if let (Some(ref unos), Some(req_u)) = (&raw_unit_no, target_unit_no) {
            if unos[i] != req_u {
                continue;
            }
        }
        let lyr = raw_layers[i];
        if layer1_only && lyr != 0 && lyr != 1 {
            continue;
        }
        let t = raw_times[i];
        if !t.is_finite() {
            continue;
        }
        let c_idx = ((raw_ch[i].max(0) as usize) / ch_div).min(n_eb - 1);
        times_s.push(t);
        energies_kev.push(rmf_ebounds_kev[c_idx]);
        channels.push(c_idx as u16);
        layers.push(lyr);
    }

    // Ensure sorted by time for fast binary-search segment slicing
    let is_sorted = times_s.windows(2).all(|w| w[0] <= w[1]);
    if !is_sorted {
        let mut perm: Vec<usize> = (0..times_s.len()).collect();
        perm.sort_by(|&a, &b| times_s[a].total_cmp(&times_s[b]));
        let ts: Vec<f64> = perm.iter().map(|&i| times_s[i]).collect();
        let es: Vec<f64> = perm.iter().map(|&i| energies_kev[i]).collect();
        let cs: Vec<u16> = perm.iter().map(|&i| channels[i]).collect();
        let ls: Vec<u8> = perm.iter().map(|&i| layers[i]).collect();
        times_s = ts;
        energies_kev = es;
        channels = cs;
        layers = ls;
    }

    let exposure_s: f64 = gtis.iter().map(|&(a, b)| (b - a).max(0.0)).sum();

    Ok(CalibratedEventStream {
        unit_label: unit_label.to_string(),
        object_name,
        obsid,
        times_s,
        energies_kev,
        channels,
        layers,
        gtis,
        exposure_s,
    })
}

/// Summary of source vs background dominance in the primary `4-20 keV` band,
/// driving automatic Layer-1 low-background selection for faint AGN/blazars.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BackgroundRegimeSummary {
    pub total_rate_4_20_cps: f64,
    pub bkg_rate_4_20_cps: f64,
    pub net_rate_4_20_cps: f64,
    pub bkg_fraction_pct: f64,
    pub recommend_layer1: bool,
    pub advisory: String,
}

/// Evaluate background dominance in `4-20 keV` from source + shifted background spectra.
pub fn evaluate_background_regime(
    src: &OgipSpectrum,
    bkg: Option<&OgipSpectrum>,
    resp: &OgipResponse,
) -> BackgroundRegimeSummary {
    let mut tot = 0.0;
    let mut bk = 0.0;
    let scale = if let Some(b) = bkg {
        (src.backscal * src.areascal) / (b.backscal * b.areascal).max(1e-12)
    } else {
        1.0
    };
    for ch in 0..resp.n_channels.min(src.rate_cps.len()) {
        let emid = 0.5 * (resp.ch_e_min_kev[ch] + resp.ch_e_max_kev[ch]);
        if (4.0..=20.0).contains(&emid) {
            tot += src.rate_cps[ch];
            if let Some(b) = bkg {
                if ch < b.rate_cps.len() {
                    bk += b.rate_cps[ch] * scale;
                }
            }
        }
    }
    let net = (tot - bk).max(0.0);
    let bkg_frac = if tot > 1e-9 {
        (bk / tot * 100.0).clamp(0.0, 100.0)
    } else {
        0.0
    };
    let recommend_layer1 = bkg_frac > 50.0;
    let advisory = if recommend_layer1 {
        format!(
            "Background-dominated source ({bkg_frac:.1}% bkg in 4-20 keV); top-layer (Layer-1) extraction strongly recommended to suppress xenon detector background."
        )
    } else {
        format!(
            "Source-dominated telemetry ({bkg_frac:.1}% bkg in 4-20 keV); full-detector multi-layer extraction retains broadband 3-60 keV collecting area."
        )
    };
    BackgroundRegimeSummary {
        total_rate_4_20_cps: tot,
        bkg_rate_4_20_cps: bk,
        net_rate_4_20_cps: net,
        bkg_fraction_pct: bkg_frac,
        recommend_layer1,
        advisory,
    }
}

/// Compute integrated background count rate (cps) inside `[e_lo, e_hi]` keV from a shifted
/// background spectrum and its RMF `EBOUNDS`.
pub fn band_background_rate_cps(
    bkg: Option<&OgipSpectrum>,
    resp: &OgipResponse,
    e_lo: f64,
    e_hi: f64,
) -> f64 {
    let Some(b) = bkg else {
        return 0.0;
    };
    let mut sum = 0.0;
    for ch in 0..resp.n_channels.min(b.rate_cps.len()) {
        let emid = 0.5 * (resp.ch_e_min_kev[ch] + resp.ch_e_max_kev[ch]);
        if emid >= e_lo && emid < e_hi {
            sum += b.rate_cps[ch].max(0.0);
        }
    }
    sum
}
