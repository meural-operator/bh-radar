#!/usr/bin/env python3
"""
Independent Python/NumPy/SciPy verification & literature parity audit for bh-radar.

Cross-checks:
  1. Sub-band thinned Zhang et al. (1995) deadtime Poisson noise formula vs. Rust output.
  2. Mitsuda et al. (1984) diskbb 10-point Gauss-Legendre quadrature vs. scipy.integrate.quad.
  3. Independent SciPy multi-Lorentzian QPO fit on Swift J1658.2-4242 deadtime-free cospectrum.
  4. Independent SciPy F-test survival & Gaussian sigma verification on Cen X-3 pulse-phase CRSF.
  5. Literature parity (Madsen et al. 2017 Crab slope) and optional legacy XSPEC reference parity.

Usage:
  # Standalone math checks (no archival result JSONs required):
  python3 verification/verify_bh_independent.py --math-only

  # Full audit against JSON outputs produced by `bh-radar catalog-run --output-dir <dir>`:
  python3 verification/verify_bh_independent.py \
      --results-dir ./results \
      --output ./verification/reports/bh_verification_audit.json
"""
import argparse
import json
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from scipy import stats as sp_stats
from scipy.integrate import quad
from scipy.optimize import curve_fit


def zhang_leahy_subband(
    f_hz: float, r_det: float, r_band: float, dt: float, tau: float = 43e-6
) -> float:
    """Sub-band thinned Zhang et al. (1995) deadtime-modified Leahy noise level."""
    if tau <= 0.0 or r_det <= 0.0 or r_band <= 0.0:
        return 2.0
    x = min(max(r_det * tau, 0.0), 0.45)
    f_thin = min(max(r_band / r_det, 0.0), 1.0)
    ratio = min(tau / dt, 1.0)
    term1 = f_thin * (2.0 * x - x * x) * (1.0 - 0.5 * ratio)
    term2 = f_thin * x * ratio * math.cos(2.0 * math.pi * f_hz * dt)
    return min(max(2.0 * (1.0 - term1 - term2), 1.1), 2.05)


def diskbb_quad(e_kev: float, kt_in: float, norm: float) -> float:
    """Reference adaptive quadrature for Mitsuda et al. (1984) multi-color diskbb."""
    x0 = e_kev / kt_in
    val, _ = quad(
        lambda x: (x ** (5.0 / 3.0)) / math.expm1(x), x0, min(x0 + 60.0, 150.0)
    )
    return (
        norm
        * (8.0 / 3.0)
        * 1.0344e-3
        * (e_kev**2)
        * ((kt_in / e_kev) ** (8.0 / 3.0))
        * val
    )


def diskbb_gl10(e_kev: float, kt_in: float, norm: float) -> float:
    """10-point Gauss-Legendre diskbb quadrature matching bh-core::spectrum."""
    gl_x = [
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
    ]
    gl_w = [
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
    ]
    x0 = e_kev / kt_in
    x_hi = min(x0 + 30.0, 75.0)
    mid = 0.5 * (x0 + x_hi)
    half = 0.5 * (x_hi - x0)
    integ = (
        sum(
            w * ((mid + half * x) ** (5.0 / 3.0)) / math.expm1(mid + half * x)
            for x, w in zip(gl_x, gl_w)
        )
        * half
    )
    return norm * 2.7584e-3 * e_kev * e_kev * ((kt_in / e_kev) ** (8.0 / 3.0)) * integ


def lorentzian(f: np.ndarray, norm: float, nu0: float, fwhm: float) -> np.ndarray:
    half = 0.5 * fwhm
    return norm * (half / np.pi) / ((f - nu0) ** 2 + half**2)


def multi_lorentzian(
    f: np.ndarray,
    n_b1: float,
    w_b1: float,
    n_b2: float,
    w_b2: float,
    n_q: float,
    nu_q: float,
    w_q: float,
    n_h2: float,
    nu_h2: float,
    w_h2: float,
    n_sub: float,
    nu_sub: float,
    w_sub: float,
) -> np.ndarray:
    return (
        lorentzian(f, n_b1, 0.0, w_b1)
        + lorentzian(f, n_b2, 0.0, w_b2)
        + lorentzian(f, n_q, nu_q, w_q)
        + lorentzian(f, n_h2, nu_h2, w_h2)
        + lorentzian(f, n_sub, nu_sub, w_sub)
    )


def load_json(path: Path) -> Dict[str, Any]:
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def run_math_checks() -> Dict[str, Any]:
    """Run standalone analytical verification checks requiring zero archival files."""
    max_diskbb_rel_err = 0.0
    for e_kev in [2.0, 4.0, 6.0, 10.0, 15.0]:
        q_val = diskbb_quad(e_kev, 1.0, 100.0)
        g_val = diskbb_gl10(e_kev, 1.0, 100.0)
        rel = abs(g_val - q_val) / q_val
        max_diskbb_rel_err = max(max_diskbb_rel_err, rel)
    print(
        f"  diskbb 10-pt Gauss-Legendre vs scipy.quad max rel err (2-15 keV): "
        f"{max_diskbb_rel_err:.3e}"
    )
    assert (
        max_diskbb_rel_err < 1e-4
    ), f"diskbb quadrature error too large: {max_diskbb_rel_err}"

    # Verify thinned Zhang formula at representative Crab count rates
    p_crab = zhang_leahy_subband(1.0, 2950.0, 2281.6, 1.0 / 128.0, 43e-6)
    print(f"  Sub-band thinned Zhang Leahy baseline (Crab 3-30 keV ref): {p_crab:.6f}")
    assert abs(p_crab - 1.633) < 0.01

    return {
        "diskbb_max_rel_err": max_diskbb_rel_err,
        "crab_ref_zhang_thinned": p_crab,
    }


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Independent Python/SciPy verification & parity audit for bh-radar."
    )
    parser.add_argument(
        "--results-dir",
        type=Path,
        default=None,
        help="Directory containing JSON reports written by `bh-radar catalog-run --output-dir`.",
    )
    parser.add_argument(
        "--legacy-ref-dir",
        type=Path,
        default=None,
        help="Optional directory containing legacy XSPEC parity reference JSONs.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional output path for the structured verification audit JSON.",
    )
    parser.add_argument(
        "--math-only",
        action="store_true",
        help="Run only standalone mathematical quadrature/deadtime checks (no results JSONs needed).",
    )
    args = parser.parse_args()

    print("=== 1. INDEPENDENT MATH VERIFICATION ===")
    audit: Dict[str, Any] = run_math_checks()

    if args.math_only:
        if args.output is not None:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open("w", encoding="utf-8") as fh:
                json.dump(audit, fh, indent=2)
            print(f"Saved math-only audit JSON -> {args.output}")
        return

    if args.results_dir is None:
        parser.error("--results-dir is required unless --math-only is set")

    res_dir = args.results_dir
    swift = load_json(res_dir / "swift_j1658_2-4242.json")
    gx339 = load_json(res_dir / "gx_339-4.json")
    cenx3 = load_json(res_dir / "cen_x-3.json")
    mrk_std = load_json(res_dir / "mrk_421__full_detector_.json")
    mrk_l1 = load_json(res_dir / "mrk_421__layer-1_mode_.json")
    crab = load_json(res_dir / "crab_pulsar___nebula.json")

    # 1. Sub-band thinned Zhang (1995) deadtime noise verification
    zhang_checks: List[Dict[str, Any]] = []
    for name, rep in [
        ("Swift J1658", swift),
        ("GX 339-4", gx339),
        ("Cen X-3", cenx3),
        ("Crab", crab),
    ]:
        t = rep["timing"]
        r_det = t["mean_detector_rate_cps"]
        r_band = t["mean_total_rate_cps"]
        z_ind = zhang_leahy_subband(1.0, r_det, r_band, t["dt_sec"], 43e-6)
        z_rust = t["zhang_deadtime_noise_leahy"]
        diff = abs(z_rust - z_ind)
        print(
            f"  {name:12s}: Rust Zhang={z_rust:.6f}, Py Zhang(thinned)={z_ind:.6f} "
            f"(diff={diff:.2e}), Emp HF={t['empirical_hf_noise_leahy']:.6f}"
        )
        assert diff < 1e-6, f"Zhang deadtime mismatch on {name}: {diff}"
        zhang_checks.append(
            {
                "target": name,
                "rust_zhang": z_rust,
                "py_zhang": z_ind,
                "abs_diff": diff,
                "emp_hf": t["empirical_hf_noise_leahy"],
            }
        )
    audit["zhang_checks"] = zhang_checks

    # 2. Independent SciPy multi-Lorentzian QPO fit on Swift J1658 cospectrum
    print("\n=== 2. INDEPENDENT SCIPY QPO FIT ON SWIFT J1658 COSPECTRUM ===")
    cosp = swift["timing"]["rebinned_cospectrum"]
    freqs = np.array([b["freq_hz"] for b in cosp])
    pows = np.array([b["rms2_per_hz"] for b in cosp])
    errs = np.array([b["rms2_err"] for b in cosp])
    mask = (freqs >= 0.06) & (freqs <= 20.0) & (errs > 0)

    p0 = [0.02, 0.5, 0.015, 6.0, 0.025, 1.62, 0.35, 0.008, 3.10, 1.8, 0.001, 0.82, 0.3]
    lb = [0.0, 0.05, 0.0, 0.5, 0.0, 1.2, 0.05, 0.0, 2.5, 0.1, 0.0, 0.5, 0.05]
    ub = [0.5, 5.0, 0.5, 30.0, 0.2, 2.2, 1.5, 0.1, 4.0, 5.0, 0.05, 1.1, 1.5]
    popt, pcov = curve_fit(
        multi_lorentzian,
        freqs[mask],
        pows[mask],
        p0=p0,
        sigma=errs[mask],
        absolute_sigma=True,
        bounds=(lb, ub),
        maxfev=15000,
    )
    perr = np.sqrt(np.diag(pcov))
    rust_q = swift["qpo"]["fundamental_qpo"]
    py_nu0, py_nu0_err = float(popt[5]), float(perr[5])
    py_fwhm, py_fwhm_err = float(popt[6]), float(perr[6])
    py_rms = float(100.0 * np.sqrt(popt[4]))
    py_chi2 = float(
        np.sum(((pows[mask] - multi_lorentzian(freqs[mask], *popt)) / errs[mask]) ** 2)
    )
    diff_mhz = abs(rust_q["centroid_hz"] - py_nu0) * 1000.0
    print(
        f"  Rust  QPO: nu0={rust_q['centroid_hz']:.4f}+/-{rust_q['centroid_err_hz']:.4f} Hz, "
        f"FWHM={rust_q['fwhm_hz']:.4f} Hz, RMS={rust_q['rms_pct']:.2f}%"
    )
    print(
        f"  SciPy QPO: nu0={py_nu0:.4f}+/-{py_nu0_err:.4f} Hz, "
        f"FWHM={py_fwhm:.4f}+/-{py_fwhm_err:.4f} Hz, RMS={py_rms:.2f}%, "
        f"chi2={py_chi2:.1f}/{int(mask.sum()) - 13}"
    )
    print(
        f"  Centroid delta: {diff_mhz:.2f} mHz "
        f"({abs(rust_q['centroid_hz'] - py_nu0) / py_nu0 * 100:.3f}%)"
    )
    audit["scipy_qpo_check"] = {
        "rust_nu0_hz": rust_q["centroid_hz"],
        "scipy_nu0_hz": py_nu0,
        "scipy_nu0_err_hz": py_nu0_err,
        "diff_mhz": diff_mhz,
        "rust_fwhm_hz": rust_q["fwhm_hz"],
        "scipy_fwhm_hz": py_fwhm,
        "rust_rms_pct": rust_q["rms_pct"],
        "scipy_rms_pct": py_rms,
        "scipy_chi2": py_chi2,
    }

    # 3. Literature & optional legacy XSPEC reference parity
    print("\n=== 3. LITERATURE & OPTIONAL LEGACY REFERENCE PARITY ===")
    parity_rows = [
        (
            "Crab (Joint 4-150 keV vs Madsen+17)",
            "Gamma",
            crab["spectral_fit"]["gamma"],
            crab["spectral_fit"]["gamma_err"],
            2.10,
            0.03,
        ),
    ]

    if args.legacy_ref_dir is not None and args.legacy_ref_dir.is_dir():
        mrk_path = args.legacy_ref_dir / "mrk421_gx339_report.json"
        crab_path = args.legacy_ref_dir / "crab_spectral_parity_v2.json"
        swift_l1_path = args.legacy_ref_dir / "layer1_nul2_report.json"
        if mrk_path.is_file():
            mrk_ref = load_json(mrk_path)
            mrk_std_leg = [
                x for x in mrk_ref if x["name"] == "Mrk421_2019_LXP20_Std"
            ][0]["spectral_fit"]["legacy"]
            mrk_l1_leg = [
                x for x in mrk_ref if x["name"] == "Mrk421_2019_LXP20_Layer1_nul-2"
            ][0]["spectral_fit"]["legacy"]
            gx_leg = [x for x in mrk_ref if x["name"] == "GX339-4_2021_LXP20_Std"][0][
                "spectral_fit"
            ]["legacy"]
            parity_rows.extend(
                [
                    (
                        "Mrk 421 (Full Det, 4-20 keV)",
                        "Gamma",
                        mrk_std["spectral_fit"]["gamma"],
                        mrk_std["spectral_fit"]["gamma_err"],
                        mrk_std_leg["params"]["Gamma"],
                        mrk_std_leg["errors_1sigma"]["Gamma"],
                    ),
                    (
                        "Mrk 421 (Layer-1, 4-20 keV)",
                        "Gamma",
                        mrk_l1["spectral_fit"]["gamma"],
                        mrk_l1["spectral_fit"]["gamma_err"],
                        mrk_l1_leg["params"]["Gamma"],
                        mrk_l1_leg["errors_1sigma"]["Gamma"],
                    ),
                    (
                        "GX 339-4 (Base PL, 4-30+CZTI vs 4-30)",
                        "Gamma",
                        gx339["baseline_pl_fit"]["gamma"],
                        gx339["baseline_pl_fit"]["gamma_err"],
                        gx_leg["params"]["Gamma"],
                        gx_leg["errors_1sigma"]["Gamma"],
                    ),
                ]
            )
        if crab_path.is_file():
            crab_ref = load_json(crab_path)
            crab_lxp10 = [
                x for x in crab_ref if x["label"] == "LAXPC_252_Crab_LXP10_4-30keV"
            ][0]["legacy"]
            parity_rows.append(
                (
                    "Crab (Joint 4-150 keV vs LXP10 4-30)",
                    "Gamma",
                    crab["spectral_fit"]["gamma"],
                    crab["spectral_fit"]["gamma_err"],
                    crab_lxp10["params"]["Gamma"],
                    crab_lxp10["errors_1sigma"]["Gamma"],
                )
            )
        if swift_l1_path.is_file():
            swift_l1_ref = load_json(swift_l1_path)
            ref_nh = swift_l1_ref["spectral_fit"]["legacy"]["params"]["nH_1e22"]
            ref_nh_err = swift_l1_ref["spectral_fit"]["legacy"]["errors_1sigma"][
                "nH_1e22"
            ]
            parity_rows.extend(
                [
                    (
                        "Swift J1658 (Non-Refl vs L1 Ref)",
                        "N_H (1e22)",
                        swift["non_reflection_fit"]["nh_1e22"],
                        swift["non_reflection_fit"]["params"][0]["err_1sigma"],
                        ref_nh,
                        ref_nh_err,
                    ),
                    (
                        "Swift J1658 (Refl vs L1 Ref)",
                        "N_H (1e22)",
                        swift["reflection_fit"]["nh_1e22"],
                        swift["reflection_fit"]["params"][0]["err_1sigma"],
                        ref_nh,
                        ref_nh_err,
                    ),
                ]
            )

    parity_out: List[Dict[str, Any]] = []
    for lbl, param, bh_v, bh_e, ref_v, ref_e in parity_rows:
        nsig = abs(bh_v - ref_v) / max(math.hypot(bh_e, ref_e), 1e-6)
        print(
            f"  {lbl:38s} | {param:10s}: bh-radar={bh_v:.4f}+/-{bh_e:.4f} | "
            f"Ref={ref_v:.4f}+/-{ref_e:.4f} | diff={abs(bh_v - ref_v):.4f} ({nsig:.2f} sigma)"
        )
        parity_out.append(
            {
                "label": lbl,
                "param": param,
                "bh_radar": bh_v,
                "bh_err": bh_e,
                "reference": ref_v,
                "ref_err": ref_e,
                "delta": abs(bh_v - ref_v),
                "nsigma": nsig,
            }
        )
    audit["parity_rows"] = parity_out

    # 4. Cen X-3 F-test independent SciPy verification
    cen_f_checks: List[Dict[str, Any]] = []
    for pf in cenx3["pulse_phase_spectroscopy"]["phase_fits"]:
        dc = pf["delta_chi2_crsf"]
        ddof = pf["dof_null"] - pf["dof_crsf"]
        f_py = ((dc / ddof) / (pf["chi2_crsf"] / pf["dof_crsf"])) if dc > 0 else 0.0
        p_py = float(sp_stats.f.sf(f_py, ddof, pf["dof_crsf"])) if f_py > 0 else 1.0
        s_py = float(sp_stats.norm.isf(p_py / 2.0)) if p_py > 0 else 0.0
        sig_diff = abs(pf["f_sigma_crsf"] - s_py)
        assert sig_diff < 1e-3, f"Cen X-3 F-test sigma mismatch in bin {pf['bin_index']}"
        cen_f_checks.append(
            {
                "bin": pf["bin_index"],
                "rust_F": pf["f_stat_crsf"],
                "py_F": f_py,
                "rust_sig": pf["f_sigma_crsf"],
                "py_sig": s_py,
                "sig_diff": sig_diff,
            }
        )
    print("\n=== 4. CEN X-3 F-TEST INDEPENDENT SCIPY CHECK ===")
    for c in cen_f_checks:
        print(
            f"  Bin {c['bin']}: Rust F={c['rust_F']:.3f} ({c['rust_sig']:.3f}s) | "
            f"SciPy F={c['py_F']:.3f} ({c['py_sig']:.3f}s) | diff={c['sig_diff']:.2e}s"
        )
    audit["cen_ftest_checks"] = cen_f_checks

    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8") as fh:
            json.dump(audit, fh, indent=2)
        print(f"\nSaved audit JSON -> {args.output}")


if __name__ == "__main__":
    main()
