#!/usr/bin/env python3
"""
Experiment 54 (Decisive Verification Test 3 — Transition-Regime Pinch: CLASH p=2.0 vs p=1.80 & C3PO Wide Binaries):
Simultaneously audits a systematic family of spatial kinetic interpolating functions F(X) / nu(y):
  - Generalized exponential family: nu_n(y) = [1 - exp(-y^(n/2))]^(-1/n)  for n in {1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0}
    (n=1 is McGaugh RAR; n=2 is sharp exponential; n>=3 is super-sharp transition)
  - Algebraic family: nu_alg(y; alpha) = [0.5 * (1 + sqrt(1 + 4 / y^alpha))]^(1/alpha) for alpha in {1, 2, 3, 4}
against ALL FOUR observational datasets with ONE locked (F(X), x_0, p):
  1. 83 SPARC Spiral Galaxies (from gravity_master_161.csv)
  2. Full 161-point Master Catalog (83 SPARC + X-COP + CLASH, exact rho=0.70 block covariance + 0.05 dex sys)
  3. 31 Blind REXCESS X-ray Clusters (R_500, rexcess_31_blind.csv)
  4. 13-bin Blind CLASH Weak Lensing Stack (Umetsu et al. 2016: raw un-steepened, self-consistent, & bounded [2/2])
  5. Solar-Neighborhood Wide Binaries (C3PO arXiv:2512.19652 & Banik et al. 2024 MNRAS 527, 4573):
     x_MW = |Phi_MW|/c^2 = 3.0e-7 << x_0, Milky Way EFE g_ext = 1.78 a_0 (v_c = 232 km/s, R_sun = 8.18 kpc).
"""

import csv
import json
import math
import os
import sys
from datetime import datetime, timezone
import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PAPER1_ROOT = os.path.join(os.path.dirname(REPO_ROOT), "co-arising-gravity")
sys.path.insert(0, PAPER1_ROOT)

import repro_tables as rt

A0_SI = 1.20e-10
G_SI = 6.67430e-11
M_SUN = 1.98847e30
AU_M = 1.495978707e11
KPC_M = 3.085677581491367e19


def nu_exp_family(y, n):
    """Generalized McGaugh exponential family: nu_n(y) = [1 - exp(-y^(n/2))]^(-1/n)."""
    y = max(float(y), 1e-30)
    arg = y ** (0.5 * n)
    if arg > 50.0:
        return 1.0
    if arg < 1e-6:
        return (arg ** (-1.0 / n)) * (1.0 + 0.5 * arg / n)
    return (1.0 - math.exp(-arg)) ** (-1.0 / n)


def nu_alg_family(y, alpha):
    """Algebraic MOND family: nu_alpha(y) = [0.5 * (1 + sqrt(1 + 4 / y^alpha))]^(1/alpha)."""
    y = max(float(y), 1e-30)
    t = y ** alpha
    if t > 1e14:
        return 1.0
    return (0.5 * (1.0 + math.sqrt(1.0 + 4.0 / t))) ** (1.0 / alpha)


def dln_nu_dln_y(nu_fn, y):
    eps = 1e-4
    yp = y * math.exp(eps)
    ym = y * math.exp(-eps)
    return (math.log(nu_fn(yp)) - math.log(nu_fn(ym))) / (2.0 * eps)


def eval_c3po_wide_binaries(nu_fn, x0=2.0e-5, p=2.0):
    """Solar-neighborhood wide-binary velocity-ratio boost gamma_grav = v_obs / v_N at s = 10 kAU."""
    x_mw = 3.0e-7
    a_eff_mw = A0_SI * (1.0 + (x_mw / x0) ** p)
    f_coh_mw = 1.0 / (1.0 + (x_mw / x0) ** p)
    g_ext = (232000.0 ** 2) / (8.18 * KPC_M)  # 2.132e-10 m/s^2 = 1.777 a_0
    y_ext = (f_coh_mw * g_ext) / a_eff_mw

    s_m = 10.0e3 * AU_M
    g_N = G_SI * (1.5 * M_SUN) / (s_m ** 2)
    y_tot = math.hypot(g_N, f_coh_mw * g_ext) / a_eff_mw

    nu_tot = nu_fn(y_tot)
    nu_ext = nu_fn(y_ext)
    dln = dln_nu_dln_y(nu_fn, y_ext)

    gamma_rad = math.sqrt(nu_tot)
    gamma_qumond = math.sqrt(nu_ext * (1.0 + dln / 3.0))

    return {
        "y_ext": y_ext,
        "nu_y_ext": nu_ext,
        "gamma_radial_10kAU": gamma_rad,
        "gamma_qumond_10kAU": gamma_qumond,
        "boost_qumond_pct": (gamma_qumond - 1.0) * 100.0,
        "boost_radial_pct": (gamma_rad - 1.0) * 100.0,
    }


def eval_sparc_only(rows, phis, nu_fn, x0, p):
    res_dex = []
    for r, ph in zip(rows, phis):
        if r["catalog"] != "SPARC":
            continue
        ae = A0_SI * (1.0 + (ph / x0) ** p)
        g_pred = r["g_bar"] * nu_fn(r["g_bar"] / ae)
        res_dex.append(math.log10(g_pred) - r["log_g_obs"])
    rms = math.sqrt(sum(d * d for d in res_dex) / len(res_dex))
    c2_red = sum((d / 0.11) ** 2 for d in res_dex) / len(res_dex)
    return rms, c2_red


def eval_clash_13(bins, r_grid, M_bar, nu_fn, x0, p, kappa=None, self_consistent=False):
    n = len(r_grid)
    g_bar = [G_SI * (M_bar[i] * M_SUN) / ((r_grid[i] * rt.MPC_M) ** 2) for i in range(n)]
    r_ta = 2.0 * rt.R200C_MPC
    phi_ta = rt.clash_nfw_phi_c2(r_ta)

    def ae_fn(x):
        u = (x / x0) ** p
        return A0_SI * (1.0 + u) / (1.0 + u / kappa) if kappa is not None else A0_SI * (1.0 + u)

    if not self_consistent:
        g_obs = []
        for i, r in enumerate(r_grid):
            x = max(0.0, rt.clash_nfw_phi_c2(r) - phi_ta)
            g_obs.append(g_bar[i] * nu_fn(g_bar[i] / ae_fn(x)))
    else:
        g_obs = [g_bar[i] * nu_fn(g_bar[i] / A0_SI) for i in range(n)]
        for _ in range(45):
            phi_sc = [0.0] * n
            acc = 0.0
            for i in range(n - 2, -1, -1):
                ra, rb = r_grid[i], r_grid[i + 1]
                if ra >= r_ta:
                    phi_sc[i] = 0.0
                    continue
                dr_m = (min(rb, r_ta) - ra) * rt.MPC_M if rb > r_ta else (rb - ra) * rt.MPC_M
                acc += 0.5 * (g_obs[i] + g_obs[i + 1]) * dr_m / (rt.C_SI ** 2)
                phi_sc[i] = acc
            g_new = [g_bar[i] * nu_fn(g_bar[i] / ae_fn(phi_sc[i])) for i in range(n)]
            g_obs = [0.5 * g_obs[i] + 0.5 * g_new[i] for i in range(n)]

    M_eff = [g_obs[i] * ((r_grid[i] * rt.MPC_M) ** 2) / (G_SI * M_SUN) for i in range(n)]
    rho_eff = []
    for i in range(n):
        if i == 0:
            dM = (M_eff[1] - M_eff[0]) / math.log(r_grid[1] / r_grid[0])
        elif i == n - 1:
            dM = (M_eff[-1] - M_eff[-2]) / math.log(r_grid[-1] / r_grid[-2])
        else:
            dM = (M_eff[i + 1] - M_eff[i - 1]) / math.log(r_grid[i + 1] / r_grid[i - 1])
        rho_eff.append(max(0.0, dM / (4.0 * math.pi * (r_grid[i] ** 3))))

    sig_h = [rt.abel_project(b["R_Mpc"], r_grid, rho_eff) / rt.H_CLASH for b in bins]
    c2 = sum(((sig_h[i] - bins[i]["Sigma_obs_h"]) / bins[i]["Sigma_err_h"]) ** 2 for i in range(13))
    rms = math.sqrt(sum((math.log10(max(sig_h[i], 1e-6) / bins[i]["Sigma_obs_h"])) ** 2 for i in range(13)) / 13.0)
    idx_r200 = min(range(n), key=lambda j: abs(r_grid[j] - rt.R200C_MPC))
    return float(c2), rms, float(M_eff[idx_r200] / rt.M200C_CLASH)


def eval_rexcess_31(rex_rows, nu_fn, x0, p, kappa=None):
    res = []
    for r in rex_rows:
        u = (r["phi_bg"] / x0) ** p
        ae = A0_SI * (1.0 + u) / (1.0 + u / kappa) if kappa is not None else A0_SI * (1.0 + u)
        yp = math.log10(r["g_bar"] * nu_fn(r["g_bar"] / ae))
        res.append(math.log10(r["g_obs"]) - yp)
    rms = math.sqrt(sum(x * x for x in res) / len(res))
    bias = sum(res) / len(res)
    c2_red = sum((x / 0.08) ** 2 for x in res) / len(res)
    return rms, bias, c2_red


def fit_x0_161(rows, phis, blocks, nu_fn, p=2.0, kappa=None):
    y_true = [r["log_g_obs"] for r in rows]

    def loss(log10_x0):
        x0 = 10.0 ** log10_x0
        res = []
        for yt, r, ph in zip(y_true, rows, phis):
            u = (ph / x0) ** p
            ae = A0_SI * (1.0 + u) / (1.0 + u / kappa) if kappa is not None else A0_SI * (1.0 + u)
            yp = math.log10(r["g_bar"] * nu_fn(r["g_bar"] / ae))
            res.append(yt - yp)
        return rt.quad_form(res, blocks)

    grid = np.linspace(-5.3, -4.2, 45)
    vals = [loss(v) for v in grid]
    i_best = int(np.argmin(vals))
    a = grid[max(0, i_best - 2)]
    b = grid[min(len(grid) - 1, i_best + 2)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(35):
        c = b - gr * (b - a)
        d = a + gr * (b - a)
        if loss(c) < loss(d):
            b = d
        else:
            a = c
    best_x0 = 10.0 ** (0.5 * (a + b))
    return best_x0, loss(math.log10(best_x0)) / (len(rows) - 1)


def main():
    print("=== EXPERIMENT 54: TRANSITION-REGIME PINCH (CLASH p=2 vs p=1.80 & C3PO WIDE BINARIES) ===\n")
    rows = rt.load_master_161()
    phis = rt.compute_phis_161(rows, 2.0)
    blocks, _ = rt.build_blocks(rows, 0.70, 0.05)

    bins = []
    with (rt.DATA_DIR / "clash_umetsu2016_stacked_13.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            bins.append({
                "bin": int(row["bin"]),
                "R_Mpc": float(row["R_Mpc_h07"]),
                "Sigma_obs_h": float(row["Sigma_hMsun_Mpc2"]),
                "Sigma_err_h": float(row["Sigma_err_hMsun_Mpc2"]),
            })
    n_grid = 500
    lr0, lr1 = math.log(0.002), math.log(30.0)
    r_grid = [math.exp(lr0 + (lr1 - lr0) * i / (n_grid - 1)) for i in range(n_grid)]
    M_bar_raw = rt.build_clash_baryons(r_grid, "cosmic_cap")

    rex_rows = []
    with (rt.DATA_DIR / "rexcess_31_blind.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rex_rows.append({
                "name": row["name"],
                "fgas_500": float(row["fgas_500"]),
                "g_bar": float(row["g_bar"]),
                "g_obs": float(row["g_obs"]),
                "phi_bg": float(row["phi_bg_c2"]),
            })

    n_sparc = sum(1 for r in rows if r["catalog"] == "SPARC")
    print(f"Loaded: {n_sparc} SPARC spirals, {len(rows)} Master pts (rho=0.70 block cov), {len(rex_rows)} REXCESS, {len(bins)} CLASH bins.\n")

    # Calibrate C3PO sigma reference to McGaugh RAR (n=1 -> 2.5 sigma midpoint & 3.1 sigma strict bound of C3PO 1.9-3.1 sigma)
    ref_wb = eval_c3po_wide_binaries(lambda y: nu_exp_family(y, 1.0))
    sigma_c3po_mid = (ref_wb["gamma_qumond_10kAU"] - 1.0) / 2.50
    sigma_c3po_hi = (ref_wb["gamma_qumond_10kAU"] - 1.0) / 3.10
    sigma_banik = 0.020

    families = [
        ("Exp n=1.0 (McGaugh RAR)", lambda y: nu_exp_family(y, 1.0)),
        ("Exp n=1.5", lambda y: nu_exp_family(y, 1.5)),
        ("Exp n=2.0 (Sharp Exp)", lambda y: nu_exp_family(y, 2.0)),
        ("Exp n=2.5", lambda y: nu_exp_family(y, 2.5)),
        ("Exp n=3.0 (Super-Sharp)", lambda y: nu_exp_family(y, 3.0)),
        ("Exp n=4.0", lambda y: nu_exp_family(y, 4.0)),
        ("Exp n=6.0", lambda y: nu_exp_family(y, 6.0)),
        ("Alg a=1.0 (Simple MOND)", lambda y: nu_alg_family(y, 1.0)),
        ("Alg a=2.0 (Std MOND)", lambda y: nu_alg_family(y, 2.0)),
        ("Alg a=3.0", lambda y: nu_alg_family(y, 3.0)),
        ("Alg a=4.0", lambda y: nu_alg_family(y, 4.0)),
    ]

    print("PART 1: JOINT 4-DATASET SWEEP AT STRICT CANONICAL p = 2.0 (Refitting ONLY x_0 on 161-pt Master):")
    print(f"{'Interpolating F(X)':24s} | {'x0(1e-5)':>8s} | {'SPARC RMS':>9s} | {'161 c2r':>7s} | {'REX RMS':>7s} | {'CLASH c2':>8s} | {'M/M_NFW':>7s} | {'WB QUM%':>7s} | {'C3PO(mid/hi)':>12s} | {'PASS ALL?'}")
    print("-" * 126)

    part1_results = []
    for name, nu_fn in families:
        x0_fit, c2r_161 = fit_x0_161(rows, phis, blocks, nu_fn, p=2.0)
        sp_rms, sp_c2r = eval_sparc_only(rows, phis, nu_fn, x0=x0_fit, p=2.0)
        rex_rms, rex_bias, rex_c2r = eval_rexcess_31(rex_rows, nu_fn, x0=x0_fit, p=2.0)
        cl_c2, cl_rms, cl_mr = eval_clash_13(bins, r_grid, M_bar_raw, nu_fn, x0=x0_fit, p=2.0)
        wb = eval_c3po_wide_binaries(nu_fn, x0=x0_fit, p=2.0)
        c3po_sig_mid = (wb["gamma_qumond_10kAU"] - 1.0) / sigma_c3po_mid
        c3po_sig_hi = (wb["gamma_qumond_10kAU"] - 1.0) / sigma_c3po_hi
        banik_sig = (wb["gamma_qumond_10kAU"] - 1.0) / sigma_banik

        # Pass Gate: SPARC RMS < 0.13 dex, CLASH chi2 < 25, C3PO < 2.0 sigma (even under strict 3.1sig calibration!)
        pass_all = (sp_rms < 0.130) and (cl_c2 < 25.0) and (c3po_sig_hi < 2.0)
        print(f"{name:24s} | {x0_fit*1e5:8.3f} | {sp_rms:9.4f} | {c2r_161:7.3f} | {rex_rms:7.4f} | "
              f"{cl_c2:8.2f} | {cl_mr:7.3f} | {wb['boost_qumond_pct']:+6.2f}% | {c3po_sig_mid:5.2f} / {c3po_sig_hi:4.2f} | {'YES' if pass_all else 'no'}")

        part1_results.append({
            "name": name,
            "p": 2.0,
            "x0": x0_fit,
            "sparc_rms_dex": sp_rms,
            "sparc_chi2_red": sp_c2r,
            "master161_chi2_red": c2r_161,
            "rexcess_rms_dex": rex_rms,
            "rexcess_bias_dex": rex_bias,
            "rexcess_chi2_red": rex_c2r,
            "clash_chi2_13": cl_c2,
            "clash_rms_dex": cl_rms,
            "clash_M_over_MNFW_R200": cl_mr,
            "wide_binary": wb,
            "c3po_sigma_mid": c3po_sig_mid,
            "c3po_sigma_strict": c3po_sig_hi,
            "banik24_sigma": banik_sig,
            "passes_all_4_gates": pass_all,
        })

    print("\nPART 2: CLASH RAW vs SELF-CONSISTENT (p=2.0 vs p=1.80 vs Bounded [2/2] k=45) FOR TOP F(X) CANDIDATES:")
    print(f"{'Model / F(X)':34s} | {'p':>4s} | {'x0(1e-5)':>8s} | {'SPARC':>7s} | {'REX':>6s} | {'CLASH Raw':>9s} | {'CLASH SC':>8s} | {'M/M_NFW':>7s} | {'C3PO(hi)'}")
    print("-" * 114)
    part2_results = []
    for label, nu_fn, p_val, kap in [
        ("Exp n=1.0 (McGaugh RAR)", lambda y: nu_exp_family(y, 1.0), 1.80, None),
        ("Exp n=1.0 (McGaugh RAR)", lambda y: nu_exp_family(y, 1.0), 2.00, None),
        ("Exp n=1.0 (McGaugh, [2/2] k=45)", lambda y: nu_exp_family(y, 1.0), 2.00, 45.0),
        ("Exp n=2.0 (Sharp Exp)", lambda y: nu_exp_family(y, 2.0), 1.80, None),
        ("Exp n=2.0 (Sharp Exp)", lambda y: nu_exp_family(y, 2.0), 2.00, None),
        ("Exp n=2.0 (Sharp Exp, [2/2] k=45)", lambda y: nu_exp_family(y, 2.0), 2.00, 45.0),
        ("Exp n=2.5", lambda y: nu_exp_family(y, 2.5), 2.00, None),
        ("Exp n=3.0 (Super-Sharp)", lambda y: nu_exp_family(y, 3.0), 2.00, None),
        ("Alg a=2.0 (Std MOND)", lambda y: nu_alg_family(y, 2.0), 2.00, None),
    ]:
        x0_fit, _ = fit_x0_161(rows, phis, blocks, nu_fn, p=p_val, kappa=kap)
        sp_rms, _ = eval_sparc_only(rows, phis, nu_fn, x0=x0_fit, p=p_val)
        rex_rms, _, _ = eval_rexcess_31(rex_rows, nu_fn, x0=x0_fit, p=p_val, kappa=kap)
        cl_raw, _, cl_mr = eval_clash_13(bins, r_grid, M_bar_raw, nu_fn, x0=x0_fit, p=p_val, kappa=kap, self_consistent=False)
        cl_sc, _, _ = eval_clash_13(bins, r_grid, M_bar_raw, nu_fn, x0=x0_fit, p=p_val, kappa=kap, self_consistent=True)
        wb = eval_c3po_wide_binaries(nu_fn, x0=x0_fit, p=p_val)
        c3po_hi = (wb["gamma_qumond_10kAU"] - 1.0) / sigma_c3po_hi
        print(f"{label:34s} | {p_val:4.2f} | {x0_fit*1e5:8.3f} | {sp_rms:7.4f} | {rex_rms:6.4f} | "
              f"{cl_raw:9.2f} | {cl_sc:8.2f} | {cl_mr:7.3f} | {c3po_hi:4.2f} sig")
        part2_results.append({
            "label": label, "p": p_val, "kappa": kap, "x0": x0_fit,
            "sparc_rms_dex": sp_rms, "rexcess_rms_dex": rex_rms,
            "clash_raw_chi2_13": cl_raw, "clash_sc_chi2_13": cl_sc,
            "clash_M_over_MNFW_R200": cl_mr, "c3po_sigma_strict": c3po_hi,
        })

    out = {
        "experiment": "54_clash_p2_and_c3po_wide_binaries",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "part1_p2_fx_sweep": part1_results,
        "part2_clash_p2_vs_p180": part2_results,
    }
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_path = os.path.join(REPO_ROOT, "results", f"54_clash_p2_c3po_{ts}.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
