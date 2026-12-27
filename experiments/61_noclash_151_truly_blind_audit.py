#!/usr/bin/env python3
"""
Experiment 61 (Referee Remediation — Truly Out-of-Sample 151-Point No-CLASH-Overlap Audit):
Removes ALL 10 CLASH_Massive rows (Abell2261, ElGordo, MACS0717, MACS1206, RXJ1347) from
gravity_master_161.csv, leaving N = 151 non-CLASH points (83 SPARC + 20 Lovisari + 48 X-COP).
Calibrates x_0 (strict p = 2.0) and (x_0, p) (k = 2) on the 151-point catalog ONLY, then evaluates
the 13-bin Umetsu et al. (2016) CLASH weak-lensing stack truly out-of-sample (0/16 cluster overlap):
  1. Unbounded self-consistent baryons-only Phi_sc(r) (ZERO NFW potential!)
  2. Bounded [2/2] (kappa = 45) self-consistent baryons-only Phi_sc(r) (ZERO NFW potential!)
  3. NFW-scaffolded Phi_NFW(r) sensitivity reference
  4. All 31 unseen REXCESS clusters (0/31 overlap)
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


def nu_exp(y, n=1.0):
    y = max(float(y), 1e-30)
    arg = y ** (0.5 * n)
    if arg > 50.0:
        return 1.0
    if arg < 1e-6:
        return (arg ** (-1.0 / n)) * (1.0 + 0.5 * arg / n)
    return (1.0 - math.exp(-arg)) ** (-1.0 / n)


def eval_clash(bins, r_grid, M_bar, nu_n, x0, p=2.0, kappa=None, self_consistent=False):
    n = len(r_grid)
    g_bar = [G_SI * (M_bar[i] * M_SUN) / ((r_grid[i] * rt.MPC_M) ** 2) for i in range(n)]
    r_ta = 2.0 * rt.R200C_MPC
    phi_ta = rt.clash_nfw_phi_c2(r_ta)

    def ae_fn(x):
        u = (x / x0) ** p
        return A0_SI * (1.0 + u) / (1.0 + u / kappa) if kappa is not None else A0_SI * (1.0 + u)

    if not self_consistent:
        g_obs = [g_bar[i] * nu_exp(g_bar[i] / ae_fn(max(0.0, rt.clash_nfw_phi_c2(r_grid[i]) - phi_ta)), nu_n) for i in range(n)]
    else:
        g_obs = [g_bar[i] * nu_exp(g_bar[i] / A0_SI, nu_n) for i in range(n)]
        for _ in range(50):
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
            g_new = [g_bar[i] * nu_exp(g_bar[i] / ae_fn(phi_sc[i]), nu_n) for i in range(n)]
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
    return {"chi2_13": float(c2), "rms_dex": float(rms), "M_over_MNFW_R200": float(M_eff[idx_r200] / rt.M200C_CLASH)}


def fit_x0(rows, phis, blocks, nu_n, p=2.0, kappa=None):
    y_true = [r["log_g_obs"] for r in rows]

    def loss(log10_x0):
        x0 = 10.0 ** log10_x0
        res = []
        for yt, r, ph in zip(y_true, rows, phis):
            u = (ph / x0) ** p
            ae = A0_SI * (1.0 + u) / (1.0 + u / kappa) if kappa is not None else A0_SI * (1.0 + u)
            res.append(yt - math.log10(r["g_bar"] * nu_exp(r["g_bar"] / ae, nu_n)))
        return rt.quad_form(res, blocks)

    grid = np.linspace(-5.3, -4.2, 45)
    vals = [loss(v) for v in grid]
    ib = int(np.argmin(vals))
    a, b = grid[max(0, ib - 2)], grid[min(len(grid) - 1, ib + 2)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(35):
        c, d = b - gr * (b - a), a + gr * (b - a)
        if loss(c) < loss(d):
            b = d
        else:
            a = c
    best_x0 = 10.0 ** (0.5 * (a + b))
    return best_x0, float(loss(math.log10(best_x0)) / (len(rows) - 1))


def main():
    print("=== EXPERIMENT 61: 151-POINT NO-CLASH-OVERLAP TRULY BLIND AUDIT ===\n")
    all_rows = rt.load_master_161()
    rows_151 = [r for r in all_rows if r["catalog"] != "CLASH_Massive"]
    assert len(rows_151) == 151, f"Expected 151 rows, got {len(rows_151)}"
    phis_151 = rt.compute_phis_161(rows_151, 2.0)
    blocks_151, _ = rt.build_blocks(rows_151, 0.70, 0.05)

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
    M_bar = rt.build_clash_baryons(r_grid, "cosmic_cap")

    rex = []
    with (rt.DATA_DIR / "rexcess_31_blind.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            rex.append({"g_bar": float(row["g_bar"]), "g_obs": float(row["g_obs"]), "phi_bg": float(row["phi_bg_c2"])})

    print(f"{'Model (fit on N=151, 0/16 CLASH)':34s} | {'x0(1e-5)':>8s} | {'151 c2r':>7s} | {'SC Raw':>7s} | {'NFW Ref':>7s} | {'SC M/M200':>9s} | {'REX RMS'}")
    print("-" * 98)
    out_rows = []
    for label, nu_n, p_val, kap in [
        ("Exp n=1.0, p=2.0 (unbounded)", 1.0, 2.00, None),
        ("Exp n=1.0, p=2.0 ([2/2] k=45)", 1.0, 2.00, 45.0),
        ("Exp n=1.0, p=1.80 (unbounded)", 1.0, 1.80, None),
        ("Exp n=1.5, p=2.0 (unbounded)", 1.5, 2.00, None),
        ("Exp n=1.5, p=2.0 ([2/2] k=45)", 1.5, 2.00, 45.0),
    ]:
        x0, c2r_151 = fit_x0(rows_151, phis_151, blocks_151, nu_n, p=p_val, kappa=kap)
        cl_sc = eval_clash(bins, r_grid, M_bar, nu_n, x0, p=p_val, kappa=kap, self_consistent=True)
        cl_nfw = eval_clash(bins, r_grid, M_bar, nu_n, x0, p=p_val, kappa=kap, self_consistent=False)
        r_res = []
        for rr in rex:
            u = (rr["phi_bg"] / x0) ** p_val
            ae = A0_SI * (1.0 + u) / (1.0 + u / kap) if kap is not None else A0_SI * (1.0 + u)
            r_res.append(math.log10(rr["g_obs"]) - math.log10(rr["g_bar"] * nu_exp(rr["g_bar"] / ae, nu_n)))
        rex_rms = math.sqrt(sum(d * d for d in r_res) / len(r_res))
        print(f"{label:34s} | {x0*1e5:8.3f} | {c2r_151:7.3f} | {cl_sc['chi2_13']:7.2f} | {cl_nfw['chi2_13']:7.2f} | {cl_sc['M_over_MNFW_R200']:9.3f} | {rex_rms:7.4f}")
        out_rows.append({
            "label": label, "nu_n": nu_n, "p": p_val, "kappa": kap, "x0": x0,
            "fit151_chi2_red": c2r_151, "clash_sc_baryons_only": cl_sc,
            "clash_nfw_reference": cl_nfw, "rexcess_rms_dex": rex_rms,
        })

    out = {
        "experiment": "61_noclash_151_truly_blind_audit",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "n_calibration": 151,
        "clash_overlap_count": 0,
        "results": out_rows,
    }
    out_path = os.path.join(REPO_ROOT, "results", "61_noclash_151_truly_blind_audit.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
