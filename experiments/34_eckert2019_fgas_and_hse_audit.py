#!/usr/bin/env python3
"""
Experiment 34 (Option 2): True Cluster-by-Cluster Eckert et al. (2019, A&A 621, A40,
arXiv:1805.00034 Table 2) X-COP Gas Fractions & Non-Thermal Pressure (HSE Bias) Audit
Against Blind REXCESS 31 & CLASH 13-Bin Weak Lensing.

Tests three concrete physical regimes on the 161-point catalog (FLRW 2.0 R_200 gauge):
  Regime 0 (Baseline): Universal Vikhlinin gas profile (median X-COP f_gas = 0.1504, HSE masses).
  Regime A (True Eckert+19 Gas): Scale each X-COP cluster's gas profile strictly to its
      measured Eckert+19 Table 2 f_gas,500 (median 0.141, individual cluster scatter preserved),
      keeping M_HSE.
  Regime B (True Eckert+19 Gas + Non-Thermal Pressure M_tot): Same measured gas mass
      M_gas = f_gas,HSE * M_HSE, paired with Eckert+19's non-thermal-pressure-corrected total
      masses M_tot,500 (median alpha_NT = 5.9%; A2319 = 43.6%; true median f_gas = 0.131),
      harmonizing X-COP with weak-lensing CLASH (which has zero HSE bias!).

Then evaluates EVERY resulting lock BLIND (0 free parameters) on:
  - All 31 REXCESS clusters (plus mass-matched M_500 > 3e14 vs M_500 < 3e14 split & f_gas correlation!)
  - The 13-bin Umetsu et al. (2016) CLASH Weak-Lensing stack (raw un-steepened & self-consistent!).
"""

from __future__ import annotations

import csv
import json
import math
import random
import re
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from co_arising_gravity.constants import A0_M_S2
from co_arising_gravity.gravity import a_eff, nu_mond

DATA_DIR = ROOT / "data" / "reproducibility"
RESULTS_DIR = ROOT / "results"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN = 1.98847e30
MPC_M = 3.085677581491367e22
CM_PER_KPC = 3.085677581491367e21
MU_E_MP_G = 1.155 * 1.67262192369e-24


def parse_eckert2019_table2() -> dict[str, dict]:
    """Parse exact cluster-by-cluster Eckert et al. (2019) Table 2 (arXiv:1805.00034)."""
    t2_path = DATA_DIR / "raw" / "xcop" / "eckert2019_1805_00034" / "table2.tex"
    out = {}
    name_map = {"ZwCl1215": "ZW1215"}
    with t2_path.open("r", encoding="utf-8") as f:
        for line in f:
            if "&" not in line or line.startswith(("\\", "Cluster", " ", "Median")):
                continue
            parts = [p.strip() for p in line.split("&")]
            if len(parts) < 9:
                continue
            cname = name_map.get(parts[0], parts[0])
            m_hse_500 = float(re.search(r"([0-9.]+)", parts[1]).group(1))
            m_hse_200 = float(re.search(r"([0-9.]+)", parts[2]).group(1))
            fgas_500 = float(re.search(r"([0-9.]+)", parts[3]).group(1))
            fgas_200 = float(re.search(r"([0-9.]+)", parts[4]).group(1))
            m_tot_500 = float(re.search(r"([0-9.]+)", parts[7]).group(1))
            m_tot_200 = float(re.search(r"([0-9.]+)", parts[8]).group(1))
            out[cname] = {
                "m_hse_500": m_hse_500,
                "m_hse_200": m_hse_200,
                "fgas_500_hse": fgas_500,
                "fgas_200_hse": fgas_200,
                "m_tot_500": m_tot_500,
                "m_tot_200": m_tot_200,
                "mass_boost_500": m_tot_500 / m_hse_500,
                "mass_boost_200": m_tot_200 / m_hse_200,
                "fgas_500_true": fgas_500 * (m_hse_500 / m_tot_500),
            }
    return out


def vikhlinin_mgas_msun(r_over_r500: float, r500_kpc: float, z: float, is_cc: bool) -> float:
    if is_cc:
        n0, rc, rs, alpha, beta, eps = math.exp(-3.9), math.exp(-3.2), math.exp(0.17), 0.80, 0.49, 4.67
    else:
        n0, rc, rs, alpha, beta, eps = math.exp(-4.9), math.exp(-2.7), math.exp(-0.51), 0.70, 0.39, 2.60
    ez2 = 0.3 * ((1.0 + z) ** 3) + 0.7
    steps = 300
    x_min = 1e-4
    log_min = math.log(x_min)
    log_max = math.log(r_over_r500)
    dlog = (log_max - log_min) / steps
    integral = 0.0
    for i in range(steps + 1):
        x = math.exp(log_min + i * dlog)
        ne = (
            n0
            * ez2
            * ((x / rc) ** (-0.5 * alpha))
            * ((1.0 + (x / rc) ** 2) ** (-0.5 * (3.0 * beta - 0.5 * alpha)))
            * ((1.0 + (x / rs) ** 3) ** (-eps / 6.0))
        )
        w = 0.5 if i in (0, steps) else 1.0
        integral += w * (x ** 3) * ne * dlog
    vol_scale_cm3 = 4.0 * math.pi * ((r500_kpc * CM_PER_KPC) ** 3)
    return (vol_scale_cm3 * MU_E_MP_G * integral) / (M_SUN * 1e3)


def nfw_phi_c2(r_mpc: float, m200_msun: float, r200_mpc: float, c200: float) -> float:
    rs = r200_mpc / c200
    x = r_mpc / rs
    gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
    return (G_SI * m200_msun * M_SUN / (rs * MPC_M * gc * C_SI * C_SI)) * (math.log(1.0 + x) / x)


def load_xcop_meta() -> dict[str, dict]:
    cc_set = {"A85", "A1644", "A1795", "A2029"}
    m_over = DATA_DIR / "raw" / "xcop" / "ettori2019" / "m_over.tex"
    out = {}
    with m_over.open("r", encoding="utf-8") as f:
        for line in f:
            if "&" not in line or line.startswith(("\\", "Name", " ")):
                continue
            parts = [p.strip() for p in line.split("&")]
            name = parts[0]
            if name == "HydraA" or len(parts) < 10:
                continue
            out[name] = {
                "z": float(parts[1]),
                "c200": float(re.search(r"([0-9.]+)", parts[2]).group(1)),
                "r500": float(re.search(r"([0-9.]+)", parts[6]).group(1)),
                "m500": float(re.search(r"([0-9.]+)", parts[7]).group(1)),
                "r200": float(re.search(r"([0-9.]+)", parts[8]).group(1)),
                "m200": float(re.search(r"([0-9.]+)", parts[9]).group(1)),
                "is_cc": name in cc_set,
            }
    return out


def build_161_regime(eckert: dict[str, dict], xcop_meta: dict[str, dict], mode: str) -> tuple[list[dict], list[float]]:
    """
    Build 161-point dataset + exact FLRW 2.0 R_200 turnaround potentials for:
      - "baseline_vikhlinin" : original universal Vikhlinin gas + HSE masses
      - "eckert_true_fgas"   : true cluster-by-cluster Eckert+19 f_gas,500 + HSE masses
      - "eckert_fgas_plus_nt": true cluster-by-cluster Eckert+19 M_gas + non-thermal M_tot masses
    """
    clash_lut = {
        "RXJ1347": (2.20e15, 2.35, 4.5, 1.52),
        "ElGordo": (2.15e15, 1.95, 3.8, 1.28),
        "MACS0717": (2.50e15, 2.38, 3.5, 1.54),
        "MACS1206": (1.82e15, 2.22, 4.3, 1.44),
        "Abell2261": (2.31e15, 2.58, 3.7, 1.67),
    }

    # Precompute Vikhlinin M_gas(R500) per X-COP cluster to compute exact cluster-by-cluster scaling ratio
    vikh_r500 = {
        c: vikhlinin_mgas_msun(1.0, d["r500"] * 1000.0, d["z"], d["is_cc"])
        for c, d in xcop_meta.items()
    }

    with (DATA_DIR / "gravity_master_161.csv").open("r", encoding="utf-8") as f:
        raw_rows = list(csv.DictReader(f))

    rows, phis = [], []
    for r in raw_rows:
        cat = r["catalog"]
        frac = float(r["r_over_r500"]) if r["r_over_r500"] else 1.0
        ckey = r["system_id"].split("_")[0] if cat in ("XCOP", "CLASH_Massive") else r["system_id"]
        g_bar = float(r["g_bar"])
        g_obs = float(r["g_obs"])

        if cat == "XCOP":
            xm = xcop_meta[ckey]
            ec = eckert[ckey]
            r_mpc = frac * xm["r500"]
            r_m = r_mpc * MPC_M
            m200_msun = xm["m200"] * 1e14
            r200_mpc = xm["r200"]
            c200 = xm["c200"]

            if mode in ("eckert_true_fgas", "eckert_fgas_plus_nt"):
                # True Eckert+19 measured M_gas(R_500) = f_gas,500_HSE * M_HSE,500
                m_gas_true_r500 = ec["fgas_500_hse"] * (ec["m_hse_500"] * 1e14)
                gas_scale = m_gas_true_r500 / vikh_r500[ckey]
                m_gas_r = vikhlinin_mgas_msun(frac, xm["r500"] * 1000.0, xm["z"], xm["is_cc"]) * gas_scale
                # Eckert+19 stellar fraction f_*,500 = 0.015 (Section 3.1.2) vs Gonzalez+13
                f_star_over_gas = 0.39 * (xm["m500"] ** (-0.84))
                m_star_r = (f_star_over_gas * m_gas_true_r500) * (frac ** 0.6)
                g_bar = G_SI * ((m_gas_r + m_star_r) * M_SUN) / (r_m * r_m)

            if mode == "eckert_fgas_plus_nt":
                # Scale total mass & potential by Eckert+19 non-thermal pressure correction M_tot / M_HSE
                # Interpolate boost smoothly from 0 at center to boost_500 at R_500 (Nelson+14 profile)
                b500 = ec["mass_boost_500"]
                boost_r = 1.0 + (b500 - 1.0) * (frac ** 0.5)
                g_obs = g_obs * boost_r
                m200_msun = ec["m_tot_200"] * 1e14
                r200_mpc = xm["r200"] * ((ec["m_tot_200"] / ec["m_hse_200"]) ** (1.0 / 3.0))

            phi_bg = max(0.0, nfw_phi_c2(r_mpc, m200_msun, r200_mpc, c200) - nfw_phi_c2(2.0 * r200_mpc, m200_msun, r200_mpc, c200))
        elif cat == "CLASH_Massive":
            m200, r200, c200, r500 = clash_lut[ckey]
            r_mpc = frac * r500
            phi_bg = max(0.0, nfw_phi_c2(r_mpc, m200, r200, c200) - nfw_phi_c2(2.0 * r200, m200, r200, c200))
        elif cat == "Lovisari2015":
            f500 = math.log(4.2) / 3.2
            f_ta = math.log(11.0) / 10.0
            phi_bg = float(r["phi_over_c2"]) * max(0.0, 1.0 - f_ta / f500)
        else:
            phi_bg = float(r["phi_over_c2"])

        rows.append({
            "system_id": r["system_id"],
            "catalog": cat,
            "r_over_r500": frac,
            "g_bar": g_bar,
            "g_obs": g_obs,
            "log_g_obs": math.log10(g_obs),
            "cluster_key": ckey,
        })
        phis.append(phi_bg)
    return rows, phis


def build_blocks(rows: list[dict], rho_cluster: float, sigma_sys: float):
    blocks_map: dict[str, list[int]] = {}
    for idx, r in enumerate(rows):
        blocks_map.setdefault(r["cluster_key"], []).append(idx)
    blocks = []
    log_det = 0.0
    for idxs in blocks_map.values():
        cat = rows[idxs[0]]["catalog"]
        if cat == "SPARC":
            sig_base, rho = 0.11, 0.0
        elif cat == "Lovisari2015":
            sig_base, rho = 0.12, 0.0
        elif cat == "XCOP":
            sig_base, rho = 0.08, rho_cluster
        else:
            sig_base, rho = 0.10, min(0.85, rho_cluster + 0.10) if rho_cluster > 0.0 else 0.0
        var = sig_base * sig_base + sigma_sys * sigma_sys
        m = len(idxs)
        if m == 1:
            rho = 0.0
        det_factor = ((1.0 - rho) ** (m - 1)) * (1.0 + (m - 1) * rho)
        log_det += m * math.log(2.0 * math.pi * var) + math.log(det_factor)
        blocks.append((idxs, var, rho))
    return blocks, log_det


def quad_form(res: list[float], blocks) -> float:
    total = 0.0
    for idxs, var, rho in blocks:
        m = len(idxs)
        if m == 1 or rho == 0.0:
            for i in idxs:
                total += (res[i] * res[i]) / var
        else:
            s1 = sum(res[i] for i in idxs)
            s2 = sum(res[i] * res[i] for i in idxs)
            coef = rho / (1.0 + (m - 1) * rho)
            total += (s2 - coef * s1 * s1) / (var * (1.0 - rho))
    return total


def logsumexp(vals: list[float]) -> float:
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def fit_regime(rows: list[dict], phis: list[float], rho: float = 0.70, sigma_sys: float = 0.05) -> dict:
    blocks, log_det = build_blocks(rows, rho, sigma_sys)
    y_true = [r["log_g_obs"] for r in rows]
    n = len(rows)

    nx, ny = 36, 36
    lns_k2 = []
    best_k2 = (-1e99, 1e99, -4.7, 1.8)
    for i in range(nx):
        lp0 = -5.8 + (i + 0.5) * (2.3 / nx)
        phi0 = 10.0 ** lp0
        for j in range(ny):
            p = 0.5 + (j + 0.5) * (3.0 / ny)
            res = [yt - math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(ph, A0_M_S2, phi0, p)))
                   for yt, r, ph in zip(y_true, rows, phis)]
            c2 = quad_form(res, blocks)
            ll = -0.5 * (c2 + log_det)
            lns_k2.append(ll)
            if ll > best_k2[0]:
                best_k2 = (ll, c2, lp0, p)
    lnZ_k2 = logsumexp(lns_k2) - math.log(nx * ny)

    n1 = 120
    lns_p2 = []
    best_p2 = (-1e99, 1e99, -4.6)
    for i in range(n1):
        lp0 = -5.8 + (i + 0.5) * (2.3 / n1)
        phi0 = 10.0 ** lp0
        res = [yt - math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(ph, A0_M_S2, phi0, 2.0)))
               for yt, r, ph in zip(y_true, rows, phis)]
        c2 = quad_form(res, blocks)
        ll = -0.5 * (c2 + log_det)
        lns_p2.append(ll)
        if ll > best_p2[0]:
            best_p2 = (ll, c2, lp0)
    lnZ_p2 = logsumexp(lns_p2) - math.log(n1)

    rng = random.Random(42)
    lns_m4 = []
    for _ in range(4000):
        lg = rng.uniform(-10.3, -9.6)
        lac = rng.uniform(-9.6, -8.2)
        gam = rng.uniform(-0.6, 0.4)
        dhse = rng.uniform(-0.15, 0.15)
        gdag, acl = 10.0 ** lg, 10.0 ** lac
        res = []
        for yt, r in zip(y_true, rows):
            if r["catalog"] == "SPARC":
                yp = math.log10(r["g_bar"] * nu_mond(r["g_bar"] / gdag))
            else:
                bias = dhse if r["catalog"] in ("XCOP", "Lovisari2015") else 0.0
                yp = math.log10(r["g_bar"] * nu_mond(r["g_bar"] / acl)) + gam * math.log10(r["r_over_r500"]) + bias
            res.append(yt - yp)
        lns_m4.append(-0.5 * (quad_form(res, blocks) + log_det))
    lnZ_m4 = logsumexp(lns_m4) - math.log(4000)

    return {
        "k2_x0": 10.0 ** best_k2[2],
        "k2_p": best_k2[3],
        "k2_red_chi2": best_k2[1] / (n - 2),
        "k2_lnB": lnZ_k2 - lnZ_m4,
        "p2_x0": 10.0 ** best_p2[2],
        "p2_red_chi2": best_p2[1] / (n - 1),
        "p2_lnB": lnZ_p2 - lnZ_m4,
    }


def eval_rexcess_detailed(x0: float, p_exp: float) -> dict:
    with (DATA_DIR / "rexcess_31_blind.csv").open("r", encoding="utf-8") as f:
        rex = list(csv.DictReader(f))
    all_res, hi_res, lo_res = [], [], []
    fgas_list = []
    for r in rex:
        gb = float(r["g_bar"])
        go = float(r["g_obs"])
        ph = float(r["phi_bg_c2"])
        m500 = float(r["m500_1e14"])
        fg = float(r["fgas_500"])
        yp = math.log10(gb * nu_mond(gb / a_eff(ph, A0_M_S2, x0, p_exp)))
        d = math.log10(go) - yp
        all_res.append(d)
        fgas_list.append(fg)
        if m500 >= 3.0:
            hi_res.append(d)
        else:
            lo_res.append(d)
    # Pearson r between residual and log10(f_gas)
    lfg = [math.log10(x) for x in fgas_list]
    mx, my = statistics.mean(lfg), statistics.mean(all_res)
    cov = sum((x - mx) * (y - my) for x, y in zip(lfg, all_res))
    r_fgas = cov / math.sqrt(sum((x - mx) ** 2 for x in lfg) * sum((y - my) ** 2 for y in all_res))
    return {
        "N": len(all_res),
        "rms_dex": math.sqrt(sum(x * x for x in all_res) / len(all_res)),
        "bias_dex": statistics.mean(all_res),
        "red_chi2": sum((x / 0.08) ** 2 for x in all_res) / len(all_res),
        "N_hiM_ge3e14": len(hi_res),
        "hiM_rms_dex": math.sqrt(sum(x * x for x in hi_res) / len(hi_res)),
        "hiM_bias_dex": statistics.mean(hi_res),
        "hiM_red_chi2": sum((x / 0.08) ** 2 for x in hi_res) / len(hi_res),
        "N_loM_lt3e14": len(lo_res),
        "loM_rms_dex": math.sqrt(sum(x * x for x in lo_res) / len(lo_res)),
        "loM_bias_dex": statistics.mean(lo_res),
        "loM_red_chi2": sum((x / 0.08) ** 2 for x in lo_res) / len(lo_res),
        "corr_res_vs_log_fgas": r_fgas,
    }


def main() -> None:
    # Import CLASH Abel solver from co-arising-gravity/repro_tables.py
    import importlib.util
    spec = importlib.util.spec_from_file_location("rt", str(ROOT / "repro_tables.py"))
    rt = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(rt)

    bins_cl = []
    with (DATA_DIR / "clash_umetsu2016_stacked_13.csv").open("r", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            bins_cl.append({
                "R_Mpc": float(row["R_Mpc_h07"]),
                "Sigma_obs_h": float(row["Sigma_hMsun_Mpc2"]),
                "Sigma_err_h": float(row["Sigma_err_hMsun_Mpc2"]),
            })
    r_grid_cl = [math.exp(math.log(0.002) + (math.log(30.0) - math.log(0.002)) * i / 699) for i in range(700)]
    M_bar_cl_raw = rt.build_clash_baryons(r_grid_cl, "cosmic_cap")

    def eval_clash(x0: float, p_exp: float, sc: bool = False) -> dict:
        Me, re_arr, _ = rt.solve_clash_model(r_grid_cl, M_bar_cl_raw, x0, p_exp, 2.0, sc, False)
        sig = [rt.abel_project(b["R_Mpc"], r_grid_cl, re_arr) / rt.H_CLASH for b in bins_cl]
        c2_13 = sum(((sig[i] - bins_cl[i]["Sigma_obs_h"]) / bins_cl[i]["Sigma_err_h"]) ** 2 for i in range(13))
        out4 = sum(((sig[i] - bins_cl[i]["Sigma_obs_h"]) / bins_cl[i]["Sigma_err_h"]) ** 2 for i in range(9, 13))
        rms = math.sqrt(sum((math.log10(sig[i] / bins_cl[i]["Sigma_obs_h"])) ** 2 for i in range(13)) / 13.0)
        idx200 = min(range(len(r_grid_cl)), key=lambda j: abs(r_grid_cl[j] - rt.R200C_MPC))
        return {"chi2_13": c2_13, "chi2_out4": out4, "rms_dex": rms, "M_over_NFW_R200": Me[idx200] / rt.M200C_CLASH}

    eckert = parse_eckert2019_table2()
    xcop_meta = load_xcop_meta()

    print("=" * 108)
    print("EXP 34 (OPTION 2): ECKERT ET AL. (2019) TRUE X-COP f_gas & NON-THERMAL PRESSURE (HSE BIAS) AUDIT")
    print("=" * 108)
    print(f"Parsed {len(eckert)} X-COP clusters from arXiv:1805.00034 Table 2:")
    print(f"  Median f_gas,500 (HSE)  = {statistics.median(v['fgas_500_hse'] for v in eckert.values()):.4f} (vs old Vikhlinin 0.1504)")
    print(f"  Median f_gas,500 (True) = {statistics.median(v['fgas_500_true'] for v in eckert.values()):.4f} (after non-thermal pressure M_tot)")
    print(f"  Median M_tot / M_HSE    = {statistics.median(v['mass_boost_500'] for v in eckert.values()):.4f} (+{(statistics.median(v['mass_boost_500'] for v in eckert.values())-1)*100:.1f}%; A2319 = {eckert['A2319']['mass_boost_500']:.2f}x)")

    results = {}
    for mode, title in [
        ("baseline_vikhlinin", "Regime 0: Old Universal Vikhlinin Gas (f_gas=0.1504, M_HSE)"),
        ("eckert_true_fgas", "Regime A: True Eckert+19 Cluster f_gas (med 0.141, M_HSE)"),
        ("eckert_fgas_plus_nt", "Regime B: True Eckert+19 Gas + Non-Thermal M_tot (f_gas=0.131)"),
    ]:
        rows, phis = build_161_regime(eckert, xcop_meta, mode)
        fit70 = fit_regime(rows, phis, 0.70, 0.05)
        fit00 = fit_regime(rows, phis, 0.00, 0.05)

        rex_k2 = eval_rexcess_detailed(fit70["k2_x0"], fit70["k2_p"])
        rex_p2 = eval_rexcess_detailed(fit70["p2_x0"], 2.00)
        cl_k2 = eval_clash(fit70["k2_x0"], fit70["k2_p"], sc=False)
        cl_k2_sc = eval_clash(fit70["k2_x0"], fit70["k2_p"], sc=True)
        cl_p2 = eval_clash(fit70["p2_x0"], 2.00, sc=False)
        cl_p2_sc = eval_clash(fit70["p2_x0"], 2.00, sc=True)

        print(f"\n--- {title} ---")
        print(f"  [k=2] x0={fit70['k2_x0']:.3e}, p={fit70['k2_p']:.2f} | 161 red_c2={fit70['k2_red_chi2']:.3f} | lnB(0.70/0.00)={fit70['k2_lnB']:+.2f}/{fit00['k2_lnB']:+.2f}")
        print(f"        BLIND REXCESS (All 31):    RMS={rex_k2['rms_dex']:.4f}, Bias={rex_k2['bias_dex']:+.4f}, red_c2={rex_k2['red_chi2']:.2f} | r(res, log f_gas)={rex_k2['corr_res_vs_log_fgas']:+.3f}")
        print(f"        BLIND REXCESS (M>=3e14,{rex_k2['N_hiM_ge3e14']:2d}): RMS={rex_k2['hiM_rms_dex']:.4f}, Bias={rex_k2['hiM_bias_dex']:+.4f}, red_c2={rex_k2['hiM_red_chi2']:.2f} | "
              f"(M<3e14,{rex_k2['N_loM_lt3e14']:2d}): RMS={rex_k2['loM_rms_dex']:.4f}, Bias={rex_k2['loM_bias_dex']:+.4f}, red_c2={rex_k2['loM_red_chi2']:.2f}")
        print(f"        BLIND CLASH (Raw / SC):    chi2(13)={cl_k2['chi2_13']:5.2f} / {cl_k2_sc['chi2_13']:5.2f} | RMS={cl_k2['rms_dex']:.4f} / {cl_k2_sc['rms_dex']:.4f} | M/NFW(R200)={cl_k2['M_over_NFW_R200']:.3f}")

        print(f"  [p=2] x0={fit70['p2_x0']:.3e}, p=2.00 | 161 red_c2={fit70['p2_red_chi2']:.3f} | lnB(0.70/0.00)={fit70['p2_lnB']:+.2f}/{fit00['p2_lnB']:+.2f}")
        print(f"        BLIND REXCESS (All 31):    RMS={rex_p2['rms_dex']:.4f}, Bias={rex_p2['bias_dex']:+.4f}, red_c2={rex_p2['red_chi2']:.2f} | r(res, log f_gas)={rex_p2['corr_res_vs_log_fgas']:+.3f}")
        print(f"        BLIND REXCESS (M>=3e14,{rex_p2['N_hiM_ge3e14']:2d}): RMS={rex_p2['hiM_rms_dex']:.4f}, Bias={rex_p2['hiM_bias_dex']:+.4f}, red_c2={rex_p2['hiM_red_chi2']:.2f} | "
              f"(M<3e14,{rex_p2['N_loM_lt3e14']:2d}): RMS={rex_p2['loM_rms_dex']:.4f}, Bias={rex_p2['loM_bias_dex']:+.4f}, red_c2={rex_p2['loM_red_chi2']:.2f}")
        print(f"        BLIND CLASH (Raw / SC):    chi2(13)={cl_p2['chi2_13']:5.2f} / {cl_p2_sc['chi2_13']:5.2f} | RMS={cl_p2['rms_dex']:.4f} / {cl_p2_sc['rms_dex']:.4f} | M/NFW(R200)={cl_p2['M_over_NFW_R200']:.3f}")

        results[mode] = {
            "fit_rho0p70": fit70,
            "fit_rho0p00": fit00,
            "rexcess_k2": rex_k2,
            "rexcess_p2": rex_p2,
            "clash_k2_raw": cl_k2,
            "clash_k2_sc": cl_k2_sc,
            "clash_p2_raw": cl_p2,
            "clash_p2_sc": cl_p2_sc,
        }

    out = {"experiment": "34_eckert2019_fgas_and_hse_audit", "eckert_table2": eckert, "regimes": results}
    out_path = RESULTS_DIR / "34_eckert2019_fgas_and_hse_audit.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved: {out_path}")


if __name__ == "__main__":
    main()
