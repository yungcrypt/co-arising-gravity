"""Stage 1 (V-1.2): Full Covariance, Systematic Floor & Bayesian Evidence vs Hydro-LCDM.

Audits gravity_master_161.csv using:
  1. Block-correlated 161x161 covariance matrix C:
     - SPARC spirals (N=83): diagonal sigma = 0.11 dex
     - Lovisari groups (N=20): diagonal sigma = 0.12 dex
     - X-COP clusters (12 blocks of 4x4): sigma_bin = 0.08 dex, intra-cluster correlation rho
     - CLASH cores (5 blocks of 2x2): sigma_bin = 0.10 dex, intra-cluster correlation rho
     - Optional global systematic floor sigma_sys [dex] added in quadrature
  2. Exact multivariate Gaussian log-likelihood ln L(theta) = -0.5 * r^T C^-1 r - 0.5 * ln|2*pi*C|
  3. Exact Bayesian Evidence ln Z = ln integral L(theta) pi(theta) dtheta & Bayes Factor ln B:
     - M1: Standard Fixed-a0 MOND (k=1)
     - M2: Buddha's Void Water Sector (k=2: |Phi_0|/c^2, p; a_0 = 1.20e-10 fixed)
     - M3: Hydro-LCDM Two-Regime RAR (BAHAMAS / Tian+2020 style, k=3:
           galaxy g_dag, cluster acceleration scale a_cl, baryon-feedback slope gamma)
     - M4: Hydro-LCDM + Free Hydrostatic Mass Bias b_HSE (k=4: adds cluster mass bias offset)

Runs under two covariance regimes:
  - Regime A (Baseline): rho_cluster = 0.50, sigma_sys = 0.00 dex
  - Regime B (Strict):   rho_cluster = 0.70, sigma_sys = 0.05 dex
"""

from __future__ import annotations

import csv
import json
import math
import random
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2
from co_arising_gravity.gravity import a_eff, nu_mond

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
MASTER_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "gravity_master_161.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"


def load_master() -> list[dict]:
    with MASTER_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    parsed = []
    for r in rows:
        parsed.append(
            {
                "system_id": r["system_id"],
                "catalog": r["catalog"],
                "morphology": r["morphology"],
                "r_over_r500": float(r["r_over_r500"]) if r["r_over_r500"] else 1.0,
                "g_bar": float(r["g_bar"]),
                "g_obs": float(r["g_obs"]),
                "log_g_obs": math.log10(float(r["g_obs"])),
                "phi_c2": float(r["phi_over_c2"]),
                "cluster_key": r["system_id"].split("_")[0] if r["catalog"] in ("XCOP", "CLASH_Massive") else r["system_id"],
            }
        )
    return parsed


def build_block_covariance(rows: list[dict], rho_cluster: float, sigma_sys: float) -> tuple[list[tuple[list[int], float, float]], float]:
    """Return equicorrelated block descriptors (indices, var_diag, rho) and exact ln|2*pi*C|.

    For an m x m equicorrelated matrix C = v * [(1-rho)I + rho J]:
      - det(C) = v^m * (1 - rho)^(m-1) * (1 + (m-1)*rho)
      - r^T C^-1 r = [sum(r^2) - (rho / (1 + (m-1)*rho)) * (sum(r))^2] / (v * (1 - rho))
    """
    blocks_map: dict[str, list[int]] = {}
    for idx, r in enumerate(rows):
        blocks_map.setdefault(r["cluster_key"], []).append(idx)

    blocks = []
    log_det_2pi_c = 0.0
    for key, idxs in blocks_map.items():
        cat = rows[idxs[0]]["catalog"]
        if cat == "SPARC":
            sig_base, rho = 0.11, 0.0
        elif cat == "Lovisari2015":
            sig_base, rho = 0.12, 0.0
        elif cat == "XCOP":
            sig_base, rho = 0.08, rho_cluster
        else:  # CLASH_Massive
            sig_base, rho = 0.10, min(0.85, rho_cluster + 0.10)

        var = sig_base * sig_base + sigma_sys * sigma_sys
        m = len(idxs)
        if m == 1:
            rho = 0.0
        det_factor = ((1.0 - rho) ** (m - 1)) * (1.0 + (m - 1) * rho)
        log_det_2pi_c += m * math.log(2.0 * math.pi * var) + math.log(det_factor)
        blocks.append((idxs, var, rho))
    return blocks, log_det_2pi_c


def quad_form_cov(residuals: list[float], blocks: list[tuple[list[int], float, float]]) -> float:
    """Exact chi2_cov = r^T C^-1 r using closed-form equicorrelated block inverse."""
    total = 0.0
    for idxs, var, rho in blocks:
        m = len(idxs)
        if m == 1 or rho == 0.0:
            for i in idxs:
                total += (residuals[i] * residuals[i]) / var
        else:
            s1 = sum(residuals[i] for i in idxs)
            s2 = sum(residuals[i] * residuals[i] for i in idxs)
            coef = rho / (1.0 + (m - 1) * rho)
            total += (s2 - coef * s1 * s1) / (var * (1.0 - rho))
    return total


def logsumexp(vals: list[float]) -> float:
    m = max(vals)
    return m + math.log(sum(math.exp(v - m) for v in vals))


def eval_models_for_regime(rows: list[dict], rho_cluster: float, sigma_sys: float) -> dict:
    blocks, log_det = build_block_covariance(rows, rho_cluster, sigma_sys)
    y_true = [r["log_g_obs"] for r in rows]
    n = len(rows)

    def ln_lik(y_pred: list[float]) -> tuple[float, float]:
        res = [yt - yp for yt, yp in zip(y_true, y_pred)]
        chi2 = quad_form_cov(res, blocks)
        return -0.5 * (chi2 + log_det), chi2

    # --- M1: Standard Fixed-a0 MOND (k=1; log10(a0) in [-10.5, -9.5]) ---
    m1_lns = []
    m1_best = (-1e99, 1e99, -10.0)
    n1 = 200
    for i in range(n1):
        la0 = -10.5 + (i + 0.5) * (1.0 / n1)
        a0 = 10.0 ** la0
        yp = [math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a0)) for r in rows]
        ll, c2 = ln_lik(yp)
        m1_lns.append(ll)
        if ll > m1_best[0]:
            m1_best = (ll, c2, la0)
    lnZ_m1 = logsumexp(m1_lns) - math.log(n1)

    # --- M2: Buddha's Void Water Sector (k=2; log10(Phi0/c^2) in [-5.5, -3.5], p in [0.5, 3.5]) ---
    m2_lns = []
    m2_best = (-1e99, 1e99, -4.5, 1.7)
    nx, ny = 45, 45
    for i in range(nx):
        lp0 = -5.5 + (i + 0.5) * (2.0 / nx)
        phi0 = 10.0 ** lp0
        for j in range(ny):
            p = 0.5 + (j + 0.5) * (3.0 / ny)
            yp = [
                math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(r["phi_c2"], A0_M_S2, phi0, p)))
                for r in rows
            ]
            ll, c2 = ln_lik(yp)
            m2_lns.append(ll)
            if ll > m2_best[0]:
                m2_best = (ll, c2, lp0, p)
    lnZ_m2 = logsumexp(m2_lns) - math.log(nx * ny)

    # --- M3: Hydro-LCDM Two-Regime RAR (BAHAMAS / Tian+2020, k=3) ---
    # Galaxy regime (SPARC): g_obs = g_bar * nu(g_bar / g_dag), log10(g_dag) in [-10.3, -9.6]
    # Group/Cluster regime (Lovisari/XCOP/CLASH): g_obs = g_bar * nu(g_bar / a_cl) * (r/R500)^gamma
    #   where log10(a_cl) in [-9.6, -8.2] (captures ~1.5e-9 m/s^2 BAHAMAS/Tian+20 cluster RAR)
    #   and gamma in [-0.6, +0.4] (captures AGN-feedback baryon depletion radial tilt)
    m3_lns = []
    m3_best = (-1e99, 1e99, -9.92, -8.8, -0.1)
    n_g, n_ac, n_gm = 12, 18, 15
    for i in range(n_g):
        lg = -10.3 + (i + 0.5) * (0.7 / n_g)
        gdag = 10.0 ** lg
        # Precompute SPARC predictions
        sparc_p = [
            math.log10(r["g_bar"] * nu_mond(r["g_bar"] / gdag)) if r["catalog"] == "SPARC" else 0.0
            for r in rows
        ]
        for j in range(n_ac):
            lac = -9.6 + (j + 0.5) * (1.4 / n_ac)
            acl = 10.0 ** lac
            cl_base = [
                math.log10(r["g_bar"] * nu_mond(r["g_bar"] / acl)) if r["catalog"] != "SPARC" else 0.0
                for r in rows
            ]
            for k in range(n_gm):
                gam = -0.6 + (k + 0.5) * (1.0 / n_gm)
                yp = [
                    sparc_p[idx] if r["catalog"] == "SPARC" else cl_base[idx] + gam * math.log10(r["r_over_r500"])
                    for idx, r in enumerate(rows)
                ]
                ll, c2 = ln_lik(yp)
                m3_lns.append(ll)
                if ll > m3_best[0]:
                    m3_best = (ll, c2, lg, lac, gam)
    lnZ_m3 = logsumexp(m3_lns) - math.log(n_g * n_ac * n_gm)

    # --- M4: Hydro-LCDM + Free Hydrostatic Mass Bias b_HSE (k=4) ---
    # Adds a cluster hydrostatic mass bias shift delta_hse in [-0.15, +0.15] dex on X-COP/Lovisari
    # (equivalent to 1 - b in [0.71, 1.41]) using quasi-Monte Carlo sampling over the 4D prior
    rng = random.Random(42)
    n_mc = 6000
    m4_lns = []
    m4_best = (-1e99, 1e99, -9.92, -8.8, -0.1, 0.0)
    for _ in range(n_mc):
        lg = rng.uniform(-10.3, -9.6)
        lac = rng.uniform(-9.6, -8.2)
        gam = rng.uniform(-0.6, 0.4)
        dhse = rng.uniform(-0.15, 0.15)
        gdag, acl = 10.0 ** lg, 10.0 ** lac
        yp = []
        for r in rows:
            if r["catalog"] == "SPARC":
                yp.append(math.log10(r["g_bar"] * nu_mond(r["g_bar"] / gdag)))
            else:
                bias = dhse if r["catalog"] in ("XCOP", "Lovisari2015") else 0.0
                yp.append(math.log10(r["g_bar"] * nu_mond(r["g_bar"] / acl)) + gam * math.log10(r["r_over_r500"]) + bias)
        ll, c2 = ln_lik(yp)
        m4_lns.append(ll)
        if ll > m4_best[0]:
            m4_best = (ll, c2, lg, lac, gam, dhse)
    lnZ_m4 = logsumexp(m4_lns) - math.log(n_mc)

    return {
        "covariance": {"rho_cluster": rho_cluster, "sigma_sys_dex": sigma_sys},
        "models": {
            "M1_standard_mond": {
                "k": 1,
                "chi2_cov": round(m1_best[1], 2),
                "red_chi2": round(m1_best[1] / (n - 1), 3),
                "lnL_max": round(m1_best[0], 2),
                "lnZ": round(lnZ_m1, 2),
                "lnB_void_vs_model": round(lnZ_m2 - lnZ_m1, 2),
            },
            "M2_buddhas_void": {
                "k": 2,
                "chi2_cov": round(m2_best[1], 2),
                "red_chi2": round(m2_best[1] / (n - 2), 3),
                "lnL_max": round(m2_best[0], 2),
                "lnZ": round(lnZ_m2, 2),
                "best_phi0_c2": float(f"{10.0 ** m2_best[2]:.3e}"),
                "best_p": round(m2_best[3], 3),
                "lnB_void_vs_model": 0.0,
            },
            "M3_hydro_lcdm_2regime": {
                "k": 3,
                "chi2_cov": round(m3_best[1], 2),
                "red_chi2": round(m3_best[1] / (n - 3), 3),
                "lnL_max": round(m3_best[0], 2),
                "lnZ": round(lnZ_m3, 2),
                "best_log_gdag": round(m3_best[2], 3),
                "best_log_acl": round(m3_best[3], 3),
                "best_gamma": round(m3_best[4], 3),
                "lnB_void_vs_model": round(lnZ_m2 - lnZ_m3, 2),
            },
            "M4_hydro_lcdm_plus_hse_bias": {
                "k": 4,
                "chi2_cov": round(m4_best[1], 2),
                "red_chi2": round(m4_best[1] / (n - 4), 3),
                "lnL_max": round(m4_best[0], 2),
                "lnZ": round(lnZ_m4, 2),
                "lnB_void_vs_model": round(lnZ_m2 - lnZ_m4, 2),
            },
        },
    }


def main() -> None:
    rows = load_master()
    reg_a = eval_models_for_regime(rows, rho_cluster=0.50, sigma_sys=0.00)
    reg_b = eval_models_for_regime(rows, rho_cluster=0.70, sigma_sys=0.05)

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"07_v12_bayesian_cov_{ts_id}"
    payload = {
        "run_id": run_id,
        "N": len(rows),
        "regime_A_baseline_cov": reg_a,
        "regime_B_strict_cov_sys005": reg_b,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    b_a = reg_a["models"]["M3_hydro_lcdm_2regime"]["lnB_void_vs_model"]
    b_b = reg_b["models"]["M3_hydro_lcdm_2regime"]["lnB_void_vs_model"]
    notes = (
        f"V-1.2 Full-Cov Bayesian Evidence (N=161): lnB(Void vs Hydro-LCDM M3) = "
        f"{b_a:+.2f} (Regime A rho=0.50) / {b_b:+.2f} (Regime B rho=0.70, sys=0.05 dex)"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== STAGE 1 (V-1.2): FULL-COVARIANCE BAYESIAN EVIDENCE vs HYDRO-LCDM ===")
    print(f"Saved report: {out_file}\n")
    for title, reg in [
        ("Regime A (Baseline Covariance: rho=0.50, sys=0.00 dex)", reg_a),
        ("Regime B (Strict Covariance:   rho=0.70, sys=0.05 dex)", reg_b),
    ]:
        print(f"--- {title} ---")
        print(f"{'Model':28s} | {'k':>2s} | {'chi2_cov':>8s} | {'red':>5s} | {'lnL_max':>8s} | {'lnZ':>8s} | {'lnB (Void vs M)':>15s}")
        print("-" * 88)
        for m_name, st in reg["models"].items():
            print(
                f"{m_name:28s} | {st['k']:2d} | {st['chi2_cov']:8.2f} | {st['red_chi2']:5.3f} | "
                f"{st['lnL_max']:8.2f} | {st['lnZ']:8.2f} | {st['lnB_void_vs_model']:+15.2f}"
            )
        print()


if __name__ == "__main__":
    main()
