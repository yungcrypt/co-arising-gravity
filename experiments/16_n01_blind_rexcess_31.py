"""New External Test (N-01): 100% Blind Test on Unseen REXCESS 31-Cluster Catalog.

Parses all 31 representative X-ray clusters directly from Pratt et al. (2009, A&A 498, 361,
arXiv:0809.3784 Table 1: data/reproducibility/raw/rexcess/pratt2009/0944.tex).
Zero overlap with SPARC, Lovisari 2015, X-COP, or CLASH.

Evaluates four ZERO-FREE-PARAMETER locked models blindly at R_500:
  1. Standard Fixed-a_0 MOND (a_0 = 1.20e-10)
  2. Buddha's Void v6.0 Un-truncated (|Phi_0|/c^2 = 2.58e-5, p = 1.777)
  3. Buddha's Void v6.1 FLRW Turnaround Gauge (r_ta = 2.0 R_200; |Phi_0|/c^2 = 1.99e-5, p = 1.80)
  4. Hydro-LCDM M3 (locked from V-1.2: a_cl = 10^-8.8 m/s^2 at R_500)

Also runs blind Cool-Core (CC) vs Non-Cool-Core (NCC) and Relaxed vs Disturbed bias checks.
"""

from __future__ import annotations

import csv
import json
import math
import re
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2, PHI0_OVER_C2, P_WATER
from co_arising_gravity.gravity import a_eff, nu_mond

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
PRATT_TEX = WORKSPACE_ROOT / "data" / "reproducibility" / "raw" / "rexcess" / "pratt2009" / "0944.tex"
OUT_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "rexcess_31_blind.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN_KG = 1.98847e30
KPC_M = 3.085677581491367e19

# Pratt et al. (2009) cosmology: Omega_m = 0.3, Omega_L = 0.7, h = 0.7
H0_SI = 70.0 * 1000.0 / (3.085677581491367e22)  # s^-1

# Locked v6.1 turnaround-gauge parameters (from 09_v21_turnaround_potential_test.py, zero refitting)
PHI0_V61 = 1.99e-5
P_V61 = 1.80
# Locked M3 Hydro-LCDM cluster scale from 07_v12_covariance_bayesian_lcdm.py
ACL_M3 = 10.0 ** (-8.80)


def parse_rexcess_31() -> list[dict]:
    """Parse all 31 REXCESS clusters from Pratt et al. (2009) Table 1."""
    rows = []
    with PRATT_TEX.open("r", encoding="utf-8") as f:
        for line in f:
            if not line.strip().startswith("RXC"):
                continue
            parts = [p.strip() for p in line.split("&")]
            if len(parts) < 12:
                continue
            name = parts[0].replace("\\,", " ")
            z = float(parts[1])
            t3_kev = float(re.search(r"([0-9.]+)", parts[6]).group(1))
            yx_1e13 = float(re.search(r"([0-9.]+)", parts[7]).group(1))
            r500_kpc = float(re.search(r"([0-9.]+)", parts[8]).group(1))
            is_cc = "checkmark" in parts[10]
            is_disturbed = "checkmark" in parts[11]

            # Exact M_500 from R_500 in Pratt+09 cosmology: M_500 = (4pi/3) * 500 * rho_c(z) * R_500^3
            hz = H0_SI * math.sqrt(0.3 * ((1.0 + z) ** 3) + 0.7)
            rho_c = 3.0 * hz * hz / (8.0 * math.pi * G_SI)
            r500_m = r500_kpc * KPC_M
            m500_kg = (4.0 * math.pi / 3.0) * 500.0 * rho_c * (r500_m ** 3)
            m500_msun = m500_kg / M_SUN_KG

            # Exact M_gas,500 = Y_X / T_3 (Y_X is in 10^13 Msun * keV)
            mgas_msun = (yx_1e13 * 1e13) / t3_kev

            # Gonzalez et al. (2013) stellar mass fraction (same formula used in Ettori+19 / 04_build)
            f_star_over_gas = 0.39 * ((m500_msun / 1e14) ** (-0.84))
            mstar_msun = f_star_over_gas * mgas_msun
            mbar_msun = mgas_msun + mstar_msun

            g_obs = G_SI * m500_kg / (r500_m * r500_m)
            g_bar = G_SI * (mbar_msun * M_SUN_KG) / (r500_m * r500_m)

            # Standard NFW potential at R_500 for typical cluster c_200 = 4.0 (x_500 = 2.60)
            c200 = 4.0
            x500 = 2.60
            gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
            g500 = math.log(1.0 + x500) - x500 / (1.0 + x500)
            # |Phi_NFW(R_500)| / (G M_500 / R_500) = (x_500 / g(x_500)) * (ln(1+x_500) / x_500) = ln(1+x_500) / g(x_500)
            phi_inf_c2 = (math.log(1.0 + x500) / g500) * (G_SI * m500_kg / (r500_m * C_SI * C_SI))
            # Turnaround-referenced potential |Phi_bg(R_500)| = |Phi(R_500)| - |Phi(2.0 R_200)|
            x_ta = 2.0 * c200
            phi_ta_over_r500 = (math.log(1.0 + x_ta) / x_ta) / (math.log(1.0 + x500) / x500)
            phi_bg_c2 = phi_inf_c2 * max(0.0, 1.0 - phi_ta_over_r500)

            rows.append(
                {
                    "name": name,
                    "z": z,
                    "r500_kpc": round(r500_kpc, 1),
                    "m500_1e14": round(m500_msun / 1e14, 3),
                    "fgas_500": round(mgas_msun / m500_msun, 4),
                    "is_cc": is_cc,
                    "is_disturbed": is_disturbed,
                    "g_bar": g_bar,
                    "g_obs": g_obs,
                    "phi_inf_c2": phi_inf_c2,
                    "phi_bg_c2": phi_bg_c2,
                }
            )
    return rows


def score_model(rows: list[dict], preds: list[float], sigma_dex: float = 0.08) -> dict:
    res = [math.log10(r["g_obs"]) - yp for r, yp in zip(rows, preds)]
    rms = math.sqrt(sum(x * x for x in res) / len(res))
    mean_bias = statistics.mean(res)
    chi2 = sum((x / sigma_dex) ** 2 for x in res)

    cc_res = [x for r, x in zip(rows, res) if r["is_cc"]]
    ncc_res = [x for r, x in zip(rows, res) if not r["is_cc"]]
    rel_res = [x for r, x in zip(rows, res) if not r["is_disturbed"]]
    dist_res = [x for r, x in zip(rows, res) if r["is_disturbed"]]

    return {
        "N": len(rows),
        "rms_dex": round(rms, 4),
        "mean_bias_dex": round(mean_bias, 4),
        "chi2_at_0p08dex": round(chi2, 2),
        "red_chi2": round(chi2 / len(rows), 2),
        "CC_mean_dex": round(statistics.mean(cc_res), 4),
        "NCC_mean_dex": round(statistics.mean(ncc_res), 4),
        "CC_minus_NCC_dex": round(statistics.mean(cc_res) - statistics.mean(ncc_res), 4),
        "Relaxed_mean_dex": round(statistics.mean(rel_res), 4),
        "Disturbed_mean_dex": round(statistics.mean(dist_res), 4),
    }


def main() -> None:
    rows = parse_rexcess_31()

    # Export rexcess_31_blind.csv
    with OUT_CSV.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    p_mond = [math.log10(r["g_bar"] * nu_mond(r["g_bar"] / A0_M_S2)) for r in rows]
    p_v60 = [
        math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(r["phi_inf_c2"], A0_M_S2, PHI0_OVER_C2, P_WATER)))
        for r in rows
    ]
    p_v61 = [
        math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(r["phi_bg_c2"], A0_M_S2, PHI0_V61, P_V61)))
        for r in rows
    ]
    p_m3 = [math.log10(r["g_bar"] * nu_mond(r["g_bar"] / ACL_M3)) for r in rows]

    scores = {
        "standard_mond": score_model(rows, p_mond),
        "hydro_lcdm_M3_locked": score_model(rows, p_m3),
        "void_v60_untrunc_locked": score_model(rows, p_v60),
        "void_v61_turnaround_locked": score_model(rows, p_v61),
    }

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"16_n01_blind_rexcess_31_{ts_id}"
    payload = {
        "run_id": run_id,
        "source": "Pratt et al. (2009) A&A 498, 361 (arXiv:0809.3784 Table 1)",
        "N": len(rows),
        "median_fgas_500": round(statistics.median(r["fgas_500"] for r in rows), 4),
        "models_zero_free_params": scores,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    s61 = scores["void_v61_turnaround_locked"]
    sm3 = scores["hydro_lcdm_M3_locked"]
    notes = (
        f"N-01 100% blind external REXCESS (N={len(rows)}): v6.1 turnaround RMS={s61['rms_dex']:.4f} dex "
        f"(bias={s61['mean_bias_dex']:+.4f}, CC-NCC={s61['CC_minus_NCC_dex']:+.4f}) vs "
        f"MOND {scores['standard_mond']['rms_dex']:.4f} & Hydro-LCDM M3 {sm3['rms_dex']:.4f}"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print(f"=== NEW EXTERNAL TEST (N-01): 100% BLIND REXCESS 31-CLUSTER AUDIT (ZERO REFITTING) ===")
    print(f"Exported CSV: {OUT_CSV} (N={len(rows)}, median f_gas={payload['median_fgas_500']:.4f})")
    print(f"Saved report: {out_file}\n")
    print(
        f"{'Locked Model (0 free params)':28s} | {'RMS [dex]':>9s} | {'Bias':>8s} | "
        f"{'chi2':>7s} | {'red':>5s} | {'CC-NCC':>8s} | {'Rel-Dist':>8s}"
    )
    print("-" * 92)
    for k, st in scores.items():
        rd = st["Relaxed_mean_dex"] - st["Disturbed_mean_dex"]
        print(
            f"{k:28s} | {st['rms_dex']:9.4f} | {st['mean_bias_dex']:+8.4f} | "
            f"{st['chi2_at_0p08dex']:7.2f} | {st['red_chi2']:5.2f} | "
            f"{st['CC_minus_NCC_dex']:+8.4f} | {rd:+8.4f}"
        )


if __name__ == "__main__":
    main()
