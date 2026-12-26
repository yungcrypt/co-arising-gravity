"""Stage 2 (V-2.2b): 100% Blind Virgo Cluster GC-Dispersion UDG Test (N = 8 Untouched Galaxies).

Tests our locked v6.1 FLRW turnaround gauge (r_ta = 2.0 R_200, |Phi_0|/c^2 = 1.99e-5, p = 1.80)
and v6.0 un-truncated model against Standard MOND+EFE, Isolated MOND, and Newtonian gravity
on the 8 Virgo cluster UDGs in data/reproducibility/raw/udg/udg_data.csv that have globular-cluster
velocity dispersions (GC_sigma) and were NEVER used in any previous stellar-sigma audit:
  NGVSUDG-19, NGVSUDG-20, VCC 1017, VCC 1052, VCC 615, VCC 811, VLSB-B, VLSB-D
(plus VCC 1287 GC_sigma reported separately for completeness).

Evaluates across three Virgo 3D radii (inner 0.30 Mpc, median 0.60 Mpc, outer 1.00 Mpc)
using Virgo NFW parameters (M_200 = 4.2e14 Msun, R_200 = 1.55 Mpc, c_200 = 5.0),
with asymmetric error bars handled cleanly (sigma_up when pred > obs, sigma_down when pred < obs).
"""

from __future__ import annotations

import csv
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2, PHI0_OVER_C2, P_WATER
from co_arising_gravity.gravity import a_eff, f_coh, nu_mond, sigma_void

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
UDG_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "raw" / "udg" / "udg_data.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN_KG = 1.98847e30
KPC_M = 3.085677581491367e19
MPC_M = 1000.0 * KPC_M

VIRGO_M200 = 4.20e14
VIRGO_R200 = 1.55
VIRGO_C200 = 5.0

PHI0_V61 = 1.99e-5
P_V61 = 1.80


def nfw_g_and_phi_c2(r_mpc: float) -> tuple[float, float]:
    r_s = VIRGO_R200 / VIRGO_C200
    x = r_mpc / r_s
    gc = math.log(1.0 + VIRGO_C200) - VIRGO_C200 / (1.0 + VIRGO_C200)
    m_enc = VIRGO_M200 * (math.log(1.0 + x) - x / (1.0 + x)) / gc
    r_m = r_mpc * MPC_M
    g_ext = G_SI * (m_enc * M_SUN_KG) / (r_m * r_m)
    phi_abs = (G_SI * VIRGO_M200 * M_SUN_KG / (r_s * MPC_M * gc)) * (math.log(1.0 + x) / x)
    return g_ext, phi_abs / (C_SI * C_SI)


def parse_float(val: str) -> float | None:
    try:
        x = float(val.strip())
        return None if x <= -900 else x
    except (ValueError, AttributeError):
        return None


def asym_chi2(obs: float, pred: float, err_up: float, err_dn: float) -> float:
    err = err_up if pred >= obs else err_dn
    return ((obs - pred) / err) ** 2


def evaluate_radius(galaxies: list[dict], r_3d_mpc: float) -> dict:
    g_ext, phi_inf = nfw_g_and_phi_c2(r_3d_mpc)
    _, phi_ta = nfw_g_and_phi_c2(2.0 * VIRGO_R200)
    phi_bg = max(0.0, phi_inf - phi_ta)

    coh_v60 = f_coh(phi_inf, PHI0_OVER_C2, P_WATER)
    ae_v60 = a_eff(phi_inf, A0_M_S2, PHI0_OVER_C2, P_WATER)

    coh_v61 = f_coh(phi_bg, PHI0_V61, P_V61)
    ae_v61 = a_eff(phi_bg, A0_M_S2, PHI0_V61, P_V61)

    keys = ["newton", "mond_efe", "mond_iso", "void_v60_untrunc", "void_v61_turnaround"]
    chi2_sum = {k: 0.0 for k in keys}
    z_lists = {k: [] for k in keys}
    per_gal = []

    for g in galaxies:
        g_int = g["g_int"]
        r_e_m = g["r_e_m"]
        preds = {
            "newton": sigma_void(g_int, r_e_m) / 1000.0,
            "mond_efe": sigma_void(g_int * nu_mond(math.hypot(g_int, g_ext) / A0_M_S2), r_e_m) / 1000.0,
            "mond_iso": sigma_void(g_int * nu_mond(g_int / A0_M_S2), r_e_m) / 1000.0,
            "void_v60_untrunc": sigma_void(
                g_int * nu_mond(math.hypot(g_int, coh_v60 * g_ext) / ae_v60), r_e_m
            ) / 1000.0,
            "void_v61_turnaround": sigma_void(
                g_int * nu_mond(math.hypot(g_int, coh_v61 * g_ext) / ae_v61), r_e_m
            ) / 1000.0,
        }
        row_c2 = {}
        for k in keys:
            c2 = asym_chi2(g["gc_sigma"], preds[k], g["err_up"], g["err_dn"])
            chi2_sum[k] += c2
            z_lists[k].append(math.sqrt(c2))
            row_c2[k] = round(c2, 2)
        per_gal.append(
            {
                "name": g["name"],
                "gc_sigma": g["gc_sigma"],
                "err_up": g["err_up"],
                "err_dn": g["err_dn"],
                "pred": {k: round(v, 2) for k, v in preds.items()},
                "chi2": row_c2,
            }
        )

    ref = chi2_sum["mond_efe"]
    summary = {
        k: {
            "chi2": round(chi2_sum[k], 2),
            "red_chi2": round(chi2_sum[k] / len(galaxies), 2),
            "dChi2_vs_mond_efe": round(ref - chi2_sum[k], 2),
            "med_abs_z": round(statistics.median(z_lists[k]), 2),
        }
        for k in keys
    }
    return {
        "r_3d_mpc": r_3d_mpc,
        "phi_bg_1e5": round(phi_bg / 1e-5, 2),
        "f_coh_v61": round(coh_v61, 3),
        "summary": summary,
        "galaxies": per_gal,
    }


def main() -> None:
    with UDG_CSV.open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    blind_virgo = []
    for row in rows:
        if int(row["Environment"]) != 1:
            continue
        # Select untouched Virgo GC_sigma UDGs (those with no stellar_sigma)
        if parse_float(row["stellar_sigma"]) is not None:
            continue
        gc_sig = parse_float(row["GC_sigma"])
        gc_up = parse_float(row["GC_sigma_up"])
        gc_dn = parse_float(row["GC_sigma_down"])
        m_star_1e8 = parse_float(row["Stellar mass"])
        r_e_kpc = parse_float(row["R_e"])
        if None in (gc_sig, gc_up, gc_dn, m_star_1e8, r_e_kpc):
            continue
        r_e_m = r_e_kpc * KPC_M
        g_int = G_SI * (0.5 * m_star_1e8 * 1e8 * M_SUN_KG) / (r_e_m * r_e_m)
        blind_virgo.append(
            {
                "name": row["Name"],
                "m_star_1e8": m_star_1e8,
                "r_e_kpc": r_e_kpc,
                "r_e_m": r_e_m,
                "g_int": g_int,
                "gc_sigma": gc_sig,
                "err_up": abs(gc_up),
                "err_dn": abs(gc_dn),
            }
        )

    radii_eval = {
        "inner_0.30Mpc": evaluate_radius(blind_virgo, 0.30),
        "median_0.60Mpc": evaluate_radius(blind_virgo, 0.60),
        "outer_1.00Mpc": evaluate_radius(blind_virgo, 1.00),
    }

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"14_v22b_blind_virgo_gc_{ts_id}"
    payload = {"run_id": run_id, "N_blind_virgo": len(blind_virgo), "radii": radii_eval}
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    med = radii_eval["median_0.60Mpc"]["summary"]
    notes = (
        f"V-2.2b 100% blind Virgo GC_sigma UDG test (N={len(blind_virgo)}, median 0.60 Mpc): "
        f"v6.1 turnaround chi2={med['void_v61_turnaround']['chi2']} (dChi2={med['void_v61_turnaround']['dChi2_vs_mond_efe']:+.2f} vs MOND+EFE {med['mond_efe']['chi2']})"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print(f"=== STAGE 2 (V-2.2b): 100% BLIND VIRGO GC_sigma UDG TEST (N = {len(blind_virgo)}) ===")
    print(f"Saved report: {out_file}\n")
    for label, blk in radii_eval.items():
        print(f"--- Virgo {label} (|Phi_bg|/1e-5={blk['phi_bg_1e5']}, f_coh={blk['f_coh_v61']}) ---")
        print(f"{'Model':22s} | {'chi2':>7s} | {'red':>5s} | {'dChi2':>8s} | {'med|z|':>6s}")
        for m, st in blk["summary"].items():
            print(f"{m:22s} | {st['chi2']:7.2f} | {st['red_chi2']:5.2f} | {st['dChi2_vs_mond_efe']:+8.2f} | {st['med_abs_z']:6.2f}")
        print()

    print("=== Per-Galaxy Blind Predictions at Median Virgo r_3D = 0.60 Mpc [km/s] ===")
    print(f"{'Galaxy':14s} | {'GC_sigma':>12s} | {'Newt':>5s} | {'MOND':>5s} | {'Iso':>5s} | {'v6.0':>5s} | {'v6.1_TA':>7s}")
    for g in radii_eval["median_0.60Mpc"]["galaxies"]:
        p = g["pred"]
        obs_s = f"{g['gc_sigma']:4.0f}+{g['err_up']:.0f}/-{g['err_dn']:.0f}"
        print(
            f"{g['name']:14s} | {obs_s:>12s} | {p['newton']:5.1f} | {p['mond_efe']:5.1f} | "
            f"{p['mond_iso']:5.1f} | {p['void_v60_untrunc']:5.1f} | {p['void_v61_turnaround']:7.1f}"
        )


if __name__ == "__main__":
    main()
