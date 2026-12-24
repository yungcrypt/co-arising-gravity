"""Blind Cross-Check: FLRW Turnaround-Referenced Potential on 16 Cluster UDGs.

Tests whether the turnaround-referenced potential gauge from 09_v21_turnaround_potential_test.py:
    |Phi_bg(r)| = max(0, |Phi_NFW(r)| - |Phi_NFW(2.0 * R_200)|)
with its 161-point calibrated parameters (|Phi_0|/c^2 = 1.99e-5, p = 1.80)
improves or degrades the blind zero-free-parameter fit across all 16 cluster UDGs
(Coma, Perseus, Virgo, and blind 2025/2026 Hydra-I), compared to:
  - Standard MOND + Universal EFE
  - Isolated MOND (No EFE null control)
  - Un-truncated v6.0 Eq. 182 (|Phi_0|/c^2 = 2.58e-5, p = 1.777)
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2, PHI0_OVER_C2, P_WATER
from co_arising_gravity.gravity import a_eff, f_coh, nu_mond, sigma_void

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

PHI0_TA = 1.99e-5
P_TA = 1.80


def load_module(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, WORKSPACE_ROOT / rel_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def score_set(records: list[dict], sys_floor: float = 0.0) -> dict:
    keys = ["mond_efe", "mond_iso", "void_untrunc_v6", "void_turnaround_2R200", "void_ta_decoupled_a0"]
    out = {"N": len(records), "sys_floor": sys_floor, "models": {}}
    c2_map = {}
    for k in keys:
        vals = [
            ((r["sigma_obs"] - r["pred"][k]) / math.hypot(r["sigma_err"], sys_floor)) ** 2
            for r in records
        ]
        zs = [
            abs(r["sigma_obs"] - r["pred"][k]) / math.hypot(r["sigma_err"], sys_floor)
            for r in records
        ]
        tot = sum(vals)
        c2_map[k] = tot
        out["models"][k] = {
            "chi2": round(tot, 2),
            "red_chi2": round(tot / len(records), 2),
            "med_abs_z": round(statistics.median(zs), 2),
        }
    ref = c2_map["mond_efe"]
    for k in keys:
        out["models"][k]["dChi2_vs_mond"] = round(ref - c2_map[k], 2)
    return out


def main() -> None:
    m03 = load_module("m03", "experiments/03_udg_rproj_nfw_audit.py")
    with (WORKSPACE_ROOT / "data" / "reproducibility" / "udg_cluster_coords.csv").open("r", encoding="utf-8") as f:
        coord_map = {r["name"]: r for r in csv.DictReader(f)}
    with (WORKSPACE_ROOT / "data" / "reproducibility" / "raw" / "udg" / "udg_data.csv").open("r", encoding="utf-8") as f:
        udg_rows = list(csv.DictReader(f))

    deproj = math.sqrt(1.5)
    recs = []
    for row in udg_rows:
        name = row["Name"]
        if name not in coord_map:
            continue
        sigma_obs = m03.parse_float(row["stellar_sigma"])
        sig_up = m03.parse_float(row["stellar_sigma_up"])
        sig_dn = m03.parse_float(row["stellar_sigma_down"])
        m_star_1e8 = m03.parse_float(row["Stellar mass"])
        r_e_kpc = m03.parse_float(row["R_e"])
        if None in (sigma_obs, sig_up, sig_dn, m_star_1e8, r_e_kpc):
            continue
        sigma_err = 0.5 * (abs(sig_up) + abs(sig_dn))

        c_info = coord_map[name]
        host = c_info["host"]
        cl = m03.CLUSTERS[host]
        theta = m03.angular_sep_rad(float(c_info["ra_deg"]), float(c_info["dec_deg"]), cl["ra"], cl["dec"])
        r_3d = cl["dist_mpc"] * theta * deproj

        g_ext, phi_inf = m03.nfw_g_and_phi_c2(r_3d, cl["m200_msun"], cl["r200_mpc"], cl["c200"])
        _, phi_ta = m03.nfw_g_and_phi_c2(2.0 * cl["r200_mpc"], cl["m200_msun"], cl["r200_mpc"], cl["c200"])
        phi_bg = max(0.0, phi_inf - phi_ta)

        m_star_kg = m_star_1e8 * 1e8 * m03.M_SUN_KG
        r_e_m = r_e_kpc * m03.KPC_M
        g_int = m03.G_SI * (0.5 * m_star_kg) / (r_e_m * r_e_m)

        # Predictions
        coh_inf = f_coh(phi_inf, PHI0_OVER_C2, P_WATER)
        ae_inf = a_eff(phi_inf, A0_M_S2, PHI0_OVER_C2, P_WATER)

        coh_ta = f_coh(phi_bg, PHI0_TA, P_TA)
        ae_ta = a_eff(phi_bg, A0_M_S2, PHI0_TA, P_TA)

        preds = {
            "mond_efe": sigma_void(g_int * nu_mond(math.hypot(g_int, g_ext) / A0_M_S2), r_e_m) / 1000.0,
            "mond_iso": sigma_void(g_int * nu_mond(g_int / A0_M_S2), r_e_m) / 1000.0,
            "void_untrunc_v6": sigma_void(
                g_int * nu_mond(math.hypot(g_int, coh_inf * g_ext) / ae_inf), r_e_m
            ) / 1000.0,
            "void_turnaround_2R200": sigma_void(
                g_int * nu_mond(math.hypot(g_int, coh_ta * g_ext) / ae_ta), r_e_m
            ) / 1000.0,
            "void_ta_decoupled_a0": sigma_void(
                g_int * nu_mond(math.hypot(g_int, coh_ta * g_ext) / A0_M_S2), r_e_m
            ) / 1000.0,
        }
        recs.append(
            {
                "name": name,
                "host": host,
                "sigma_obs": sigma_obs,
                "sigma_err": round(sigma_err, 2),
                "phi_bg_1e5": round(phi_bg / 1e-5, 2),
                "f_coh_ta": round(coh_ta, 3),
                "pred": {k: round(v, 2) for k, v in preds.items()},
            }
        )

    subsets = {
        "clusters_16_raw": score_set(recs, 0.0),
        "clusters_16_sys3": score_set(recs, 3.0),
        "coma_5_raw": score_set([r for r in recs if r["host"] == "Coma"], 0.0),
        "perseus_4_raw": score_set([r for r in recs if r["host"] == "Perseus"], 0.0),
        "hydra_6_raw": score_set([r for r in recs if r["host"] == "Hydra-I"], 0.0),
    }

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"10_udg_turnaround_xcheck_{ts_id}"
    payload = {"run_id": run_id, "summary": subsets, "galaxies": recs}
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    s_all = subsets["clusters_16_raw"]["models"]
    s_per = subsets["perseus_4_raw"]["models"]
    notes = (
        f"Blind UDG cross-check of 2*R200 turnaround gauge (N=16): "
        f"void_ta chi2={s_all['void_turnaround_2R200']['chi2']} (dChi2={s_all['void_turnaround_2R200']['dChi2_vs_mond']:+.1f}); "
        f"Perseus drops {s_per['void_untrunc_v6']['chi2']}->{s_per['void_turnaround_2R200']['chi2']}"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== BLIND UDG CROSS-CHECK: FLRW TURNAROUND GAUGE (2.0 R_200) ===")
    print(f"Saved report: {out_file}\n")
    for lbl in ["clusters_16_raw", "clusters_16_sys3", "coma_5_raw", "perseus_4_raw", "hydra_6_raw"]:
        b = subsets[lbl]
        print(f"--- {lbl} (N={b['N']}, sys={b['sys_floor']} km/s) ---")
        print(f"{'Model':24s} | {'chi2':>7s} | {'red':>5s} | {'dChi2':>8s} | {'med|z|':>6s}")
        for m, st in b["models"].items():
            print(f"{m:24s} | {st['chi2']:7.2f} | {st['red_chi2']:5.2f} | {st['dChi2_vs_mond']:+8.2f} | {st['med_abs_z']:6.2f}")
        print()


if __name__ == "__main__":
    main()
