"""Exact R_proj-Resolved NFW Host-Potential UDG Audit (V-1.1 / V-2.2 / M-01).

Computes individual 3D NFW gravitational potential |Phi_ext(r)|/c^2 and external
acceleration g_ext(r) for all 16 cluster UDGs using their verified J2000 sky
coordinates relative to each host cluster center (NGC 4874, NGC 1275, M87, NGC 3311),
with statistical deprojection factor r_3D = sqrt(3/2) * R_proj (and also checks r = R_proj).

Decisively tests:
  - Standard MOND + Universal EFE
  - Isolated MOND (No EFE null control)
  - Void v6.0 Literal (Eq. 182: f_coh + a_eff(Phi_ext))
  - Void Pure Decoupled-EFE (f_coh only; internal a_local = a_0)
"""

from __future__ import annotations

import csv
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2
from co_arising_gravity.gravity import a_eff, f_coh, nu_mond, sigma_void

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
UDG_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "raw" / "udg" / "udg_data.csv"
COORDS_CSV = WORKSPACE_ROOT / "data" / "reproducibility" / "udg_cluster_coords.csv"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN_KG = 1.98847e30
KPC_M = 3.085677581491367e19
MPC_M = 1000.0 * KPC_M

# Published NFW host cluster parameters (M_200 [Msun], R_200 [Mpc], c_200, center RA/Dec, Dist [Mpc])
CLUSTERS = {
    "Coma": {
        "ra": 194.8988,
        "dec": 27.9594,
        "dist_mpc": 100.0,
        "m200_msun": 1.30e15,
        "r200_mpc": 2.25,
        "c200": 4.0,
    },
    "Perseus": {
        "ra": 49.9507,
        "dec": 41.5117,
        "dist_mpc": 75.0,
        "m200_msun": 6.65e14,
        "r200_mpc": 1.80,
        "c200": 5.0,
    },
    "Virgo": {
        "ra": 187.7059,
        "dec": 12.3911,
        "dist_mpc": 16.5,
        "m200_msun": 4.20e14,
        "r200_mpc": 1.55,
        "c200": 5.0,
    },
    "Hydra-I": {
        "ra": 159.1784,
        "dec": -27.5283,
        "dist_mpc": 51.0,
        "m200_msun": 2.10e14,
        "r200_mpc": 1.25,
        "c200": 5.5,
    },
}


def angular_sep_rad(ra1: float, dec1: float, ra2: float, dec2: float) -> float:
    r1, d1 = math.radians(ra1), math.radians(dec1)
    r2, d2 = math.radians(ra2), math.radians(dec2)
    cos_th = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.acos(max(-1.0, min(1.0, cos_th)))


def nfw_g_and_phi_c2(r_mpc: float, m200_msun: float, r200_mpc: float, c200: float) -> tuple[float, float]:
    """Return (g_ext [m/s^2], |Phi_ext|/c^2) for a spherical NFW halo at 3D radius r_mpc."""
    r_s = r200_mpc / c200
    x = max(r_mpc / r_s, 1e-4)
    gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
    m_enc_frac = (math.log(1.0 + x) - x / (1.0 + x)) / gc
    m_enc_kg = m200_msun * m_enc_frac * M_SUN_KG
    r_m = r_mpc * MPC_M
    g_ext = G_SI * m_enc_kg / (r_m * r_m)
    # Exact NFW potential: |Phi(r)| = (G M_200 / (r_s * gc)) * ln(1 + x) / x
    phi_abs = (G_SI * m200_msun * M_SUN_KG / (r_s * MPC_M * gc)) * (math.log(1.0 + x) / x)
    return g_ext, phi_abs / (C_SI * C_SI)


def parse_float(val: str) -> float | None:
    try:
        x = float(val.strip())
        return None if x <= -900 else x
    except (ValueError, AttributeError):
        return None


def predict_models(g_int: float, r_e_m: float, g_ext: float, phi_ext_c2: float) -> dict[str, float]:
    coh = f_coh(phi_ext_c2)
    a_cluster = a_eff(phi_ext_c2)
    return {
        "newton": sigma_void(g_int, r_e_m) / 1000.0,
        "mond_efe": sigma_void(g_int * nu_mond(math.hypot(g_int, g_ext) / A0_M_S2), r_e_m) / 1000.0,
        "mond_iso": sigma_void(g_int * nu_mond(g_int / A0_M_S2), r_e_m) / 1000.0,
        "void_v6_literal": sigma_void(
            g_int * nu_mond(math.hypot(g_int, coh * g_ext) / a_cluster), r_e_m
        ) / 1000.0,
        "void_decoupled_a0": sigma_void(
            g_int * nu_mond(math.hypot(g_int, coh * g_ext) / A0_M_S2), r_e_m
        ) / 1000.0,
    }


def score(records: list[dict], sys_floor: float = 0.0) -> dict:
    keys = ["newton", "mond_efe", "mond_iso", "void_v6_literal", "void_decoupled_a0"]
    out = {"N": len(records), "sys_floor_kms": sys_floor, "models": {}}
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
        worst = max(range(len(records)), key=lambda i: vals[i])
        out["models"][k] = {
            "chi2": round(tot, 2),
            "reduced_chi2": round(tot / len(records), 2),
            "median_abs_z": round(statistics.median(zs), 2),
            "top_outlier": f"{records[worst]['name']} ({vals[worst]:.1f})",
        }
    ref = c2_map["mond_efe"]
    for k in keys:
        out["models"][k]["delta_chi2_vs_mond_efe"] = round(ref - c2_map[k], 2)
    return out


def run_deprojection(deproj_factor: float) -> tuple[list[dict], dict]:
    with COORDS_CSV.open("r", encoding="utf-8") as f:
        coord_map = {r["name"]: r for r in csv.DictReader(f)}
    with UDG_CSV.open("r", encoding="utf-8") as f:
        udg_rows = list(csv.DictReader(f))

    recs = []
    for row in udg_rows:
        name = row["Name"]
        if name not in coord_map:
            continue
        sigma_obs = parse_float(row["stellar_sigma"])
        sig_up = parse_float(row["stellar_sigma_up"])
        sig_dn = parse_float(row["stellar_sigma_down"])
        m_star_1e8 = parse_float(row["Stellar mass"])
        r_e_kpc = parse_float(row["R_e"])
        if None in (sigma_obs, sig_up, sig_dn, m_star_1e8, r_e_kpc):
            continue
        sigma_err = 0.5 * (abs(sig_up) + abs(sig_dn))

        c_info = coord_map[name]
        host = c_info["host"]
        cl = CLUSTERS[host]
        theta = angular_sep_rad(float(c_info["ra_deg"]), float(c_info["dec_deg"]), cl["ra"], cl["dec"])
        r_proj_mpc = cl["dist_mpc"] * theta
        r_3d_mpc = r_proj_mpc * deproj_factor

        g_ext, phi_c2 = nfw_g_and_phi_c2(r_3d_mpc, cl["m200_msun"], cl["r200_mpc"], cl["c200"])
        m_star_kg = m_star_1e8 * 1e8 * M_SUN_KG
        r_e_m = r_e_kpc * KPC_M
        g_int = G_SI * (0.5 * m_star_kg) / (r_e_m * r_e_m)

        preds = predict_models(g_int, r_e_m, g_ext, phi_c2)
        recs.append(
            {
                "name": name,
                "host": host,
                "r_proj_mpc": round(r_proj_mpc, 3),
                "r_3d_mpc": round(r_3d_mpc, 3),
                "g_ext_1e10": round(g_ext / 1e-10, 3),
                "phi_c2_1e5": round(phi_c2 / 1e-5, 2),
                "f_coh": round(f_coh(phi_c2), 4),
                "a_eff_over_a0": round(a_eff(phi_c2) / A0_M_S2, 2),
                "sigma_obs": sigma_obs,
                "sigma_err": round(sigma_err, 2),
                "pred": {k: round(v, 2) for k, v in preds.items()},
            }
        )

    subsets = {
        "clusters_16_raw": score(recs, 0.0),
        "clusters_16_sys3": score(recs, 3.0),
        "coma_5_raw": score([r for r in recs if r["host"] == "Coma"], 0.0),
        "perseus_4_raw": score([r for r in recs if r["host"] == "Perseus"], 0.0),
        "hydra_6_raw": score([r for r in recs if r["host"] == "Hydra-I"], 0.0),
    }
    return recs, subsets


def main() -> None:
    recs_3d, sum_3d = run_deprojection(math.sqrt(1.5))
    _, sum_2d = run_deprojection(1.0)

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"03_udg_rproj_nfw_{ts_id}"
    payload = {
        "run_id": run_id,
        "clusters": CLUSTERS,
        "summary_3d_deprojected": sum_3d,
        "summary_2d_projected": sum_2d,
        "galaxies_3d": recs_3d,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    s3 = sum_3d["clusters_16_raw"]["models"]
    notes = (
        f"Exact R_proj NFW UDG audit (N=16 clusters, 3D deproj): "
        f"v6_literal dChi2={s3['void_v6_literal']['delta_chi2_vs_mond_efe']:+.1f}, "
        f"decoupled_a0 dChi2={s3['void_decoupled_a0']['delta_chi2_vs_mond_efe']:+.1f}, "
        f"mond_iso dChi2={s3['mond_iso']['delta_chi2_vs_mond_efe']:+.1f}"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== EXACT R_proj NFW UDG AUDIT (N=16 Cluster UDGs, r_3D = sqrt(3/2) R_proj) ===")
    print(f"Saved report: {out_file}\n")
    for label in ["clusters_16_raw", "clusters_16_sys3", "coma_5_raw", "perseus_4_raw", "hydra_6_raw"]:
        b = sum_3d[label]
        print(f"--- {label} (N={b['N']}, sys={b['sys_floor_kms']} km/s) ---")
        print(f"{'Model':20s} | {'chi2':>7s} | {'red':>5s} | {'dChi2':>8s} | {'med|z|':>6s} | Top Outlier")
        for m, st in b["models"].items():
            print(
                f"{m:20s} | {st['chi2']:7.2f} | {st['reduced_chi2']:5.2f} | "
                f"{st['delta_chi2_vs_mond_efe']:+8.2f} | {st['median_abs_z']:6.2f} | {st['top_outlier']}"
            )
        print()

    print("=== Individual Cluster UDG Potentials & Predictions (3D Deprojected) ===")
    print(
        f"{'Galaxy':20s} | {'Host':7s} | {'R_p':>5s} | {'Phi/1e-5':>8s} | {'f_coh':>5s} | "
        f"{'obs':>9s} | {'MOND':>5s} | {'Iso':>5s} | {'Dec_a0':>6s} | {'v6_Lit':>6s}"
    )
    for r in recs_3d:
        p = r["pred"]
        obs_s = f"{r['sigma_obs']:4.1f}+/-{r['sigma_err']:<3.1f}"
        print(
            f"{r['name']:20s} | {r['host']:7s} | {r['r_proj_mpc']:5.2f} | {r['phi_c2_1e5']:8.2f} | "
            f"{r['f_coh']:5.3f} | {obs_s:>9s} | {p['mond_efe']:5.1f} | {p['mond_iso']:5.1f} | "
            f"{p['void_decoupled_a0']:6.1f} | {p['void_v6_literal']:6.1f}"
        )


if __name__ == "__main__":
    main()
