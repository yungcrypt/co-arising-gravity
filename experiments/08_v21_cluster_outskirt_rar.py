"""Stage 2 (V-2.1): Cluster-Outskirt RAR Convergence & Euclid/DESI Falsification Curves.

Extends all 12 X-COP galaxy clusters (Ettori & Ghirardini 2019) radially from
0.10 R_500 out to 3.00 R_500 (~3.5-4.3 Mpc), comparing three falsifiable profiles:
  1. Standard Fixed-a_0 MOND (a_eff = a_0)
  2. Buddha's Void (Locked v6.0: |Phi_0|/c^2 = 2.58e-5, p = 1.777)
  3. Standard NFW LCDM (individual X-COP NFW fits + Ghirardini Vikhlinin gas + stars)

Also evaluates a mass-binned split (Low-M: M_500 < 5.5e14 Msun vs High-M: M_500 > 7e14 Msun)
to provide a direct, zero-free-parameter weak-lensing stacking test for Euclid and DESI.
"""

from __future__ import annotations

import json
import math
import re
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2, PHI0_OVER_C2, P_WATER
from co_arising_gravity.gravity import a_eff, nu_mond

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = WORKSPACE_ROOT / "data" / "reproducibility" / "raw"
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"

G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN_KG = 1.98847e30
KPC_M = 3.085677581491367e19
MPC_M = 1000.0 * KPC_M
CM_PER_KPC = 3.085677581491367e21
MU_E_MP_G = 1.155 * 1.67262192369e-24
F_BARYON_COSMIC = 0.156  # Planck 2018 Omega_b / Omega_m


def vikhlinin_mgas_msun(r_over_r500: float, r500_kpc: float, z: float, is_cc: bool) -> float:
    """Integrate Ghirardini et al. (2019) Table 2 Vikhlinin density profile to r_over_r500."""
    if is_cc:
        n0, rc, rs, alpha, beta, eps = math.exp(-3.9), math.exp(-3.2), math.exp(0.17), 0.80, 0.49, 4.67
    else:
        n0, rc, rs, alpha, beta, eps = math.exp(-4.9), math.exp(-2.7), math.exp(-0.51), 0.70, 0.39, 2.60

    ez2 = 0.3 * ((1.0 + z) ** 3) + 0.7
    steps = 500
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
    mgas_g = vol_scale_cm3 * MU_E_MP_G * integral
    return mgas_g / (M_SUN_KG * 1e3)


def nfw_m_and_phi_c2(r_mpc: float, m200_msun: float, r200_mpc: float, c200: float) -> tuple[float, float]:
    r_s = r200_mpc / c200
    x = r_mpc / r_s
    gc = math.log(1.0 + c200) - c200 / (1.0 + c200)
    m_enc = m200_msun * (math.log(1.0 + x) - x / (1.0 + x)) / gc
    phi_abs = (G_SI * m200_msun * M_SUN_KG / (r_s * MPC_M * gc)) * (math.log(1.0 + x) / x)
    return m_enc, phi_abs / (C_SI * C_SI)


def load_xcop_clusters() -> list[dict]:
    cc_set = {"A85", "A1644", "A1795", "A2029"}
    m_over = RAW_DIR / "xcop" / "ettori2019" / "m_over.tex"
    clusters = []
    with m_over.open("r", encoding="utf-8") as f:
        for line in f:
            if "&" not in line or line.startswith(("\\", "Name", " ")):
                continue
            parts = [p.strip() for p in line.split("&")]
            name = parts[0]
            if name == "HydraA" or len(parts) < 10:
                continue
            clusters.append(
                {
                    "name": name,
                    "z": float(parts[1]),
                    "c200": float(re.search(r"([0-9.]+)", parts[2]).group(1)),
                    "r500_mpc": float(re.search(r"([0-9.]+)", parts[6]).group(1)),
                    "m500_1e14": float(re.search(r"([0-9.]+)", parts[7]).group(1)),
                    "r200_mpc": float(re.search(r"([0-9.]+)", parts[8]).group(1)),
                    "m200_1e14": float(re.search(r"([0-9.]+)", parts[9]).group(1)),
                    "is_cc": name in cc_set,
                }
            )
    return clusters


def evaluate_radial_profile(clusters: list[dict], radial_fracs: list[float]) -> list[dict]:
    profile = []
    for frac in radial_fracs:
        r_mpcs, phis, ae_ratios = [], [], []
        d_rar_nfw, d_rar_void, log_void_over_nfw = [], [], []
        m_void_over_nfw, g_bars = [], []

        for cl in clusters:
            r_mpc = frac * cl["r500_mpc"]
            m200_msun = cl["m200_1e14"] * 1e14
            m_nfw, phi_c2 = nfw_m_and_phi_c2(r_mpc, m200_msun, cl["r200_mpc"], cl["c200"])

            # Beyond R_200, baryon mass approaches cosmic baryon fraction f_b * M_tot smoothly
            m_gas_raw = vikhlinin_mgas_msun(frac, cl["r500_mpc"] * 1000.0, cl["z"], cl["is_cc"])
            m_gas_r500 = vikhlinin_mgas_msun(1.0, cl["r500_mpc"] * 1000.0, cl["z"], cl["is_cc"])
            f_star_over_gas = 0.39 * (cl["m500_1e14"] ** (-0.84))
            m_star = (f_star_over_gas * m_gas_r500) * (min(frac, 1.5) ** 0.6)
            # Cap cumulative baryon fraction at cosmic Planck limit f_b = 0.156 in deep outskirts
            m_bar = min(m_gas_raw + m_star, F_BARYON_COSMIC * m_nfw)

            r_m = r_mpc * MPC_M
            g_bar = G_SI * (m_bar * M_SUN_KG) / (r_m * r_m)
            g_nfw = G_SI * (m_nfw * M_SUN_KG) / (r_m * r_m)
            g_mond = g_bar * nu_mond(g_bar / A0_M_S2)
            ae = a_eff(phi_c2, a0=A0_M_S2, phi0_over_c2=PHI0_OVER_C2, p=P_WATER)
            g_void = g_bar * nu_mond(g_bar / ae)

            r_mpcs.append(r_mpc)
            phis.append(phi_c2)
            ae_ratios.append(ae / A0_M_S2)
            g_bars.append(g_bar)
            d_rar_nfw.append(math.log10(g_nfw / g_mond))
            d_rar_void.append(math.log10(g_void / g_mond))
            log_void_over_nfw.append(math.log10(g_void / g_nfw))
            m_void_over_nfw.append(g_void / g_nfw)

        profile.append(
            {
                "r_over_r500": frac,
                "median_r_mpc": round(statistics.median(r_mpcs), 2),
                "median_phi_c2": float(f"{statistics.median(phis):.2e}"),
                "median_a_eff_over_a0": round(statistics.median(ae_ratios), 3),
                "median_log10_gbar": round(math.log10(statistics.median(g_bars)), 2),
                "delta_rar_void_dex": round(statistics.median(d_rar_void), 4),
                "delta_rar_nfw_dex": round(statistics.median(d_rar_nfw), 4),
                "void_minus_nfw_dex": round(statistics.median(log_void_over_nfw), 4),
                "lensing_mass_ratio_void_over_nfw": round(statistics.median(m_void_over_nfw), 3),
            }
        )
    return profile


def main() -> None:
    clusters = load_xcop_clusters()
    radial_fracs = [0.10, 0.25, 0.50, 1.00, 1.50, 2.00, 2.50, 3.00]

    all_prof = evaluate_radial_profile(clusters, radial_fracs)
    low_m = [c for c in clusters if c["m500_1e14"] < 5.5]
    high_m = [c for c in clusters if c["m500_1e14"] >= 7.0]
    low_prof = evaluate_radial_profile(low_m, radial_fracs)
    high_prof = evaluate_radial_profile(high_m, radial_fracs)

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"08_v21_outskirt_rar_{ts_id}"
    payload = {
        "run_id": run_id,
        "n_clusters": len(clusters),
        "n_low_mass": len(low_m),
        "n_high_mass": len(high_m),
        "all_12_xcop_profile": all_prof,
        "low_mass_lt_5p5e14_profile": low_prof,
        "high_mass_ge_7e14_profile": high_prof,
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    p25 = next(p for p in all_prof if p["r_over_r500"] == 2.50)
    p30 = next(p for p in all_prof if p["r_over_r500"] == 3.00)
    notes = (
        f"V-2.1 X-COP outskirt RAR (0.1-3.0 R500): at 2.5 R500 ({p25['median_r_mpc']} Mpc) "
        f"a_eff/a0={p25['median_a_eff_over_a0']}, M_Void/M_NFW={p25['lensing_mass_ratio_void_over_nfw']}x; "
        f"at 3.0 R500 ({p30['median_r_mpc']} Mpc) M_Void/M_NFW={p30['lensing_mass_ratio_void_over_nfw']}x"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== STAGE 2 (V-2.1): X-COP CLUSTER-OUTSKIRT RAR CONVERGENCE (0.10 to 3.00 R_500) ===")
    print(f"Saved report: {out_file}\n")
    print(
        f"{'r/R500':>6s} | {'r [Mpc]':>7s} | {'|Phi|/c^2':>9s} | {'a_eff/a0':>8s} | "
        f"{'dRAR_Void':>9s} | {'dRAR_NFW':>9s} | {'Void-NFW':>8s} | {'M_Void/M_NFW':>12s}"
    )
    print("-" * 90)
    for p in all_prof:
        print(
            f"{p['r_over_r500']:6.2f} | {p['median_r_mpc']:7.2f} | {p['median_phi_c2']:9.2e} | "
            f"{p['median_a_eff_over_a0']:8.3f} | {p['delta_rar_void_dex']:+9.4f} | "
            f"{p['delta_rar_nfw_dex']:+9.4f} | {p['void_minus_nfw_dex']:+8.4f} | "
            f"{p['lensing_mass_ratio_void_over_nfw']:12.3f}x"
        )

    print("\n=== Euclid / DESI Mass-Split Stacking Test at r = 2.0 & 3.0 R_500 ===")
    for frac in (1.00, 2.00, 3.00):
        lo = next(p for p in low_prof if p["r_over_r500"] == frac)
        hi = next(p for p in high_prof if p["r_over_r500"] == frac)
        print(
            f"r = {frac:.1f} R500 | Low-M (<5.5e14, N={len(low_m)}): a_eff/a0={lo['median_a_eff_over_a0']:.2f}, "
            f"dRAR_Void={lo['delta_rar_void_dex']:+.3f}, M_Void/M_NFW={lo['lensing_mass_ratio_void_over_nfw']:.2f}x | "
            f"High-M (>=7e14, N={len(high_m)}): a_eff/a0={hi['median_a_eff_over_a0']:.2f}, "
            f"dRAR_Void={hi['delta_rar_void_dex']:+.3f}, M_Void/M_NFW={hi['lensing_mass_ratio_void_over_nfw']:.2f}x"
        )


if __name__ == "__main__":
    main()
