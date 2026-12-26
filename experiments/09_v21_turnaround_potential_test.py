"""Stage 2 (V-2.1) & Stage 1 (V-1.2): Turnaround-Referenced Potential Test.

Tests whether referencing the gravitational potential depth to the cosmological
turnaround / splashback boundary r_ta:
    |Phi_bg(r)| = max(0, |Phi_NFW(r)| - |Phi_NFW(r_ta)|)
resolves the +54% R_200 weak-lensing over-prediction found in 08_v21_cluster_outskirt_rar.py
(against Ettori+19's <15% WL-HSE bound at R_200), while preserving or improving the
161-point full-covariance Bayesian evidence (V-1.2).

Sweeps r_ta / R_200 in {1.5 (splashback), 2.0 (turnaround), 2.5, inf (un-truncated)}.
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import statistics
from datetime import datetime, timezone
from pathlib import Path

from co_arising_gravity.constants import A0_M_S2
from co_arising_gravity.gravity import a_eff, nu_mond

WORKSPACE_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = WORKSPACE_ROOT / "results"
RUN_INDEX_PATH = RESULTS_DIR / "RUN_INDEX.md"


def load_module(name: str, rel_path: str):
    spec = importlib.util.spec_from_file_location(name, WORKSPACE_ROOT / rel_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def phi_bg_c2(r_mpc: float, m200_msun: float, r200_mpc: float, c200: float, r_ta_over_r200: float | None, nfw_fn) -> float:
    _, phi_r = nfw_fn(r_mpc, m200_msun, r200_mpc, c200)
    if r_ta_over_r200 is None:
        return phi_r
    _, phi_ta = nfw_fn(r_ta_over_r200 * r200_mpc, m200_msun, r200_mpc, c200)
    return max(0.0, phi_r - phi_ta)


def main() -> None:
    m08 = load_module("m08", "experiments/08_v21_cluster_outskirt_rar.py")
    m07 = load_module("m07", "experiments/07_v12_covariance_bayesian_lcdm.py")

    clusters = m08.load_xcop_clusters()
    master_base = m07.load_master()
    # Map cluster name -> (m200, r200, c200, r500) for X-COP + CLASH
    cl_lookup = {
        c["name"]: (c["m200_1e14"] * 1e14, c["r200_mpc"], c["c200"], c["r500_mpc"])
        for c in clusters
    }
    clash_lookup = {
        "RXJ1347": (2.20e15, 2.35, 4.5, 1.52),
        "ElGordo": (2.15e15, 1.95, 3.8, 1.28),
        "MACS0717": (2.50e15, 2.38, 3.5, 1.54),
        "MACS1206": (1.82e15, 2.22, 4.3, 1.44),
        "Abell2261": (2.31e15, 2.58, 3.7, 1.67),
    }
    cl_lookup.update(clash_lookup)

    # Strict V-1.2 covariance (rho=0.70, sigma_sys=0.05 dex)
    blocks, log_det = m07.build_block_covariance(master_base, rho_cluster=0.70, sigma_sys=0.05)
    y_true = [r["log_g_obs"] for r in master_base]

    # Reference M4 Hydro-LCDM+HSE evidence from 07_v12 (exact same covariance & data)
    ref_reg_b = m07.eval_models_for_regime(master_base, rho_cluster=0.70, sigma_sys=0.05)
    lnZ_m3 = ref_reg_b["models"]["M3_hydro_lcdm_2regime"]["lnZ"]
    lnZ_m4 = ref_reg_b["models"]["M4_hydro_lcdm_plus_hse_bias"]["lnZ"]

    radial_fracs = [0.10, 0.25, 0.50, 1.00, 1.50, 2.00, 3.00]
    sweep_results = []

    for r_ta_mult in (1.5, 2.0, 2.5, None):
        tag = f"{r_ta_mult:.1f}*R200" if r_ta_mult is not None else "inf (un-truncated)"

        # 1. Recompute |Phi_bg|/c^2 for all 161 points in master dataset
        phis_161 = []
        for r in master_base:
            if r["catalog"] in ("XCOP", "CLASH_Massive"):
                cname = r["cluster_key"]
                m200, r200, c200, r500 = cl_lookup[cname]
                r_mpc = r["r_over_r500"] * r500
                phis_161.append(phi_bg_c2(r_mpc, m200, r200, c200, r_ta_mult, m08.nfw_m_and_phi_c2))
            elif r["catalog"] == "Lovisari2015":
                # For groups at R_500 (c~5), subtracting Phi(r_ta) reduces Phi by standard NFW factor
                if r_ta_mult is None:
                    phis_161.append(r["phi_c2"])
                else:
                    # Ratio (ln(1+x500)/x500 - ln(1+x_ta)/x_ta) / (ln(1+x500)/x500) for c=5, x500=3.2
                    f500 = math.log(1.0 + 3.2) / 3.2
                    x_ta = 5.0 * r_ta_mult
                    f_ta = math.log(1.0 + x_ta) / x_ta
                    phis_161.append(r["phi_c2"] * max(0.0, 1.0 - f_ta / f500))
            else:
                phis_161.append(r["phi_c2"])

        # 2. Exact 2D Bayesian evidence & MAP fit for Buddha's Void (k=2)
        nx, ny = 45, 45
        lns = []
        best = (-1e99, 1e99, -4.5, 1.7)
        for i in range(nx):
            lp0 = -5.8 + (i + 0.5) * (2.3 / nx)
            phi0 = 10.0 ** lp0
            for j in range(ny):
                p = 0.5 + (j + 0.5) * (3.0 / ny)
                yp = [
                    math.log10(r["g_bar"] * nu_mond(r["g_bar"] / a_eff(ph, A0_M_S2, phi0, p)))
                    for r, ph in zip(master_base, phis_161)
                ]
                res = [yt - ypi for yt, ypi in zip(y_true, yp)]
                c2 = m07.quad_form_cov(res, blocks)
                ll = -0.5 * (c2 + log_det)
                lns.append(ll)
                if ll > best[0]:
                    best = (ll, c2, lp0, p)

        lnZ_void = m07.logsumexp(lns) - math.log(nx * ny)
        phi0_best = 10.0 ** best[2]
        p_best = best[3]

        # 3. Evaluate X-COP radial profile (0.10 to 3.00 R_500) with MAP (phi0_best, p_best)
        outskirt_ratios = {}
        for frac in radial_fracs:
            ratios = []
            ae_list = []
            for cl in clusters:
                r_mpc = frac * cl["r500_mpc"]
                m200 = cl["m200_1e14"] * 1e14
                m_nfw, _ = m08.nfw_m_and_phi_c2(r_mpc, m200, cl["r200_mpc"], cl["c200"])
                ph = phi_bg_c2(r_mpc, m200, cl["r200_mpc"], cl["c200"], r_ta_mult, m08.nfw_m_and_phi_c2)

                m_gas_raw = m08.vikhlinin_mgas_msun(frac, cl["r500_mpc"] * 1000.0, cl["z"], cl["is_cc"])
                m_gas_r500 = m08.vikhlinin_mgas_msun(1.0, cl["r500_mpc"] * 1000.0, cl["z"], cl["is_cc"])
                f_star_over_gas = 0.39 * (cl["m500_1e14"] ** (-0.84))
                m_star = (f_star_over_gas * m_gas_r500) * (min(frac, 1.5) ** 0.6)
                m_bar = min(m_gas_raw + m_star, m08.F_BARYON_COSMIC * m_nfw)

                r_m = r_mpc * m08.MPC_M
                g_bar = m08.G_SI * (m_bar * m08.M_SUN_KG) / (r_m * r_m)
                g_nfw = m08.G_SI * (m_nfw * m08.M_SUN_KG) / (r_m * r_m)
                ae = a_eff(ph, A0_M_S2, phi0_best, p_best)
                g_void = g_bar * nu_mond(g_bar / ae)
                ratios.append(g_void / g_nfw)
                ae_list.append(ae / A0_M_S2)

            outskirt_ratios[f"{frac:.2f}R500"] = {
                "M_Void_over_M_NFW": round(statistics.median(ratios), 3),
                "a_eff_over_a0": round(statistics.median(ae_list), 3),
            }

        sweep_results.append(
            {
                "r_ta_boundary": tag,
                "best_phi0_c2": float(f"{phi0_best:.3e}"),
                "best_p": round(p_best, 3),
                "chi2_cov_161": round(best[1], 2),
                "red_chi2_161": round(best[1] / 159.0, 3),
                "lnZ_void": round(lnZ_void, 2),
                "lnB_vs_M3_hydro_lcdm": round(lnZ_void - lnZ_m3, 2),
                "lnB_vs_M4_hydro_lcdm_hse": round(lnZ_void - lnZ_m4, 2),
                "xcop_outskirt_profile": outskirt_ratios,
            }
        )

    ts_id = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_id = f"09_v21_turnaround_potential_{ts_id}"
    payload = {
        "run_id": run_id,
        "covariance_regime": "Strict V-1.2 (rho=0.70, sys=0.05 dex)",
        "ref_lnZ_M3": lnZ_m3,
        "ref_lnZ_M4": lnZ_m4,
        "sweep": sweep_results,
    }
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_file = RESULTS_DIR / f"{run_id}.json"
    out_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    best_entry = max(sweep_results, key=lambda x: x["lnZ_void"])
    r15 = best_entry["xcop_outskirt_profile"]["1.50R500"]["M_Void_over_M_NFW"]
    notes = (
        f"Turnaround-referenced potential sweep: best={best_entry['r_ta_boundary']} "
        f"(red_chi2={best_entry['red_chi2_161']}, lnB_M4={best_entry['lnB_vs_M4_hydro_lcdm_hse']:+.2f}, "
        f"M_Void/M_NFW at 1.5 R500={r15:.3f}x)"
    )
    ts_human = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    with RUN_INDEX_PATH.open("a", encoding="utf-8") as f:
        f.write(f"| `{run_id}` | {ts_human} | `{Path(__file__).name}` | PASS | `{out_file.name}` | {notes} |\n")

    print("=== TURNAROUND-REFERENCED POTENTIAL |Phi(r) - Phi(r_ta)| TEST ===")
    print(f"Saved report: {out_file}\n")
    print(
        f"{'Boundary r_ta':18s} | {'Phi_0/c^2':>9s} | {'p':>5s} | {'red_c2':>6s} | "
        f"{'lnB(M4)':>7s} | {'0.25R':>6s} | {'1.00R':>6s} | {'1.50R(R200)':>11s} | {'2.00R':>6s} | {'3.00R':>6s}"
    )
    print("-" * 104)
    for s in sweep_results:
        pr = s["xcop_outskirt_profile"]
        print(
            f"{s['r_ta_boundary']:18s} | {s['best_phi0_c2']:9.2e} | {s['best_p']:5.2f} | "
            f"{s['red_chi2_161']:6.3f} | {s['lnB_vs_M4_hydro_lcdm_hse']:+7.2f} | "
            f"{pr['0.25R500']['M_Void_over_M_NFW']:5.2f}x | {pr['1.00R500']['M_Void_over_M_NFW']:5.2f}x | "
            f"{pr['1.50R500']['M_Void_over_M_NFW']:10.2f}x | {pr['2.00R500']['M_Void_over_M_NFW']:5.2f}x | "
            f"{pr['3.00R500']['M_Void_over_M_NFW']:5.2f}x"
        )


if __name__ == "__main__":
    main()
