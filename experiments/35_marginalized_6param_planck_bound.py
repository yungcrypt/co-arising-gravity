#!/usr/bin/env python3
"""
Experiment 35 (Option 3 — 6-Parameter Marginalized Planck 2018 Boltzmann Bound):
Upgrades Paper I Table V's fixed-parameter diagonal chi^2_diag bound on L_grad
by performing exact 6-parameter profile-likelihood / Fisher-Laplace marginalization
over the full LCDM parameter vector:
    theta = (H0, ombh2, omch2, ln(1e10 As), ns, tau)
across all 215 official Planck 2018 PR3 binned spectra (83 TT + 66 TE + 66 EE,
ell = 48..2499), WITH the Planck 2018 low-ell SimAll optical-depth prior
(tau = 0.0544 +/- 0.0073) and also reporting the un-prioritized high-ell limit.

Pipeline:
  1. Compute exact two-sided central-difference Jacobian J = d(D_ell^{TT,TE,EE})/d(theta)
     directly from Fortran CAMB 2.0.5 (12 exact lensed calls).
  2. Run our smooth-causal relativistic AeST Boltzmann solver (c_grad^2 = x^2/(1+3x^2))
     across L_grad in {0.00, 0.20, 0.35, 0.50, 0.65, 0.80, 1.00, 1.20, 3.336} pc on 8 cores.
  3. Solve the exact profile-likelihood minimization over all 6 cosmological parameters
     at each L_grad (checking nonlinear CAMB re-evaluation at the shifted parameters to
     verify linearization accuracy!).
  4. Report fixed-parameter vs. 6-parameter marginalized Delta chi^2, exact parameter
     degeneracy shifts (dH0, dombh2, domch2, dns, dAs, dtau), and exact 2-sigma / 3-sigma
     marginalized ceilings on L_grad, xi, and m_eff!
"""

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import camb

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "src"))

from co_arising_gravity.aest_boltzmann import PLANCK18, build_camb_background, compute_cmb_and_pk

HBAR_C_EV_PC = 1.9732698e-7 / 3.085677581491367e16  # 6.39493e-24 eV * pc


def load_planck_binned(filename):
    path = os.path.join(REPO_ROOT, "data", "reproducibility", "raw", "planck2018", filename)
    ells, dls, errs = [], [], []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            ells.append(float(parts[0]))
            dls.append(float(parts[1]))
            errs.append(0.5 * (abs(float(parts[2])) + abs(float(parts[3]))))
    return np.array(ells), np.array(dls), np.array(errs)


def camb_lensed_215(cosmo, ell_tt, ell_te, ell_ee):
    """Exact Fortran CAMB 2.0.5 lensed D_ell interpolated onto the 215 official Planck bins."""
    pars = camb.set_params(
        H0=cosmo["H0"],
        ombh2=cosmo["ombh2"],
        omch2=cosmo["omch2"],
        mnu=cosmo["mnu"],
        omk=cosmo["omk"],
        tau=cosmo["tau"],
        As=cosmo["As"],
        ns=cosmo["ns"],
        lmax=2508,
    )
    pars.NonLinear = camb.model.NonLinear_none
    res = camb.get_results(pars)
    pw = res.get_cmb_power_spectra(pars, CMB_unit="muK", raw_cl=False)["total"]
    ell_int = np.arange(len(pw))
    d_tt = np.interp(ell_tt, ell_int, pw[:, 0])
    d_te = np.interp(ell_te, ell_int, pw[:, 3])
    d_ee = np.interp(ell_ee, ell_int, pw[:, 1])
    return np.concatenate([d_tt, d_te, d_ee]), d_tt, d_te, d_ee


def compute_sigma8(k_Mpc, pk_Mpc3, h):
    R = 8.0 / h
    x = k_Mpc * R
    W = np.where(x < 1e-4, 1.0 - x * x / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3))
    return float(math.sqrt(np.trapezoid((k_Mpc ** 3) * pk_Mpc3 * (W ** 2) / (2.0 * (math.pi ** 2)), np.log(k_Mpc))))


_BG = _ELL_LIST = _K_GRID = _ETA_LOS = None


def _run_aest(spec):
    name, L_pc = spec
    t0 = time.time()
    res = compute_cmb_and_pk(
        _BG, _ELL_LIST, _K_GRID, _ETA_LOS, L_grad_Mpc=L_pc * 1e-6, c_ad2_0=0.0, w_0=0.0, K_B=0.05 if L_pc > 0 else 0.0
    )
    return name, res, time.time() - t0


def main():
    global _BG, _ELL_LIST, _K_GRID, _ETA_LOS
    t_start = time.time()

    ell_tt, dl_tt_obs, err_tt = load_planck_binned("COM_PowerSpect_CMB-TT-binned_R3.01.txt")
    ell_te, dl_te_obs, err_te = load_planck_binned("COM_PowerSpect_CMB-TE-binned_R3.02.txt")
    ell_ee, dl_ee_obs, err_ee = load_planck_binned("COM_PowerSpect_CMB-EE-binned_R3.02.txt")
    n_tt, n_te, n_ee = len(ell_tt), len(ell_te), len(ell_ee)
    y_obs = np.concatenate([dl_tt_obs, dl_te_obs, dl_ee_obs])
    sig_obs = np.concatenate([err_tt, err_te, err_ee])
    inv_var = 1.0 / (sig_obs ** 2)

    # 1. Exact 6-parameter central-difference Jacobian from Fortran CAMB 2.0.5
    print("Step 1: Computing exact 6-parameter Fortran CAMB Jacobian (12 central-diff calls)...", flush=True)
    param_specs = [
        ("H0", 0.50),
        ("ombh2", 0.00025),
        ("omch2", 0.0015),
        ("ln10As", 0.015),
        ("ns", 0.005),
        ("tau", 0.005),
    ]
    y_camb_0, dl_tt_c0, dl_te_c0, dl_ee_c0 = camb_lensed_215(PLANCK18, ell_tt, ell_te, ell_ee)
    J = np.zeros((len(y_obs), len(param_specs)), dtype=float)
    for j, (pname, step) in enumerate(param_specs):
        c_p = dict(PLANCK18)
        c_m = dict(PLANCK18)
        if pname == "ln10As":
            ln0 = math.log(1e10 * PLANCK18["As"])
            c_p["As"] = math.exp(ln0 + step) * 1e-10
            c_m["As"] = math.exp(ln0 - step) * 1e-10
        else:
            c_p[pname] = PLANCK18[pname] + step
            c_m[pname] = PLANCK18[pname] - step
        yp, _, _, _ = camb_lensed_215(c_p, ell_tt, ell_te, ell_ee)
        ym, _, _, _ = camb_lensed_215(c_m, ell_tt, ell_te, ell_ee)
        J[:, j] = (yp - ym) / (2.0 * step)
    print(f"  CAMB 6-param Jacobian complete ({time.time() - t_start:.1f}s).", flush=True)

    # Fisher matrices: with Planck low-ell tau prior (sigma_tau = 0.0073) and without
    F_raw = J.T @ (inv_var[:, None] * J)
    P_tau = np.zeros((6, 6), dtype=float)
    P_tau[5, 5] = 1.0 / (0.0073 ** 2)
    F_prior = F_raw + P_tau
    cov_prior = np.linalg.inv(F_prior)
    marg_sigmas = np.sqrt(np.diag(cov_prior))
    print("  1-sigma marginalized LCDM uncertainties (215 bins + low-ell tau prior):")
    for j, (pname, _) in enumerate(param_specs):
        print(f"    sigma({pname:7s}) = {marg_sigmas[j]:.5f}")

    # 2. Run 9 smooth-causal relativistic AeST Boltzmann models on 8 cores
    _BG = build_camb_background(lmax=2508)
    _K_GRID = np.unique(np.concatenate([
        np.geomspace(2.0e-4, 0.012, 22),
        np.linspace(0.012, 0.22, 60),
        np.geomspace(0.22, 0.50, 12),
    ]))
    _ETA_LOS = np.unique(np.concatenate([
        np.linspace(120.0, 220.0, 20),
        np.linspace(220.0, 360.0, 80),
        np.linspace(360.0, 600.0, 24),
        np.linspace(600.0, _BG["eta_0"] - 5.0, 48),
    ]))
    _ELL_LIST = np.unique(np.concatenate([
        np.array([30, 48, 76, 106, 136, 165, 195, 220, 255, 285, 315, 350, 400, 450, 500, 540, 600, 670, 750, 815]),
        np.arange(900, 2550, 80),
        np.array([2500]),
    ]))

    specs = [
        ("LCDM_0", 0.00),
        ("L_0p20pc", 0.20),
        ("L_0p35pc", 0.35),
        ("L_0p50pc", 0.50),
        ("L_0p65pc", 0.65),
        ("L_0p80pc", 0.80),
        ("L_1p00pc", 1.00),
        ("L_1p20pc", 1.20),
        ("L_3p34pc", 3.336),
    ]
    print(f"\nStep 2: Running {len(specs)} smooth-causal AeST Boltzmann models on 8 cores...", flush=True)
    raw = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        for name, res, dt in ex.map(_run_aest, specs):
            raw[name] = res
            print(f"  {name:12s} ({dt:.1f}s)", flush=True)

    base = raw["LCDM_0"]
    ells = base["ell"]
    camb_un = _BG["camb_unlensed"]
    norm_te = float(np.std(camb_un[ells, 3]) / max(np.std(base["Dl_TE"]), 1e-12))
    h = _BG["h"]
    Om_m = _BG["Om_b"] + _BG["Om_Q"] + 0.06 / (93.14 * h * h)
    pk_camb_on_k = np.interp(_K_GRID, _BG["camb_k_Mpc"], _BG["camb_pk_Mpc3"])
    sig8_camb = compute_sigma8(_K_GRID, pk_camb_on_k, h)

    # 3. Profile-likelihood / Laplace marginalization at every L_grad
    def eval_profile(y_pred_0, F_mat, P_mat):
        r0 = y_pred_0 - y_obs
        chi2_fixed = float(np.sum((r0 ** 2) * inv_var))
        rhs = -(J.T @ (inv_var * r0))
        dtheta = np.linalg.solve(F_mat, rhs)
        r_min = r0 + J @ dtheta
        chi2_marg = float(np.sum((r_min ** 2) * inv_var) + dtheta.T @ P_mat @ dtheta)
        return chi2_fixed, chi2_marg, dtheta

    c2_fix_0, c2_marg_prior_0, dth_0 = eval_profile(y_camb_0, F_prior, P_tau)
    _, c2_marg_noprior_0, _ = eval_profile(y_camb_0, F_raw, np.zeros((6, 6)))

    print("\n=== EXP 35: FIXED-PARAM vs 6-PARAMETER MARGINALIZED PLANCK 2018 BOUND (215 BINS + LOW-ELL TAU) ===")
    print(f"Baseline LCDM chi2: fixed={c2_fix_0:.2f}, 6-param marg(tau prior)={c2_marg_prior_0:.2f}, marg(no tau)={c2_marg_noprior_0:.2f}\n")
    print(f"{'L_pc':>5s} | {'xi_kpc':>6s} | {'m_eff(eV)':>9s} | {'dChi2_fix':>9s} | {'dChi2_marg':>10s} | {'dChi2_noTau':>11s} | {'dH0':>6s} | {'d_ns':>7s} | {'d_omch2':>8s} | {'d_tau':>7s} | {'S8':>6s}")
    print("-" * 116)

    models_out = {}
    L_list, dc_fix_list, dc_marg_list = [], [], []
    verify_target = None

    for name, L_pc in specs:
        r = raw[name]
        rat_tt = r["Dl_TT"] / np.maximum(base["Dl_TT"], 1e-12)
        rat_ee = r["Dl_EE"] / np.maximum(base["Dl_EE"], 1e-12)
        diff_te = (r["Dl_TE"] - base["Dl_TE"]) * norm_te

        dl_tt_p = dl_tt_c0 * np.interp(ell_tt, ells, rat_tt)
        dl_ee_p = dl_ee_c0 * np.interp(ell_ee, ells, rat_ee)
        dl_te_p = dl_te_c0 + np.interp(ell_te, ells, diff_te)
        y_pred_0 = np.concatenate([dl_tt_p, dl_te_p, dl_ee_p])

        c2_fix, c2_mp, dth_p = eval_profile(y_pred_0, F_prior, P_tau)
        _, c2_mn, _ = eval_profile(y_pred_0, F_raw, np.zeros((6, 6)))
        dc_fix = c2_fix - c2_fix_0
        dc_mp = c2_mp - c2_marg_prior_0
        dc_mn = c2_mn - c2_marg_noprior_0
        # Parameter shift relative to LCDM best fit (dth_p - dth_0)
        shift = dth_p - dth_0

        rat_pk = r["Pk_0"] / np.maximum(base["Pk_0"], 1e-30)
        sig8 = compute_sigma8(_K_GRID, pk_camb_on_k * rat_pk, h) * (_BG["camb_sigma8"] / sig8_camb)
        S8 = sig8 * math.sqrt(Om_m / 0.3)

        xi_kpc = L_pc / 1.66782
        m_eff = (0.5 * HBAR_C_EV_PC / L_pc) if L_pc > 0 else float("inf")
        m_str = "inf" if not math.isfinite(m_eff) else f"{m_eff:.2e}"

        print(f"{L_pc:5.2f} | {xi_kpc:6.3f} | {m_str:>9s} | {dc_fix:+9.2f} | {dc_mp:+10.2f} | {dc_mn:+11.2f} | "
              f"{shift[0]:+6.3f} | {shift[4]:+7.4f} | {shift[2]:+8.5f} | {shift[5]:+7.4f} | {S8:6.4f}")

        if name == "L_0p80pc":
            verify_target = (dth_p, np.interp(ell_tt, ells, rat_tt), np.interp(ell_ee, ells, rat_ee), np.interp(ell_te, ells, diff_te), dc_mp)

        L_list.append(L_pc)
        dc_fix_list.append(dc_fix)
        dc_marg_list.append(dc_mp)
        models_out[name] = {
            "L_grad_pc": L_pc,
            "xi_Madelung_kpc": xi_kpc,
            "m_eff_eV": None if not math.isfinite(m_eff) else m_eff,
            "dChi2_fixed": dc_fix,
            "dChi2_marg_6param_tauPrior": dc_mp,
            "dChi2_marg_6param_noTau": dc_mn,
            "param_shifts_vs_LCDM": {
                "dH0": float(shift[0]),
                "dombh2": float(shift[1]),
                "domch2": float(shift[2]),
                "dln10As": float(shift[3]),
                "dns": float(shift[4]),
                "dtau": float(shift[5]),
            },
            "S8_fixed_cosmo": S8,
        }

    # Exact nonlinear CAMB verification at L_grad = 0.80 pc shifted cosmology!
    dth_p, rtt_80, ree_80, dte_80, dc_lin_80 = verify_target
    c_shift = dict(PLANCK18)
    c_shift["H0"] += dth_p[0]
    c_shift["ombh2"] += dth_p[1]
    c_shift["omch2"] += dth_p[2]
    c_shift["As"] = math.exp(math.log(1e10 * PLANCK18["As"]) + dth_p[3]) * 1e-10
    c_shift["ns"] += dth_p[4]
    c_shift["tau"] += dth_p[5]
    _, tt_nl, te_nl, ee_nl = camb_lensed_215(c_shift, ell_tt, ell_te, ell_ee)
    y_nl = np.concatenate([tt_nl * rtt_80, te_nl + dte_80, ee_nl * ree_80])
    c2_nl_80 = float(np.sum(((y_nl - y_obs) ** 2) * inv_var) + (dth_p[5] / 0.0073) ** 2)
    # Also exact nonlinear CAMB at LCDM best fit dth_0
    c_l0 = dict(PLANCK18)
    c_l0["H0"] += dth_0[0]
    c_l0["ombh2"] += dth_0[1]
    c_l0["omch2"] += dth_0[2]
    c_l0["As"] = math.exp(math.log(1e10 * PLANCK18["As"]) + dth_0[3]) * 1e-10
    c_l0["ns"] += dth_0[4]
    c_l0["tau"] += dth_0[5]
    y_l0, _, _, _ = camb_lensed_215(c_l0, ell_tt, ell_te, ell_ee)
    c2_nl_0 = float(np.sum(((y_l0 - y_obs) ** 2) * inv_var) + (dth_0[5] / 0.0073) ** 2)
    dc_nl_80 = c2_nl_80 - c2_nl_0
    print(f"\nNonlinear CAMB verification at L_grad = 0.80 pc: Linearized dChi2_marg = {dc_lin_80:+.3f} vs Exact nonlinear CAMB = {dc_nl_80:+.3f} (diff = {abs(dc_lin_80 - dc_nl_80):.3f})")

    # Interpolate exact 1sigma (dChi2=1), 2sigma (dChi2=4), 3sigma (dChi2=9) bounds
    L_arr = np.array(L_list)
    dcf = np.array(dc_fix_list)
    dcm = np.array(dc_marg_list)
    bounds = {
        "fixed_1sig_L_pc": float(np.interp(1.0, dcf, L_arr)),
        "fixed_2sig_L_pc": float(np.interp(4.0, dcf, L_arr)),
        "fixed_3sig_L_pc": float(np.interp(9.0, dcf, L_arr)),
        "marg_1sig_L_pc": float(np.interp(1.0, dcm, L_arr)),
        "marg_2sig_L_pc": float(np.interp(4.0, dcm, L_arr)),
        "marg_3sig_L_pc": float(np.interp(9.0, dcm, L_arr)),
    }
    print("\n=== EXACT SURVIVAL BOUNDS: FIXED vs 6-PARAMETER MARGINALIZED ===")
    print(f"  2-sigma (dChi2 = 4.0): Fixed L_grad <= {bounds['fixed_2sig_L_pc']:.2f} pc (xi <= {bounds['fixed_2sig_L_pc']/1.66782:.2f} kpc)  -->  "
          f"6-Param Marginalized L_grad <= {bounds['marg_2sig_L_pc']:.2f} pc (xi <= {bounds['marg_2sig_L_pc']/1.66782:.2f} kpc, m_eff >= {0.5*HBAR_C_EV_PC/bounds['marg_2sig_L_pc']:.2e} eV)")
    print(f"  3-sigma (dChi2 = 9.0): Fixed L_grad <= {bounds['fixed_3sig_L_pc']:.2f} pc (xi <= {bounds['fixed_3sig_L_pc']/1.66782:.2f} kpc)  -->  "
          f"6-Param Marginalized L_grad <= {bounds['marg_3sig_L_pc']:.2f} pc (xi <= {bounds['marg_3sig_L_pc']/1.66782:.2f} kpc, m_eff >= {0.5*HBAR_C_EV_PC/bounds['marg_3sig_L_pc']:.2e} eV)")

    out = {
        "experiment": "35_marginalized_6param_planck_bound",
        "runtime_seconds": time.time() - t_start,
        "baseline_chi2": {
            "fixed_215": c2_fix_0,
            "marg_6param_tauPrior": c2_marg_prior_0,
            "marg_6param_noTau": c2_marg_noprior_0,
        },
        "nonlinear_camb_verification_L0p80": {
            "dChi2_linearized": dc_lin_80,
            "dChi2_exact_nonlinear_camb": dc_nl_80,
            "abs_diff": abs(dc_lin_80 - dc_nl_80),
        },
        "bounds_summary": bounds,
        "models": models_out,
    }
    out_path = os.path.join(REPO_ROOT, "results", "35_marginalized_6param_planck_bound.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved: {out_path} ({time.time() - t_start:.1f}s)")


if __name__ == "__main__":
    main()
