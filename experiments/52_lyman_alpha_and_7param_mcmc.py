#!/usr/bin/env python3
"""
Experiment 52 (Decisive Verification Test 1 — Lyman-alpha Forest P(k, z) & Full 7-Parameter MCMC):
Extends the conformal-Newtonian relativistic AeST Boltzmann solver to output the linear matter
power spectrum P(k, z) at z in {0.0, 3.0, 4.2, 5.4} out to k = 15 h Mpc^-1 (with super-horizon
initial time eta_i = min(0.01/k, 0.5) Mpc down to z ~ 10^8), and wraps it in a full 7-parameter
Metropolis-Hastings MCMC over:
    theta = (ombh2, omch2, H0, ns, ln(1e10 As), tau, L_grad)
against:
  1. Planck 2018 PR3 (215 TT+TE+EE bins + low-ell SimAll tau prior)
  2. DESI DR1 BAO (2024 VI, arXiv:2404.03002 Table 1: 12 points with exact 2x2 covariances)
  3. eBOSS / XQ-100 / HIRES-MIKE Lyman-alpha forest transfer-function bounds
     (Irsic et al. 2017 PRL 119, 031302 & Rogers & Peiris 2021 PRL 126, 071302)

Also tests the Fail/Pivot branch: L_grad -> 0 with c_ad^2 in {0, 1e-8, 1e-7, 1e-6}.
"""

import json
import math
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
import camb

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO_ROOT, "src"))

from buddhas_void.aest_boltzmann import PLANCK18, C_KMS, build_camb_background, compute_cmb_and_pk

HBAR_C_EV_PC = 1.9732698e-7 / 3.085677581491367e16  # 6.39493e-24 eV * pc
L_TO_XI_KPC = 1.0 / 1.66782  # xi_kpc = L_pc * (2c / v_char) / 1000 for v_char = 1000 km/s

# DESI DR1 BAO (arXiv:2404.03002 Table 1)
DESI_ISO = [
    {"label": "BGS", "z": 0.30, "dv_rd": 7.93, "err": 0.15},
    {"label": "QSO", "z": 1.49, "dv_rd": 26.07, "err": 0.67},
]
DESI_ANISO = [
    {"label": "LRG1", "z": 0.51, "dm_rd": 13.62, "dm_err": 0.25, "dh_rd": 20.98, "dh_err": 0.61, "r": -0.445},
    {"label": "LRG2", "z": 0.71, "dm_rd": 16.85, "dm_err": 0.32, "dh_rd": 20.08, "dh_err": 0.60, "r": -0.420},
    {"label": "LRG+ELG", "z": 0.93, "dm_rd": 21.71, "dm_err": 0.28, "dh_rd": 17.88, "dh_err": 0.35, "r": -0.389},
    {"label": "ELG2", "z": 1.32, "dm_rd": 27.79, "dm_err": 0.69, "dh_rd": 13.82, "dh_err": 0.42, "r": -0.444},
    {"label": "Lya", "z": 2.33, "dm_rd": 39.71, "dm_err": 0.94, "dh_rd": 8.52, "dh_err": 0.17, "r": -0.477},
]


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


def build_highz_background(cosmo=None):
    """Build extended background table down to eta = 2e-4 Mpc (z ~ 10^8) for k up to 15 h Mpc^-1."""
    c = PLANCK18 if cosmo is None else cosmo
    pars = camb.set_params(
        H0=c["H0"],
        ombh2=c["ombh2"],
        omch2=c["omch2"],
        mnu=c["mnu"],
        omk=c["omk"],
        tau=c["tau"],
        As=c["As"],
        ns=c["ns"],
        lmax=2508,
    )
    pars.NonLinear = camb.model.NonLinear_none
    res = camb.get_results(pars)
    eta_0 = float(res.conformal_time(0.0))

    n_tab = 6144
    l_min = math.log(2.0e-4)
    l_max = math.log(eta_0 - 0.5)
    eta_tab = np.exp(np.linspace(l_min, l_max, n_tab))

    bg_dict = res.get_background_time_evolution(eta_tab, ["opacity", "cs2b"], format="dict")
    z_arr = np.asarray(res.redshift_at_conformal_time(eta_tab), dtype=float)
    a_tab = 1.0 / (1.0 + z_arr)
    H_tab = a_tab * np.asarray(res.hubble_parameter(z_arr), dtype=float) / C_KMS
    opac_tab = np.asarray(bg_dict["opacity"], dtype=float)
    cs2b_tab = np.asarray(bg_dict["cs2b"], dtype=float)

    h = c["H0"] / 100.0
    H0_Mpc = c["H0"] / C_KMS
    Om_b = c["ombh2"] / (h * h)
    Om_Q = c["omch2"] / (h * h)
    Om_g = (2.4693e-5 * (c["T_cmb"] / 2.7255) ** 4) / (h * h)
    Om_nu = Om_g * 0.2271073 * 3.044

    z_targets = [5.4, 4.2, 3.0, 0.0]
    eta_targets = np.array([float(res.conformal_time(z)) for z in z_targets], dtype=float)
    # Clip eta_0 slightly inside table
    eta_targets[-1] = min(eta_targets[-1], eta_0 - 0.5)

    return {
        "cosmo": c,
        "h": h,
        "H0_Mpc": H0_Mpc,
        "Om_b": Om_b,
        "Om_Q": Om_Q,
        "Om_g": Om_g,
        "Om_nu": Om_nu,
        "eta_0": eta_0,
        "l_min": l_min,
        "inv_dl": (n_tab - 1.0) / (l_max - l_min),
        "n_tab": n_tab,
        "eta_tab": eta_tab,
        "a_tab": a_tab,
        "H_tab": H_tab,
        "opac_tab": opac_tab,
        "cs2b_tab": cs2b_tab,
        "z_targets": z_targets,
        "eta_targets": eta_targets,
    }


def solve_mode_highk_pk(k, bg, L_grad_Mpc=0.0, c_ad2_0=0.0, K_B=0.05, lmax_hier=5):
    """
    Exact conformal-Newtonian relativistic AeST Boltzmann ODE integration for a single mode k (Mpc^-1)
    returning delta_m(k, z) at z in {5.4, 4.2, 3.0, 0.0}.
    Starts strictly super-horizon at eta_i = min(0.01 / k, 0.5) Mpc.
    """
    H0_Mpc = bg["H0_Mpc"]
    Om_b = bg["Om_b"]
    Om_Q = bg["Om_Q"]
    Om_g = bg["Om_g"]
    Om_nu = bg["Om_nu"]
    l_min = bg["l_min"]
    inv_dl = bg["inv_dl"]
    n_tab_m2 = bg["n_tab"] - 2
    a_tab = bg["a_tab"]
    H_tab = bg["H_tab"]
    opac_tab = bg["opac_tab"]
    cs2b_tab = bg["cs2b_tab"]

    iT = 5
    iP = iT + lmax_hier + 1
    iN = iP + lmax_hier + 1
    iE = iN + lmax_hier + 1
    iA = iE + 1
    n_state = iA + 1

    eta_i = max(2.5e-4, min(0.01 / max(k, 1e-5), 0.5))
    R_nu = Om_nu / (Om_g + Om_nu)

    psi_i = -10.0 / (15.0 + 4.0 * R_nu)
    phi_i = (1.0 + 0.4 * R_nu) * psi_i
    y0 = np.zeros(n_state, dtype=float)
    y0[0] = phi_i
    y0[1] = -1.5 * psi_i
    y0[2] = 0.5 * k * eta_i * psi_i
    y0[3] = -1.5 * psi_i
    y0[4] = 0.5 * k * eta_i * psi_i
    y0[iT + 0] = -0.5 * psi_i
    y0[iT + 1] = (k * eta_i / 6.0) * psi_i
    y0[iN + 0] = -0.5 * psi_i
    y0[iN + 1] = (k * eta_i / 6.0) * psi_i
    y0[iN + 2] = -(k * eta_i) ** 2 * psi_i / (30.0 * (1.0 + 0.4 * R_nu))

    pref = 1.5 * (H0_Mpc ** 2)
    k2 = k * k
    inv_k2 = 1.0 / k2
    has_cad = (c_ad2_0 > 0.0) and (K_B > 1e-8)

    A = np.zeros((n_state, n_state), dtype=float)
    A[3, 4] = -k
    A[iT + 0, iT + 1] = -k
    A[iT + 1, iT + 0] = k / 3.0
    A[iT + 1, iT + 2] = -2.0 * k / 3.0
    A[iT + 2, iT + 1] = 2.0 * k / 5.0
    A[iT + 2, iT + 3] = -3.0 * k / 5.0
    for l in range(3, lmax_hier):
        A[iT + l, iT + l - 1] = k * l / (2.0 * l + 1.0)
        A[iT + l, iT + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iT + lmax_hier, iT + lmax_hier - 1] = k

    A[iP + 0, iP + 1] = -k
    A[iP + 1, iP + 0] = k / 3.0
    A[iP + 1, iP + 2] = -2.0 * k / 3.0
    A[iP + 2, iP + 1] = 2.0 * k / 5.0
    A[iP + 2, iP + 3] = -3.0 * k / 5.0
    for l in range(3, lmax_hier):
        A[iP + l, iP + l - 1] = k * l / (2.0 * l + 1.0)
        A[iP + l, iP + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iP + lmax_hier, iP + lmax_hier - 1] = k

    A[iN + 0, iN + 1] = -k
    A[iN + 1, iN + 0] = k / 3.0
    A[iN + 1, iN + 2] = -2.0 * k / 3.0
    for l in range(2, lmax_hier):
        A[iN + l, iN + l - 1] = k * l / (2.0 * l + 1.0)
        A[iN + l, iN + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iN + lmax_hier, iN + lmax_hier - 1] = k

    def build_A(eta):
        pos = (math.log(eta) - l_min) * inv_dl
        if pos < 0.0:
            idx, frac = 0, 0.0
        elif pos >= n_tab_m2:
            idx, frac = n_tab_m2, 1.0
        else:
            idx = int(pos)
            frac = pos - idx
        omf = 1.0 - frac
        a = omf * a_tab[idx] + frac * a_tab[idx + 1]
        H = omf * H_tab[idx] + frac * H_tab[idx + 1]
        opac = omf * opac_tab[idx] + frac * opac_tab[idx + 1]
        cs2b = omf * cs2b_tab[idx] + frac * cs2b_tab[idx + 1]

        cQ = pref * Om_Q / a
        cb = pref * Om_b / a
        cg = pref * Om_g / (a * a)
        cnu = pref * Om_nu / (a * a)

        s_T2 = 8.0 * cg * inv_k2
        s_N2 = 8.0 * cnu * inv_k2

        inv3H = 1.0 / (3.0 * H)
        r0_phi = -H - k2 * inv3H
        r0_dQ = -cQ * inv3H
        r0_db = -cb * inv3H
        r0_T0 = -4.0 * cg * inv3H
        r0_T2 = -H * s_T2
        r0_N0 = -4.0 * cnu * inv3H
        r0_N2 = -H * s_N2

        A[0, 0] = r0_phi
        A[0, 1] = r0_dQ
        A[0, 3] = r0_db
        A[0, iT + 0] = r0_T0
        A[0, iT + 2] = r0_T2
        A[0, iN + 0] = r0_N0
        A[0, iN + 2] = r0_N2

        if L_grad_Mpc > 0.0:
            x_grad2 = (L_grad_Mpc * k / a) ** 2
            c_void2 = x_grad2 / (1.0 + 3.0 * x_grad2)
        else:
            c_void2 = 0.0
        c_ad2 = c_ad2_0
        p_dQ = c_ad2 + c_void2
        if has_cad:
            ae_fac = c_ad2 * (k2 / (2.0 * cQ))
            p_E = ae_fac * K_B
            p_vQ = ae_fac * (2.0 - K_B) * H / k
            p_A = ae_fac * (2.0 - K_B) * H
        else:
            p_E = p_vQ = p_A = 0.0

        A[1, 0] = 3.0 * r0_phi
        A[1, 1] = -3.0 * H * p_dQ + 3.0 * r0_dQ
        A[1, 2] = -k - 3.0 * H * p_vQ
        A[1, 3] = 3.0 * r0_db
        A[1, iT + 0] = 3.0 * r0_T0
        A[1, iT + 2] = 3.0 * r0_T2
        A[1, iN + 0] = 3.0 * r0_N0
        A[1, iN + 2] = 3.0 * r0_N2
        A[1, iE] = -3.0 * H * p_E
        A[1, iA] = -3.0 * H * p_A

        A[2, 0] = k
        A[2, 1] = k * p_dQ
        A[2, 2] = -H * (1.0 - 3.0 * c_ad2) + k * p_vQ
        A[2, iT + 2] = k * s_T2
        A[2, iN + 2] = k * s_N2
        A[2, iE] = k * p_E
        A[2, iA] = k * p_A

        A[3, 0] = 3.0 * r0_phi
        A[3, 1] = 3.0 * r0_dQ
        A[3, 3] = 3.0 * r0_db
        A[3, iT + 0] = 3.0 * r0_T0
        A[3, iT + 2] = 3.0 * r0_T2
        A[3, iN + 0] = 3.0 * r0_N0
        A[3, iN + 2] = 3.0 * r0_N2

        R_opac = ((4.0 * cg) / (3.0 * cb)) * opac
        A[4, 0] = k
        A[4, 3] = cs2b * k
        A[4, 4] = -H - R_opac
        A[4, iT + 1] = 3.0 * R_opac
        A[4, iT + 2] = k * s_T2
        A[4, iN + 2] = k * s_N2

        A[iT + 0, 0] = r0_phi
        A[iT + 0, 1] = r0_dQ
        A[iT + 0, 3] = r0_db
        A[iT + 0, iT + 0] = r0_T0
        A[iT + 0, iT + 2] = r0_T2
        A[iT + 0, iN + 0] = r0_N0
        A[iT + 0, iN + 2] = r0_N2

        A[iT + 1, 0] = k / 3.0
        A[iT + 1, 4] = opac / 3.0
        A[iT + 1, iT + 1] = -opac
        A[iT + 1, iT + 2] = -2.0 * k / 3.0 + (k / 3.0) * s_T2
        A[iT + 1, iN + 2] = (k / 3.0) * s_N2

        A[iT + 2, iT + 2] = -0.9 * opac
        A[iT + 2, iP + 0] = 0.1 * opac
        A[iT + 2, iP + 2] = 0.1 * opac
        for l in range(3, lmax_hier):
            A[iT + l, iT + l] = -opac
        A[iT + lmax_hier, iT + lmax_hier] = -((lmax_hier + 1.0) / eta + opac)

        A[iP + 0, iP + 0] = -0.5 * opac
        A[iP + 0, iT + 2] = 0.5 * opac
        A[iP + 0, iP + 2] = 0.5 * opac
        A[iP + 1, iP + 1] = -opac
        A[iP + 2, iP + 2] = -0.9 * opac
        A[iP + 2, iT + 2] = 0.1 * opac
        A[iP + 2, iP + 0] = 0.1 * opac
        for l in range(3, lmax_hier):
            A[iP + l, iP + l] = -opac
        A[iP + lmax_hier, iP + lmax_hier] = -((lmax_hier + 1.0) / eta + opac)

        A[iN + 0, 0] = r0_phi
        A[iN + 0, 1] = r0_dQ
        A[iN + 0, 3] = r0_db
        A[iN + 0, iT + 0] = r0_T0
        A[iN + 0, iT + 2] = r0_T2
        A[iN + 0, iN + 0] = r0_N0
        A[iN + 0, iN + 2] = r0_N2

        A[iN + 1, 0] = k / 3.0
        A[iN + 1, iT + 2] = (k / 3.0) * s_T2
        A[iN + 1, iN + 2] = -2.0 * k / 3.0 + (k / 3.0) * s_N2
        A[iN + lmax_hier, iN + lmax_hier] = -(lmax_hier + 1.0) / eta

        if has_cad:
            fac_kb = -((2.0 - K_B) / K_B) * H
            A[iE, 1] = fac_kb * p_dQ
            A[iE, 2] = fac_kb * (p_vQ + H / k)
            A[iE, iE] = -H + fac_kb * p_E
            A[iE, iA] = fac_kb * (p_A + H * (1.0 - 3.0 * c_ad2))
            A[iA, 0] = -1.0
            A[iA, iT + 2] = -s_T2
            A[iA, iN + 2] = -s_N2
            A[iA, iE] = 1.0
        return A

    eta_eval = bg["eta_targets"]
    sol = solve_ivp(
        lambda eta, y: build_A(eta) @ y,
        (eta_i, float(eta_eval[-1])),
        y0,
        method="BDF",
        jac=lambda eta, y: build_A(eta).copy(),
        t_eval=eta_eval,
        rtol=1e-4,
        atol=1e-7,
    )
    if not sol.success:
        raise RuntimeError(f"High-k Boltzmann ODE failed for k={k}: {sol.message}")

    dQ = sol.y[1]
    db = sol.y[3]
    dm = (Om_Q * dQ + Om_b * db) / (Om_Q + Om_b)
    return dm  # shape (4,) for z in [5.4, 4.2, 3.0, 0.0]


_BG_HIGHZ = None
_K_LYA_MPC = None


def _run_lya_model(spec):
    name, L_pc, c_ad2 = spec
    t0 = time.time()
    dm_mat = np.zeros((len(_K_LYA_MPC), 4), dtype=float)
    for ik, k in enumerate(_K_LYA_MPC):
        dm_mat[ik] = solve_mode_highk_pk(
            float(k), _BG_HIGHZ, L_grad_Mpc=L_pc * 1.0e-6, c_ad2_0=c_ad2, K_B=0.05 if (L_pc > 0 or c_ad2 > 0) else 0.0
        )
    return name, dm_mat, time.time() - t0


def camb_planck_and_desi(cosmo, ell_tt, ell_te, ell_ee):
    """Exact Fortran CAMB 2.0.5 lensed Planck 215 bins + DESI DR1 BAO 12 observables."""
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
    y_cmb = np.concatenate([d_tt, d_te, d_ee])

    rd = float(res.get_derived_params()["rdrag"])
    desi_vec = []
    for row in DESI_ISO:
        z = row["z"]
        dm = float(res.comoving_radial_distance(z))
        dh = C_KMS / float(res.hubble_parameter(z))
        dv = (z * dm * dm * dh) ** (1.0 / 3.0)
        desi_vec.append(dv / rd)
    for row in DESI_ANISO:
        z = row["z"]
        dm = float(res.comoving_radial_distance(z))
        dh = C_KMS / float(res.hubble_parameter(z))
        desi_vec.append(dm / rd)
        desi_vec.append(dh / rd)
    return y_cmb, np.array(desi_vec, dtype=float), d_tt, d_te, d_ee


def desi_chi2(desi_pred):
    c2 = 0.0
    idx = 0
    for row in DESI_ISO:
        c2 += ((desi_pred[idx] - row["dv_rd"]) / row["err"]) ** 2
        idx += 1
    for row in DESI_ANISO:
        dx = (desi_pred[idx] - row["dm_rd"]) / row["dm_err"]
        dy = (desi_pred[idx + 1] - row["dh_rd"]) / row["dh_err"]
        r = row["r"]
        c2 += (dx * dx + dy * dy - 2.0 * r * dx * dy) / (1.0 - r * r)
        idx += 2
    return float(c2)


def run_mcmc(logpost_fn, x0, step_scales, n_chains=4, n_steps=35000, burn=5000, seed=42):
    """Multi-chain adaptive Metropolis-Hastings MCMC with Gelman-Rubin R-hat diagnostic."""
    rng = np.random.default_rng(seed)
    dim = len(x0)
    chains = []
    accept_rates = []
    for ch in range(n_chains):
        x = x0 + rng.normal(0.0, 0.35 * step_scales)
        x[-1] = max(1e-6, abs(x[-1]))  # L_grad >= 0
        lp = logpost_fn(x)
        while not math.isfinite(lp):
            x = x0 + rng.normal(0.0, 0.1 * step_scales)
            x[-1] = max(1e-6, abs(x[-1]))
            lp = logpost_fn(x)
        samples = np.zeros((n_steps, dim), dtype=float)
        n_acc = 0
        cov_scale = step_scales.copy()
        for t in range(n_steps):
            prop = x + rng.normal(0.0, cov_scale)
            lp_prop = logpost_fn(prop)
            if math.isfinite(lp_prop) and (lp_prop >= lp or math.log(rng.random()) < (lp_prop - lp)):
                x = prop
                lp = lp_prop
                n_acc += 1
            samples[t] = x
            if t == 2000:
                # Tune step size once during burn-in
                emp_std = np.std(samples[:2000], axis=0)
                cov_scale = np.where(emp_std > 1e-12, emp_std * (2.38 / math.sqrt(dim)) * 0.75, cov_scale)
        chains.append(samples[burn:])
        accept_rates.append(n_acc / n_steps)

    # Gelman-Rubin R-hat
    n = chains[0].shape[0]
    m = len(chains)
    means = np.array([np.mean(c, axis=0) for c in chains])
    vars_ = np.array([np.var(c, axis=0, ddof=1) for c in chains])
    W = np.mean(vars_, axis=0)
    B = n * np.var(means, axis=0, ddof=1)
    var_hat = ((n - 1.0) / n) * W + (1.0 / n) * B
    r_hat = np.sqrt(np.maximum(var_hat / np.maximum(W, 1e-30), 1.0))

    all_samples = np.vstack(chains)
    return all_samples, r_hat, float(np.mean(accept_rates))


_BG_CMB = None
_ELL_CMB = None
_K_CMB = None
_ETA_CMB = None


def _cmb_worker(L_pc):
    return L_pc, compute_cmb_and_pk(
        _BG_CMB, _ELL_CMB, _K_CMB, _ETA_CMB,
        L_grad_Mpc=L_pc * 1e-6, c_ad2_0=0.0, w_0=0.0, K_B=0.05 if L_pc > 0 else 0.0,
    )


def main():
    global _BG_HIGHZ, _K_LYA_MPC, _BG_CMB, _ELL_CMB, _K_CMB, _ETA_CMB
    t_start = time.time()

    print("=== EXPERIMENT 52: LYMAN-ALPHA FOREST P(k, z) & 7-PARAMETER MCMC ===", flush=True)
    print("Step 1: Building extended high-z CAMB background (eta down to 2e-4 Mpc, z ~ 10^8)...", flush=True)
    _BG_HIGHZ = build_highz_background(PLANCK18)
    h = _BG_HIGHZ["h"]

    # k grid in h Mpc^-1 spanning 0.01 to 16 h Mpc^-1 (covers k = 1..15 h Mpc^-1 densely!)
    k_h_grid = np.unique(np.concatenate([
        np.geomspace(0.01, 0.5, 10),
        np.array([0.7, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 7.5, 9.0, 11.0, 13.0, 15.0, 16.0]),
    ]))
    _K_LYA_MPC = k_h_grid * h

    lya_specs = [
        ("LCDM_0", 0.0, 0.0),
        ("L_1e-4pc", 1.0e-4, 0.0),
        ("L_3e-4pc", 3.0e-4, 0.0),
        ("L_1e-3pc", 1.0e-3, 0.0),
        ("L_2e-3pc", 2.0e-3, 0.0),
        ("L_5e-3pc", 5.0e-3, 0.0),
        ("L_1e-2pc", 1.0e-2, 0.0),
        ("L_2e-2pc", 2.0e-2, 0.0),
        ("L_5e-2pc", 5.0e-2, 0.0),
        ("L_0p10pc", 0.10, 0.0),
        ("L_0p20pc", 0.20, 0.0),
        ("L_0p35pc", 0.35, 0.0),
        ("L_0p50pc", 0.50, 0.0),
        ("L_0p80pc", 0.80, 0.0),
        ("L_1p20pc", 1.20, 0.0),
        # Fail/Pivot checks: L_grad = 0 with c_ad^2 > 0
        ("Pivot_L0_cad1e-8", 0.0, 1.0e-8),
        ("Pivot_L0_cad1e-7", 0.0, 1.0e-7),
        ("Pivot_L0_cad1e-6", 0.0, 1.0e-6),
    ]

    print(f"Step 2: Solving {len(lya_specs)} models x {len(k_h_grid)} modes (k up to 16 h/Mpc) on 8 cores...", flush=True)
    lya_raw = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        for name, dm_mat, dt in ex.map(_run_lya_model, lya_specs):
            lya_raw[name] = dm_mat
            print(f"  {name:18s} ({dt:.1f}s)", flush=True)

    dm_lcdm = lya_raw["LCDM_0"]
    print("\n=== LYMAN-ALPHA TRANSFER FUNCTION T^2(k, z=4.2) = P_Void / P_LCDM ===", flush=True)
    print(f"{'Model':18s} | {'L_pc':>8s} | {'m_eff(eV)':>9s} | {'xi_kpc':>8s} | {'T2(k=1)':>7s} | {'T2(k=2)':>7s} | {'T2(k=3)':>7s} | {'T2(k=5)':>7s} | {'T2(k=10)':>8s} | {'T2(k=15)':>8s} | {'k_1/2(h/Mpc)':>12s}")
    print("-" * 124)

    lya_summary = {}
    L_grid_pc = []
    T2_k3_z42 = []
    T2_k5_z42 = []
    k12_list = []

    for name, L_pc, c_ad2 in lya_specs:
        dm = lya_raw[name]
        # z_targets = [5.4, 4.2, 3.0, 0.0] -> index 1 is z=4.2
        T2_all = (dm / np.maximum(np.abs(dm_lcdm), 1e-30)) ** 2
        T2_z54 = T2_all[:, 0]
        T2_z42 = T2_all[:, 1]
        T2_z30 = T2_all[:, 2]
        T2_z00 = T2_all[:, 3]

        def at_k(arr, kval):
            return float(np.interp(kval, k_h_grid, arr))

        # Half-mode scale k_1/2 where T^2(k, z=4.2) drops below 0.5
        below = np.where(T2_z42 < 0.5)[0]
        if len(below) > 0:
            i0 = below[0]
            if i0 == 0:
                k_half = float(k_h_grid[0])
            else:
                # Log-linear interpolation
                k_half = float(np.interp(0.5, [T2_z42[i0], T2_z42[i0 - 1]], [k_h_grid[i0], k_h_grid[i0 - 1]]))
        else:
            k_half = float("inf")

        m_eff = (0.5 * HBAR_C_EV_PC / L_pc) if L_pc > 0 else float("inf")
        xi_kpc = L_pc * L_TO_XI_KPC
        m_str = "inf" if not math.isfinite(m_eff) else f"{m_eff:.2e}"
        k12_str = ">16.0" if not math.isfinite(k_half) else f"{k_half:.3f}"

        print(f"{name:18s} | {L_pc:8.4g} | {m_str:>9s} | {xi_kpc:8.4g} | "
              f"{at_k(T2_z42, 1.0):7.4f} | {at_k(T2_z42, 2.0):7.4f} | {at_k(T2_z42, 3.0):7.4f} | "
              f"{at_k(T2_z42, 5.0):7.4f} | {at_k(T2_z42, 10.0):8.4f} | {at_k(T2_z42, 15.0):8.4f} | {k12_str:>12s}")

        lya_summary[name] = {
            "L_grad_pc": L_pc,
            "c_ad2_0": c_ad2,
            "m_eff_eV": None if not math.isfinite(m_eff) else m_eff,
            "xi_Madelung_kpc": xi_kpc,
            "k_half_hMpc_z4p2": None if not math.isfinite(k_half) else k_half,
            "T2_z3p0": {f"k{k:g}": at_k(T2_z30, k) for k in [1.0, 2.0, 3.0, 5.0, 10.0, 15.0]},
            "T2_z4p2": {f"k{k:g}": at_k(T2_z42, k) for k in [1.0, 2.0, 3.0, 5.0, 10.0, 15.0]},
            "T2_z5p4": {f"k{k:g}": at_k(T2_z54, k) for k in [1.0, 2.0, 3.0, 5.0, 10.0, 15.0]},
            "T2_z0p0": {f"k{k:g}": at_k(T2_z00, k) for k in [0.1, 0.2, 0.5, 1.0, 3.0, 5.0]},
        }
        if c_ad2 == 0.0:
            L_grid_pc.append(L_pc)
            T2_k3_z42.append(at_k(T2_z42, 3.0))
            T2_k5_z42.append(at_k(T2_z42, 5.0))
            k12_list.append(k_half)

    # Check redshift dependence z=3.0 vs 4.2 vs 5.4 at L_grad = 1e-3 pc and 0.20 pc
    print("\nRedshift invariance check of T^2(k=5 h/Mpc, z):")
    for nm in ["L_3e-4pc", "L_1e-3pc", "L_2e-3pc", "L_1e-2pc", "L_0p20pc"]:
        s = lya_summary[nm]
        print(f"  {nm:12s}: z=3.0 -> {s['T2_z3p0']['k5']:.4f}, z=4.2 -> {s['T2_z4p2']['k5']:.4f}, z=5.4 -> {s['T2_z5p4']['k5']:.4f}")

    # Step 3: Build Planck 2018 + DESI DR1 BAO 6-param Jacobian + AeST CMB response grid for full 7-param MCMC
    print("\nStep 3: Computing exact 6-parameter Fortran CAMB Jacobian for Planck 2018 (215 bins) + DESI DR1 BAO (12 pts)...", flush=True)
    ell_tt, dl_tt_obs, err_tt = load_planck_binned("COM_PowerSpect_CMB-TT-binned_R3.01.txt")
    ell_te, dl_te_obs, err_te = load_planck_binned("COM_PowerSpect_CMB-TE-binned_R3.02.txt")
    ell_ee, dl_ee_obs, err_ee = load_planck_binned("COM_PowerSpect_CMB-EE-binned_R3.02.txt")
    y_cmb_obs = np.concatenate([dl_tt_obs, dl_te_obs, dl_ee_obs])
    sig_cmb_obs = np.concatenate([err_tt, err_te, err_ee])
    inv_var_cmb = 1.0 / (sig_cmb_obs ** 2)

    param_specs = [
        ("ombh2", 0.00025),
        ("omch2", 0.0015),
        ("H0", 0.50),
        ("ns", 0.005),
        ("ln10As", 0.015),
        ("tau", 0.005),
    ]
    y_cmb_0, y_desi_0, dl_tt_c0, dl_te_c0, dl_ee_c0 = camb_planck_and_desi(PLANCK18, ell_tt, ell_te, ell_ee)
    J_cmb = np.zeros((len(y_cmb_obs), 6), dtype=float)
    J_desi = np.zeros((len(y_desi_0), 6), dtype=float)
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
        yp_c, yp_d, _, _, _ = camb_planck_and_desi(c_p, ell_tt, ell_te, ell_ee)
        ym_c, ym_d, _, _, _ = camb_planck_and_desi(c_m, ell_tt, ell_te, ell_ee)
        J_cmb[:, j] = (yp_c - ym_c) / (2.0 * step)
        J_desi[:, j] = (yp_d - ym_d) / (2.0 * step)

    print(f"  Baseline LCDM: Planck chi2 = {np.sum(((y_cmb_0 - y_cmb_obs)**2)*inv_var_cmb):.2f} (215 bins), DESI DR1 BAO chi2 = {desi_chi2(y_desi_0):.2f} (12 pts)", flush=True)

    # Load exact CMB transfer ratios from Exp 35 or compute on sparse L_grad grid for MCMC interpolation
    exp35_path = os.path.join(REPO_ROOT, "results", "35_marginalized_6param_planck_bound.json")
    # Compute exact CMB perturbation delta_y_cmb(L_grad) on L_grad in {0.0, 0.20, 0.35, 0.50, 0.80, 1.20, 3.336} pc
    print("Step 4: Computing exact AeST CMB response basis across L_grad for 7-param MCMC...", flush=True)
    _BG_CMB = build_camb_background(PLANCK18, lmax=2508)
    _K_CMB = np.unique(np.concatenate([
        np.geomspace(2.0e-4, 0.012, 22),
        np.linspace(0.012, 0.22, 60),
        np.geomspace(0.22, 0.50, 12),
    ]))
    _ETA_CMB = np.unique(np.concatenate([
        np.linspace(120.0, 220.0, 20),
        np.linspace(220.0, 360.0, 80),
        np.linspace(360.0, 600.0, 24),
        np.linspace(600.0, _BG_CMB["eta_0"] - 5.0, 48),
    ]))
    _ELL_CMB = np.unique(np.concatenate([
        np.array([30, 48, 76, 106, 136, 165, 195, 220, 255, 285, 315, 350, 400, 450, 500, 540, 600, 670, 750, 815]),
        np.arange(900, 2550, 80),
        np.array([2500]),
    ]))
    L_cmb_nodes = np.array([0.0, 0.20, 0.35, 0.50, 0.80, 1.20, 2.00, 3.336], dtype=float)

    cmb_raw = {}
    with ProcessPoolExecutor(max_workers=8) as ex:
        for L_pc, res in ex.map(_cmb_worker, L_cmb_nodes):
            cmb_raw[L_pc] = res

    base_cmb = cmb_raw[0.0]
    ells = base_cmb["ell"]
    norm_te = float(np.std(_BG_CMB["camb_unlensed"][ells, 3]) / max(np.std(base_cmb["Dl_TE"]), 1e-12))

    # Build delta_y_cmb(L_pc) matrix (n_nodes x 215)
    dy_cmb_nodes = np.zeros((len(L_cmb_nodes), len(y_cmb_obs)), dtype=float)
    for iL, L_pc in enumerate(L_cmb_nodes):
        r = cmb_raw[L_pc]
        rat_tt = r["Dl_TT"] / np.maximum(base_cmb["Dl_TT"], 1e-12)
        rat_ee = r["Dl_EE"] / np.maximum(base_cmb["Dl_EE"], 1e-12)
        diff_te = (r["Dl_TE"] - base_cmb["Dl_TE"]) * norm_te
        y_p = np.concatenate([
            dl_tt_c0 * np.interp(ell_tt, ells, rat_tt),
            dl_te_c0 + np.interp(ell_te, ells, diff_te),
            dl_ee_c0 * np.interp(ell_ee, ells, rat_ee),
        ])
        dy_cmb_nodes[iL] = y_p - y_cmb_0

    # Smooth spline in L_pc (exact quadratic scaling for small L_pc)
    sp_dy_cmb = CubicSpline(L_cmb_nodes, dy_cmb_nodes, axis=0)

    # Exact spline for Lyman-alpha suppression S_lya(L_pc) = 1 - T^2(k=5 h/Mpc, z=4.2)
    L_arr = np.array(L_grid_pc, dtype=float)
    supp_k5_arr = 1.0 - np.array(T2_k5_z42, dtype=float)
    supp_k3_arr = 1.0 - np.array(T2_k3_z42, dtype=float)
    # Calibrate Lyman-alpha effective 1-sigma on (1 - T^2(k=5 h/Mpc, z=4.2)):
    #   1. Irsic+17 (PRL 119, 031302) XQ-100 + HIRES/MIKE 95% CL: m_eff > 2.0e-21 eV => L_grad < 1.60e-3 pc
    #      At L_grad = 1.60e-3 pc, evaluate exact 1 - T^2(k=5, z=4.2) -> set 1.96*sigma = that suppression!
    #   2. Rogers & Peiris (2021 PRL 126, 071302) 95% CL: m_eff > 2.0e-20 eV => L_grad < 1.60e-4 pc
    L_irsic_95 = 0.5 * HBAR_C_EV_PC / 2.0e-21   # 1.599e-3 pc
    L_rp21_95 = 0.5 * HBAR_C_EV_PC / 2.0e-20    # 1.599e-4 pc
    supp_at_irsic = float(np.interp(L_irsic_95, L_arr, supp_k5_arr))
    supp_at_rp21 = float(np.interp(L_rp21_95, L_arr, supp_k5_arr))
    # For a one-sided Gaussian bound on suppression S >= 0, 95% CL (Delta chi2 = 3.841) is at S = 1.96 * sigma
    sigma_irsic = max(supp_at_irsic / 1.96, 1e-4)
    sigma_rp21 = max(supp_at_rp21 / 1.96, 1e-5)

    print(f"\n  Lyman-alpha likelihood calibration (at k = 5 h/Mpc, z = 4.2):")
    print(f"    Irsic+17 (m > 2e-21 eV, L < {L_irsic_95:.4e} pc): 1 - T^2(5 h/Mpc) = {supp_at_irsic:.4f} (sigma = {sigma_irsic:.4f})")
    print(f"    Rogers & Peiris 21 (m > 2e-20 eV, L < {L_rp21_95:.4e} pc): 1 - T^2(5 h/Mpc) = {supp_at_rp21:.5f} (sigma = {sigma_rp21:.5f})")

    # Step 5: Run 3 full 7-parameter MCMC ensembles (4 chains x 35,000 steps = 120,000 post-burn samples each)
    theta0_6 = np.array([
        PLANCK18["ombh2"],
        PLANCK18["omch2"],
        PLANCK18["H0"],
        PLANCK18["ns"],
        math.log(1e10 * PLANCK18["As"]),
        PLANCK18["tau"],
    ], dtype=float)

    def make_logpost(mode):
        def logpost(x):
            # x = [ombh2, omch2, H0, ns, ln10As, tau, L_pc]
            L_pc = x[6]
            if L_pc < 0.0 or L_pc > 3.30:
                return -math.inf
            if x[5] < 0.01 or x[5] > 0.15 or x[2] < 55.0 or x[2] > 80.0:
                return -math.inf
            dth = x[:6] - theta0_6
            dy_L = sp_dy_cmb(L_pc) if L_pc > 1e-4 else 0.0
            y_cmb = y_cmb_0 + J_cmb @ dth + dy_L
            c2_cmb = float(np.sum(((y_cmb - y_cmb_obs) ** 2) * inv_var_cmb))
            c2_tau = ((x[5] - 0.0544) / 0.0073) ** 2
            y_desi = y_desi_0 + J_desi @ dth
            c2_desi = desi_chi2(y_desi)
            c2_lya = 0.0
            if mode == "irsic17":
                s5 = float(np.interp(L_pc, L_arr, supp_k5_arr))
                c2_lya = (s5 / sigma_irsic) ** 2
            elif mode == "rp21":
                s5 = float(np.interp(L_pc, L_arr, supp_k5_arr))
                c2_lya = (s5 / sigma_rp21) ** 2
            return -0.5 * (c2_cmb + c2_tau + c2_desi + c2_lya)
        return logpost

    print("\nStep 5: Running 3 full 7-parameter MCMC ensembles (4 chains x 35,000 steps = 120,000 post-burn samples each)...", flush=True)
    mcmc_results = {}
    base_steps = np.array([0.00012, 0.0009, 0.40, 0.0030, 0.012, 0.0060, 0.25], dtype=float)
    for mode, L_step, label in [
        ("planck_desi", 0.35, "Planck 2018 + DESI DR1 BAO"),
        ("irsic17", 0.0008, "Planck 2018 + DESI DR1 BAO + XQ-100/eBOSS Lya (Irsic+17)"),
        ("rp21", 0.00008, "Planck 2018 + DESI DR1 BAO + HIRES/MIKE Lya (Rogers&Peiris21)"),
    ]:
        steps = base_steps.copy()
        steps[6] = L_step
        x_init = np.append(theta0_6, L_step * 0.5)
        samples, r_hat, acc = run_mcmc(make_logpost(mode), x_init, steps, n_chains=4, n_steps=35000, burn=5000, seed=100 + len(mcmc_results))
        L_s = samples[:, 6]
        L_68 = float(np.percentile(L_s, 68.27))
        L_95 = float(np.percentile(L_s, 95.45))
        L_99 = float(np.percentile(L_s, 99.73))
        m_95 = 0.5 * HBAR_C_EV_PC / L_95
        xi_95 = L_95 * L_TO_XI_KPC
        print(f"\n  [{label}] (acc={acc:.3f}, max R-hat={np.max(r_hat):.4f}):")
        print(f"    L_grad: 68% < {L_68:.4e} pc | 95% < {L_95:.4e} pc | 99.7% < {L_99:.4e} pc")
        print(f"    m_eff (95% CL) > {m_95:.2e} eV | xi_Madelung (95% CL) < {xi_95:.4e} kpc")
        pnames = ["ombh2", "omch2", "H0", "ns", "ln10As", "tau"]
        p_stats = {}
        for j, pn in enumerate(pnames):
            mu, sd = float(np.mean(samples[:, j])), float(np.std(samples[:, j]))
            p_stats[pn] = {"mean": mu, "std": sd}
        print(f"    H0 = {p_stats['H0']['mean']:.2f} +/- {p_stats['H0']['std']:.2f} | "
              f"omch2 = {p_stats['omch2']['mean']:.5f} +/- {p_stats['omch2']['std']:.5f} | "
              f"ns = {p_stats['ns']['mean']:.4f} +/- {p_stats['ns']['std']:.4f}")
        mcmc_results[mode] = {
            "label": label,
            "n_samples_post_burn": int(len(samples)),
            "accept_rate": acc,
            "max_r_hat": float(np.max(r_hat)),
            "L_grad_pc_68CL": L_68,
            "L_grad_pc_95CL": L_95,
            "L_grad_pc_997CL": L_99,
            "m_eff_eV_95CL_lower": m_95,
            "xi_Madelung_kpc_95CL_upper": xi_95,
            "params": p_stats,
        }

    out = {
        "experiment": "52_lyman_alpha_and_7param_mcmc",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "runtime_seconds": time.time() - t_start,
        "k_h_grid": [float(v) for v in k_h_grid],
        "lya_transfer_models": lya_summary,
        "mcmc_7param": mcmc_results,
    }
    ts = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    out_path = os.path.join(REPO_ROOT, "results", f"52_lyman_alpha_mcmc_{ts}.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.time() - t_start:.1f}s | Saved: {out_path}", flush=True)


if __name__ == "__main__":
    main()
