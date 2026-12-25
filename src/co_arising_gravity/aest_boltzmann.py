#!/usr/bin/env python3
"""
Full Relativistic Linear Boltzmann Solver for Aether-Scalar-Tensor (AeST) &
Buddha's Void Wind Condensate Cosmology (Skordis & Zlosnik 2021 + gradient stiffness).

Uses an exact analytical linear Jacobian A(eta) (dy/deta = A(eta) y) and O(1)
log-spaced background table lookup from Fortran CAMB 2.0.5 (RECFAST recombination)
for ~100x faster stiff BDF integration, followed by exact Seljak-Zaldarriaga (1996)
line-of-sight spherical Bessel j_ell integration for C_ell^{TT, TE, EE} and P(k, z=0).
"""

import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn
import camb


PLANCK18 = {
    "H0": 67.36,
    "ombh2": 0.02237,
    "omch2": 0.1200,
    "mnu": 0.06,
    "omk": 0.0,
    "tau": 0.0544,
    "As": 2.100549e-9,
    "ns": 0.9649,
    "T_cmb": 2.7255,
    "k_pivot": 0.05,
}

C_KMS = 299792.458


def build_camb_background(cosmo=None, lmax=2508):
    """Run Fortran CAMB 2.0.5 once to extract exact background, RECFAST visibility & LCDM reference."""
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
        lmax=lmax,
    )
    pars.set_matter_power(redshifts=[0.0], kmax=2.0)
    pars.NonLinear = camb.model.NonLinear_none
    res = camb.get_results(pars)

    powers = res.get_cmb_power_spectra(pars, CMB_unit="muK", raw_cl=False)
    kh_camb, _, pk_camb = res.get_matter_power_spectrum(minkh=1e-4, maxkh=1.5, npoints=250)
    h = c["H0"] / 100.0
    k_camb_Mpc = kh_camb * h
    pk_camb_Mpc3 = pk_camb[0] / (h ** 3)

    eta_0 = float(res.conformal_time(0.0))
    # Uniform log-eta table (N=4096) for O(1) ultra-fast background lookup inside ODE RHS/Jacobian!
    n_tab = 4096
    l_min = math.log(0.05)
    l_max = math.log(eta_0 - 0.5)
    l_grid = np.linspace(l_min, l_max, n_tab)
    eta_tab = np.exp(l_grid)

    bg_dict = res.get_background_time_evolution(
        eta_tab, ["opacity", "visibility", "cs2b"], format="dict"
    )
    z_arr = np.asarray(res.redshift_at_conformal_time(eta_tab), dtype=float)
    a_tab = 1.0 / (1.0 + z_arr)
    H_tab = a_tab * np.asarray(res.hubble_parameter(z_arr), dtype=float) / C_KMS
    opac_tab = np.asarray(bg_dict["opacity"], dtype=float)
    vis_tab = np.asarray(bg_dict["visibility"], dtype=float)
    cs2b_tab = np.asarray(bg_dict["cs2b"], dtype=float)

    d_eta = np.diff(eta_tab)
    dkap = 0.5 * (opac_tab[:-1] + opac_tab[1:]) * d_eta
    kappa_tab = np.zeros_like(eta_tab)
    kappa_tab[:-1] = np.cumsum(dkap[::-1])[::-1]

    H0_Mpc = c["H0"] / C_KMS
    Om_b = c["ombh2"] / (h * h)
    Om_Q = c["omch2"] / (h * h)
    Om_g = (2.4693e-5 * (c["T_cmb"] / 2.7255) ** 4) / (h * h)
    Om_nu = Om_g * 0.2271073 * 3.044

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
        "a_sp": CubicSpline(eta_tab, a_tab),
        "H_sp": CubicSpline(eta_tab, H_tab),
        "kappa_sp": CubicSpline(eta_tab, kappa_tab),
        "vis_sp": CubicSpline(eta_tab, vis_tab),
        "camb_lensed": powers["total"],
        "camb_unlensed": powers["unlensed_scalar"],
        "camb_k_Mpc": k_camb_Mpc,
        "camb_pk_Mpc3": pk_camb_Mpc3,
        "camb_sigma8": float(res.get_sigma8_0()),
        "camb_derived": res.get_derived_params(),
    }


def solve_mode_aest_boltzmann(
    k,
    bg,
    eta_eval,
    L_grad_Mpc=0.0,
    c_ad2_0=0.0,
    w_0=0.0,
    K_B=0.05,
    lmax_hier=6,
    z_start_grad=None,
):
    """
    Solve the exact conformal-Newtonian relativistic Boltzmann ODE system for wavenumber k (Mpc^-1)
    using exact analytical Jacobian A(eta) and O(1) background table lookup.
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

    eta_i = max(0.06, min(0.01 / max(k, 1e-5), 2.0))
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

    # Pre-allocate reusable matrix A (n_state x n_state) for exact Jacobian + matvec!
    A = np.zeros((n_state, n_state), dtype=float)
    # Fill time-independent constant entries once!
    # Baryon continuity: db' = -k vb + 3 phi' (phi' row added dynamically)
    A[3, 4] = -k
    # Photon T hierarchy (k terms)
    A[iT + 0, iT + 1] = -k
    A[iT + 1, iT + 0] = k / 3.0
    A[iT + 1, iT + 2] = -2.0 * k / 3.0
    A[iT + 2, iT + 1] = 2.0 * k / 5.0
    A[iT + 2, iT + 3] = -3.0 * k / 5.0
    for l in range(3, lmax_hier):
        A[iT + l, iT + l - 1] = k * l / (2.0 * l + 1.0)
        A[iT + l, iT + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iT + lmax_hier, iT + lmax_hier - 1] = k

    # Photon P hierarchy (k terms)
    A[iP + 0, iP + 1] = -k
    A[iP + 1, iP + 0] = k / 3.0
    A[iP + 1, iP + 2] = -2.0 * k / 3.0
    A[iP + 2, iP + 1] = 2.0 * k / 5.0
    A[iP + 2, iP + 3] = -3.0 * k / 5.0
    for l in range(3, lmax_hier):
        A[iP + l, iP + l - 1] = k * l / (2.0 * l + 1.0)
        A[iP + l, iP + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iP + lmax_hier, iP + lmax_hier - 1] = k

    # Neutrino N hierarchy (k terms)
    A[iN + 0, iN + 1] = -k
    A[iN + 1, iN + 0] = k / 3.0
    A[iN + 1, iN + 2] = -2.0 * k / 3.0
    for l in range(2, lmax_hier):
        A[iN + l, iN + l - 1] = k * l / (2.0 * l + 1.0)
        A[iN + l, iN + l + 1] = -k * (l + 1.0) / (2.0 * l + 1.0)
    A[iN + lmax_hier, iN + lmax_hier - 1] = k

    def build_A(eta):
        # O(1) log-linear lookup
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

        # psi = phi + s_T2 * T[2] + s_N2 * N[2]
        s_T2 = 8.0 * cg * inv_k2
        s_N2 = 8.0 * cnu * inv_k2

        # Row 0: phi' = -(H + k^2/(3H)) phi - H s_T2 T2 - H s_N2 N2 - (cQ dQ + cb db + 4 cg T0 + 4 cnu N0)/(3H)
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

        # AeST + Void Wind Condensate pressure coefficients:
        # Pi_Q = p_dQ * dQ + p_vQ * vQ + p_E * E_ae + p_A * alp
        w_Q = min(w_0 / (a ** 3), 0.33) if w_0 > 0.0 else 0.0
        c_ad2 = min(c_ad2_0 / (a ** 3) if w_0 > 0.0 else c_ad2_0, 0.33)
        if L_grad_Mpc > 0.0 and (z_start_grad is None or (1.0 / a - 1.0) <= z_start_grad):
            x_grad2 = (L_grad_Mpc * k / a) ** 2
            # Smooth causal gradient sound speed squared: x^2 / (1 + 3 x^2) <= 1/3 < 1
            c_void2 = x_grad2 / (1.0 + 3.0 * x_grad2)
        else:
            c_void2 = 0.0
        p_dQ = c_ad2 + c_void2
        if has_cad and c_ad2 > 0.0:
            ae_fac = c_ad2 * (k2 / (2.0 * cQ))
            p_E = ae_fac * K_B
            p_vQ = ae_fac * (2.0 - K_B) * H / k
            p_A = ae_fac * (2.0 - K_B) * H
        else:
            p_E = p_vQ = p_A = 0.0

        opw = 1.0 + w_Q
        # Row 1: dQ' = 3H(w dQ - Pi_Q) - (1+w)(k vQ - 3 phi')
        c3 = 3.0 * opw
        A[1, 0] = c3 * r0_phi
        A[1, 1] = 3.0 * H * (w_Q - p_dQ) + c3 * r0_dQ
        A[1, 2] = -opw * k - 3.0 * H * p_vQ
        A[1, 3] = c3 * r0_db
        A[1, iT + 0] = c3 * r0_T0
        A[1, iT + 2] = c3 * r0_T2
        A[1, iN + 0] = c3 * r0_N0
        A[1, iN + 2] = c3 * r0_N2
        A[1, iE] = -3.0 * H * p_E
        A[1, iA] = -3.0 * H * p_A

        # Row 2: vQ' = -H(1 - 3 c_ad2) vQ + k psi + (k / (1+w)) Pi_Q
        k_opw = k / opw
        A[2, 0] = k
        A[2, 1] = k_opw * p_dQ
        A[2, 2] = -H * (1.0 - 3.0 * c_ad2) + k_opw * p_vQ
        A[2, iT + 2] = k * s_T2
        A[2, iN + 2] = k * s_N2
        A[2, iE] = k_opw * p_E
        A[2, iA] = k_opw * p_A

        # Row 3: db' = -k vb + 3 phi'
        A[3, 0] = 3.0 * r0_phi
        A[3, 1] = 3.0 * r0_dQ
        A[3, 3] = 3.0 * r0_db
        A[3, iT + 0] = 3.0 * r0_T0
        A[3, iT + 2] = 3.0 * r0_T2
        A[3, iN + 0] = 3.0 * r0_N0
        A[3, iN + 2] = 3.0 * r0_N2

        # Row 4: vb' = -H vb + k psi + cs2b k db + R_gb opac (3 T1 - vb)
        R_opac = ((4.0 * cg) / (3.0 * cb)) * opac
        A[4, 0] = k
        A[4, 3] = cs2b * k
        A[4, 4] = -H - R_opac
        A[4, iT + 1] = 3.0 * R_opac
        A[4, iT + 2] = k * s_T2
        A[4, iN + 2] = k * s_N2

        # Photon T0': -k T1 + phi'
        A[iT + 0, 0] = r0_phi
        A[iT + 0, 1] = r0_dQ
        A[iT + 0, 3] = r0_db
        A[iT + 0, iT + 0] = r0_T0
        A[iT + 0, iT + 2] = r0_T2
        A[iT + 0, iN + 0] = r0_N0
        A[iT + 0, iN + 2] = r0_N2

        # Photon T1': (k/3)(T0 - 2 T2 + psi) + opac(vb/3 - T1)
        A[iT + 1, 0] = k / 3.0
        A[iT + 1, 4] = opac / 3.0
        A[iT + 1, iT + 1] = -opac
        A[iT + 1, iT + 2] = -2.0 * k / 3.0 + (k / 3.0) * s_T2
        A[iT + 1, iN + 2] = (k / 3.0) * s_N2

        # Photon T2': (k/5)(2 T1 - 3 T3) - opac(0.9 T2 - 0.1 P0 - 0.1 P2)
        A[iT + 2, iT + 2] = -0.9 * opac
        A[iT + 2, iP + 0] = 0.1 * opac
        A[iT + 2, iP + 2] = 0.1 * opac
        for l in range(3, lmax_hier):
            A[iT + l, iT + l] = -opac
        A[iT + lmax_hier, iT + lmax_hier] = -((lmax_hier + 1.0) / eta + opac)

        # Photon P0..P_lmax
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

        # Neutrino N0': -k N1 + phi'
        A[iN + 0, 0] = r0_phi
        A[iN + 0, 1] = r0_dQ
        A[iN + 0, 3] = r0_db
        A[iN + 0, iT + 0] = r0_T0
        A[iN + 0, iT + 2] = r0_T2
        A[iN + 0, iN + 0] = r0_N0
        A[iN + 0, iN + 2] = r0_N2

        # Neutrino N1': (k/3)(N0 - 2 N2 + psi)
        A[iN + 1, 0] = k / 3.0
        A[iN + 1, iT + 2] = (k / 3.0) * s_T2
        A[iN + 1, iN + 2] = -2.0 * k / 3.0 + (k / 3.0) * s_N2
        A[iN + lmax_hier, iN + lmax_hier] = -(lmax_hier + 1.0) / eta

        # Vector Aether (E_ae, alp)
        if has_cad and c_ad2 > 0.0:
            fac_kb = -((2.0 - K_B) / K_B) * H
            A[iE, 1] = fac_kb * (p_dQ / opw)
            A[iE, 2] = fac_kb * (p_vQ / opw + H / k)
            A[iE, iE] = -H + fac_kb * (p_E / opw)
            A[iE, iA] = fac_kb * (p_A / opw + H * (1.0 - 3.0 * c_ad2))
            A[iA, 0] = -1.0
            A[iA, iT + 2] = -s_T2
            A[iA, iN + 2] = -s_N2
            A[iA, iE] = 1.0
        return A

    def rhs(eta, y):
        return build_A(eta) @ y

    def jac(eta, y):
        return build_A(eta).copy()

    mask = eta_eval >= eta_i
    t_eval = eta_eval[mask]
    sol = solve_ivp(
        rhs,
        (eta_i, float(eta_eval[-1])),
        y0,
        method="BDF",
        jac=jac,
        t_eval=t_eval,
        rtol=1e-4,
        atol=1e-7,
    )
    if not sol.success:
        raise RuntimeError(f"Boltzmann ODE failed for k={k}: {sol.message}")

    Y = np.zeros((n_state, len(eta_eval)), dtype=float)
    Y[:, ~mask] = y0[:, None]
    Y[:, mask] = sol.y

    a_v = bg["a_sp"](eta_eval)
    H_v = bg["H_sp"](eta_eval)
    g_v = bg["vis_sp"](eta_eval)
    exp_mk = np.exp(-bg["kappa_sp"](eta_eval))

    phi_v = Y[0]
    dQ_v, db_v, vb_v = Y[1], Y[3], Y[4]
    T0_v, T2_v = Y[iT + 0], Y[iT + 2]
    P0_v, P2_v = Y[iP + 0], Y[iP + 2]
    N0_v, N2_v = Y[iN + 0], Y[iN + 2]

    cg_v = pref * Om_g / (a_v ** 2)
    cnu_v = pref * Om_nu / (a_v ** 2)
    cQ_v = pref * Om_Q / a_v
    cb_v = pref * Om_b / a_v
    psi_v = phi_v + 8.0 * (cg_v * T2_v + cnu_v * N2_v) / k2

    drho_v = cQ_v * dQ_v + cb_v * db_v + 4.0 * cg_v * T0_v + 4.0 * cnu_v * N0_v
    phi_dot_v = -H_v * psi_v - (k2 * phi_v + drho_v) / (3.0 * H_v)
    psi_dot_v = np.gradient(psi_v, eta_eval)

    Pi_pol_v = T2_v + P0_v + P2_v
    g_vb_dot = np.gradient(g_v * vb_v, eta_eval) / k
    g_Pi_ddot = np.gradient(np.gradient(g_v * Pi_pol_v, eta_eval), eta_eval) / k2

    S_T = g_v * (T0_v + psi_v + 0.25 * Pi_pol_v) + exp_mk * (psi_dot_v + phi_dot_v) + g_vb_dot + 0.75 * g_Pi_ddot
    d_chi = np.maximum(bg["eta_0"] - eta_eval, 1.0)
    S_E = 0.75 * g_v * Pi_pol_v / ((k * d_chi) ** 2)

    delta_m_0 = (Om_Q * dQ_v[-1] + Om_b * db_v[-1]) / (Om_Q + Om_b)
    return S_T, S_E, float(delta_m_0)


def compute_cmb_and_pk(
    bg,
    ell_list,
    k_grid,
    eta_los,
    L_grad_Mpc=0.0,
    c_ad2_0=0.0,
    w_0=0.0,
    K_B=0.05,
    z_start_grad=None,
):
    """
    Compute full relativistic C_ell^{TT, TE, EE} and linear P(k, z=0) using the
    exact Seljak-Zaldarriaga (1996) CMBFAST k-splitting algorithm:
      1. Solve the full Boltzmann ODE system on the smooth k_grid (~70-100 modes).
      2. Cubic-spline-interpolate smooth sources S_T(k, eta), S_E(k, eta) onto a
         fine k_fine grid (dk <= 1.2 / eta_0 ~ 8e-5 Mpc^-1) so spherical Bessel
         j_ell(k * chi) has ZERO aliasing across all ell = 2..2500!
    """
    n_k = len(k_grid)
    n_eta = len(eta_los)
    S_T_mat = np.zeros((n_k, n_eta), dtype=float)
    S_E_mat = np.zeros((n_k, n_eta), dtype=float)
    delta_m_arr = np.zeros(n_k, dtype=float)

    for ik, k in enumerate(k_grid):
        st, se, dm0 = solve_mode_aest_boltzmann(
            float(k),
            bg,
            eta_los,
            L_grad_Mpc=L_grad_Mpc,
            c_ad2_0=c_ad2_0,
            w_0=w_0,
            K_B=K_B,
            z_start_grad=z_start_grad,
        )
        S_T_mat[ik] = st
        S_E_mat[ik] = se
        delta_m_arr[ik] = dm0

    chi_v = np.maximum(bg["eta_0"] - eta_los, 0.0)
    w_eta = np.zeros(n_eta, dtype=float)
    d_e = np.diff(eta_los)
    w_eta[0] = 0.5 * d_e[0]
    w_eta[-1] = 0.5 * d_e[-1]
    w_eta[1:-1] = 0.5 * (d_e[:-1] + d_e[1:])

    c = bg["cosmo"]
    T_cmb_uK = c["T_cmb"] * 1.0e6
    ell_arr = np.asarray(ell_list, dtype=int)

    # Interpolate smooth sources along k onto de-aliased k_fine (per-ell adaptive window!)
    sp_T = CubicSpline(k_grid, S_T_mat * w_eta[None, :], axis=0)
    sp_E = CubicSpline(k_grid, S_E_mat * w_eta[None, :], axis=0)
    chi_star = bg["eta_0"] - 285.0  # ~13868 Mpc

    Dl_TT = np.zeros(len(ell_arr), dtype=float)
    Dl_TE = np.zeros(len(ell_arr), dtype=float)
    Dl_EE = np.zeros(len(ell_arr), dtype=float)

    for il, ell in enumerate(ell_arr):
        # Exact Nyquist-safe k_fine window for this multipole ell:
        # j_ell(x) is negligible for x < ell - 15*ell^(1/3), peaks at x ~ ell, decays past x ~ ell + 300
        k_lo = max(float(k_grid[0]), (ell - 8.0 * (ell ** (1.0 / 3.0)) - 20.0) / bg["eta_0"])
        k_hi = min(float(k_grid[-1]), (ell + 600.0 + 0.35 * ell) / chi_star)
        if k_hi <= k_lo:
            k_lo, k_hi = float(k_grid[0]), float(k_grid[-1])
        # Step dk <= 0.8 / chi_star ~ 5.8e-5 Mpc^-1 near peak, plus coarse tail
        dk_fine = min(0.8 / chi_star, (k_hi - k_lo) / 180.0)
        n_fine = int(min(1800, max(220, math.ceil((k_hi - k_lo) / dk_fine))))
        k_fine = np.linspace(k_lo, k_hi, n_fine)
        # Add low-k logarithmic tail for ISW at low ell
        if ell < 250 and k_lo > float(k_grid[0]) * 1.5:
            k_low = np.geomspace(float(k_grid[0]), k_lo, 80, endpoint=False)
            k_fine = np.concatenate([k_low, k_fine])

        ST_f = sp_T(k_fine)
        SE_f = sp_E(k_fine)
        X_f = k_fine[:, None] * chi_v[None, :]
        jl = spherical_jn(int(ell), X_f)

        theta_T = np.sum(ST_f * jl, axis=1)
        pref_E = math.sqrt((ell + 2.0) * (ell + 1.0) * ell * (ell - 1.0)) if ell >= 2 else 0.0
        theta_E = pref_E * np.sum(SE_f * jl, axis=1)

        P_R_f = c["As"] * (k_fine / c["k_pivot"]) ** (c["ns"] - 1.0)
        lnk_f = np.log(k_fine)
        Cl_TT = 4.0 * math.pi * float(np.trapezoid(P_R_f * (theta_T ** 2), lnk_f))
        Cl_TE = 4.0 * math.pi * float(np.trapezoid(P_R_f * (theta_T * theta_E), lnk_f))
        Cl_EE = 4.0 * math.pi * float(np.trapezoid(P_R_f * (theta_E ** 2), lnk_f))

        fac = ell * (ell + 1.0) / (2.0 * math.pi) * (T_cmb_uK ** 2)
        Dl_TT[il] = fac * Cl_TT
        Dl_TE[il] = fac * Cl_TE
        Dl_EE[il] = fac * Cl_EE

    P_R = c["As"] * (k_grid / c["k_pivot"]) ** (c["ns"] - 1.0)
    Pk_0 = (2.0 * (math.pi ** 2) / (k_grid ** 3)) * P_R * (delta_m_arr ** 2)

    return {
        "ell": ell_arr,
        "Dl_TT": Dl_TT,
        "Dl_TE": Dl_TE,
        "Dl_EE": Dl_EE,
        "k_grid": k_grid,
        "Pk_0": Pk_0,
        "delta_m_0": delta_m_arr,
    }
