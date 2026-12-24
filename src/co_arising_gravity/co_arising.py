"""Canonical Co-Arising Scaling Law module for Emptiness: Buddha's Void (v6.3).

Implements the single rational quadratic pole law (strictly p = 2, polarity s in {+1, -1}):

    R(x) = R_0 * [1 + (x / x_0)^2]^s

along with first-principles derivations of x_0 in both sectors:
  - Gravitational sector: x_0 = a_0 * R_dec / c^2 = sqrt(2) * H_0 * xi / c  (for K_2 = 0.5*(a_0/(c*H_0))^2)
    plus the v6.2/v6.3 CMB-safe K_2 reconciliation when xi <= 2.0 kpc.
  - Atomic sector (Padé [0/2] matching of Dirac gamma^m = (1 - x^2)^(m/2)):
    x_0(m) = sqrt(2 / m),  Z_0(m) = x_0(m) / alpha = 193.80 / sqrt(m).
"""

from __future__ import annotations

import math

from .constants import A0_M_S2, ALPHA_INV

C_M_S = 2.99792458e8
G_SI = 6.67430e-11
ALPHA_FS = 1.0 / ALPHA_INV

H0_PLANCK_KMS_MPC = 67.4
MPC_M = 3.085677581491367e22
KPC_M = MPC_M / 1000.0
H0_PLANCK_S_INV = (H0_PLANCK_KMS_MPC * 1000.0) / MPC_M  # 2.1843e-18 s^-1

# Canonical v5.4 dimensionless stiffness K_2 = 0.5 * (a_0 / (c * H_0))^2 ~ 0.0168
K2_CANONICAL = 0.5 * (A0_M_S2 / (C_M_S * H0_PLANCK_S_INV)) ** 2


def co_arising_response(x: float, r0: float, x0: float, polarity: int) -> float:
    """Canonical Co-Arising Scaling Law: R(x) = R_0 * [1 + (x / x_0)^2]^polarity.

    Strictly enforces polarity in (+1, -1) and canonical exponent p = 2 (zero free exponents).
    """
    if polarity not in (+1, -1):
        raise ValueError(f"polarity must be +1 or -1, got {polarity}")
    if x < 0.0:
        raise ValueError(f"dimensionless potential depth x must be >= 0, got {x}")
    if x0 <= 0.0:
        raise ValueError(f"crossover threshold x0 must be > 0, got {x0}")
    factor = 1.0 + (x / x0) ** 2
    return r0 * factor if polarity == +1 else r0 / factor


def a_eff_canonical(x: float, x0: float, a0: float = A0_M_S2) -> float:
    """Amplifying branch (s = +1): a_eff(x) = a_0 * [1 + (x / x_0)^2]."""
    return co_arising_response(x, a0, x0, +1)


def f_coh_canonical(x: float, x0: float) -> float:
    """Attenuating branch (s = -1): f_coh(x) = [1 + (x / x_0)^2]^(-1)."""
    return co_arising_response(x, 1.0, x0, -1)


def nu_mond_safe(y: float) -> float:
    """Smooth MOND interpolating function nu(y) = [1 - exp(-sqrt(y))]^(-1).

    Uses exact asymptotic overflow guard so strong-field regimes (Solar System, Neutron Stars,
    Black Holes where sqrt(y) >> 700) return 1.0 cleanly without underflow/ZeroDivisionError.
    """
    if y <= 0.0:
        raise ValueError("y must be strictly positive")
    sy = math.sqrt(y)
    if sy > 700.0:
        return 1.0
    if sy < 1e-8:
        return 1.0 / sy + 0.5
    return 1.0 / (-math.expm1(-sy))


def g_obs_co_arising(
    g_int: float,
    g_ext: float,
    x_ext: float,
    x0: float,
    a0: float = A0_M_S2,
) -> float:
    """Total gravitational acceleration under the canonical Co-Arising Scaling Law + Decoupled EFE.

    Automatically satisfies g_obs -> g_int in strong-field compact objects (g_int >> a_eff)
    with zero external screening patches.
    """
    if g_int <= 0.0:
        raise ValueError("g_int must be strictly positive")
    a_eff = a_eff_canonical(x_ext, x0, a0)
    f_coh = f_coh_canonical(x_ext, x0)
    g_tot_eff = math.hypot(g_int, f_coh * g_ext)
    y = g_tot_eff / a_eff
    return g_int * nu_mond_safe(y)


def gravitational_x0_from_healing_length(
    xi_kpc: float,
    h0_kms_mpc: float = H0_PLANCK_KMS_MPC,
) -> float:
    """First-principles v5.4 relation: x_0 = sqrt(2) * H_0 * xi / c (for K_2 = 0.5*(a_0/(c*H_0))^2)."""
    h0_s = (h0_kms_mpc * 1000.0) / MPC_M
    xi_m = xi_kpc * KPC_M
    return math.sqrt(2.0) * h0_s * xi_m / C_M_S


def k2_for_reconciled_lock(xi_kpc: float, x0: float, a0: float = A0_M_S2) -> float:
    """Compute dimensionless stiffness K_2 needed to preserve halo crossover x_0 = a_0*(xi/sqrt(K_2))/c^2
    at any CMB-constrained healing length xi_kpc (e.g., xi <= 2.0 kpc from V-3.1/N-03).
    """
    r_dec_m = x0 * (C_M_S ** 2) / a0
    xi_m = xi_kpc * KPC_M
    return (xi_m / r_dec_m) ** 2


def atomic_x0_pade(m: float) -> tuple[float, float]:
    """First-principles Padé [0/2] match of Dirac gamma^m = (1 - x^2)^(m/2) to [1 + (x/x_0)^2]^(-1).

    Returns (x_0(m), Z_0(m)) = (sqrt(2 / m), sqrt(2 / m) / alpha).
    """
    if m <= 0.0:
        raise ValueError("scaling dimension m must be > 0")
    x0 = math.sqrt(2.0 / m)
    z0 = x0 / ALPHA_FS
    return x0, z0
