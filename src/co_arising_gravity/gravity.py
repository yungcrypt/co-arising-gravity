"""Gravitational Sector (Water & Wind Strata) — Buddha's Void v6.0."""

from __future__ import annotations

import math
from .constants import A0_M_S2, PHI0_OVER_C2, P_WATER


def a_eff(
    phi_over_c2: float,
    a0: float = A0_M_S2,
    phi0_over_c2: float = PHI0_OVER_C2,
    p: float = P_WATER,
) -> float:
    """Running Water Sector acceleration scale a_eff(Phi) [m/s^2].

    a_eff(Phi) = a0 * [1 + (|Phi| / Phi0)^p]
    """
    depth = abs(phi_over_c2)
    return a0 * (1.0 + (depth / phi0_over_c2) ** p)


def f_coh(
    phi_ext_over_c2: float,
    phi0_over_c2: float = PHI0_OVER_C2,
    p: float = P_WATER,
) -> float:
    """Superfluid coherence fraction f_coh in an external potential well.

    f_coh = [1 + (|Phi_ext| / Phi0)^p]^-1
    """
    depth = abs(phi_ext_over_c2)
    return 1.0 / (1.0 + (depth / phi0_over_c2) ** p)


def nu_mond(y: float) -> float:
    """Standard smooth MOND interpolating function nu(y) = [1 - exp(-sqrt(y))]^-1."""
    if y <= 0.0:
        raise ValueError("Argument y must be strictly positive.")
    return 1.0 / (1.0 - math.exp(-math.sqrt(y)))


def g_void(
    g_int: float,
    g_ext: float,
    phi_ext_over_c2: float,
    a0: float = A0_M_S2,
    phi0_over_c2: float = PHI0_OVER_C2,
    p: float = P_WATER,
) -> float:
    """Internal acceleration g_Void under Decoupled-EFE (Section 6)."""
    coh = f_coh(phi_ext_over_c2, phi0_over_c2=phi0_over_c2, p=p)
    a_local = a_eff(phi_ext_over_c2, a0=a0, phi0_over_c2=phi0_over_c2, p=p)
    g_tot = math.hypot(g_int, coh * g_ext)
    return g_int * nu_mond(g_tot / a_local)


def sigma_void(g_void_val: float, r_e_m: float) -> float:
    """Internal 1D velocity dispersion sigma_Void = sqrt(g_Void * R_e / 3) [m/s]."""
    return math.sqrt((g_void_val * r_e_m) / 3.0)
