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


def mu_boltz(u: float) -> float:
    """Zero-exponent Boltzmann/Debye interpolating function mu(u) = 1 - exp(-u),
    derived from the closed-form kinetic Lagrangian F(X) = X - 2 + 2(1 + sqrt(X)) exp(-sqrt(X))."""
    if u < 0.0:
        raise ValueError("Argument u must be non-negative.")
    return 1.0 - math.exp(-min(u, 60.0))


def nu_boltz(y: float) -> float:
    """Exact inverse of y = u * (1 - exp(-u)), returning nu(y) = u / y."""
    if y <= 0.0:
        raise ValueError("Argument y must be strictly positive.")
    if y > 50.0:
        return 1.0
    if y < 1e-10:
        return 1.0 / math.sqrt(y)
    lo = max(y, math.sqrt(y)) * 0.5
    hi = max(y, math.sqrt(y)) * 2.5
    while lo * mu_boltz(lo) > y:
        lo *= 0.5
    while hi * mu_boltz(hi) < y:
        hi *= 2.0
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        if mid * mu_boltz(mid) < y:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi) / y


def a_eff_unified(
    phi_over_c2: float,
    z_c: float = 3.145e-7,
    k2: float = 0.016808,
    a0: float = A0_M_S2,
    bounded: bool = True,
) -> float:
    """Unified Inertia Law collapsing (x_0, z_c, kappa) into ONE Q-sector scale z_c:
      Z_t = cosh(|Phi|/(c^2 z_c)),  u = K_2^2 (ln Z_t)^2,
      a_eff = a0 * (1 + u) / (1 + K_2 * u)   [derives x_0 = z_c/K_2 and kappa = 1/K_2 = 59.5].
    """
    az = abs(phi_over_c2) / z_c
    ln_c = (az - math.log(2.0)) if az > 30.0 else math.log(math.cosh(az))
    u = (k2 * ln_c) ** 2
    if bounded:
        return a0 * (1.0 + u) / (1.0 + k2 * u)
    return a0 * (1.0 + u)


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


def galileon_vainshtein_g_phi(
    g_extra: float,
    r_m: float,
    a_eff_val: float,
    l_v_m: float,
) -> float:
    """Strictly second-order Spatial Cubic Galileon Vainshtein screening for the extra Water field g_phi:
      g_phi + (2 * l_V / (r * a_eff)) * g_phi^2 = g_extra
      => g_phi = 2 * g_extra / [1 + sqrt(1 + 8 * (l_V / r) * (g_extra / a_eff))].

    Cubic O(delta_phi^3) => identically zero linear CMB/Lyman-alpha shift;
    r_V / r_M = (2 l_V / r_M)^(1/3) screens wide binaries while leaving galaxies unscreened.
    """
    if l_v_m <= 0.0 or g_extra <= 0.0:
        return max(0.0, g_extra)
    q = (2.0 * l_v_m / (r_m * a_eff_val)) * g_extra
    return (2.0 * g_extra) / (1.0 + math.sqrt(1.0 + 4.0 * q))


def sigma_void(g_void_val: float, r_e_m: float) -> float:
    """Internal 1D velocity dispersion sigma_Void = sqrt(g_Void * R_e / 3) [m/s]."""
    return math.sqrt((g_void_val * r_e_m) / 3.0)
