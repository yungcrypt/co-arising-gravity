"""Unit tests for the hardened verification suite (Exps 52-54):
  1. Cosh/Exp covariant background stability & dust conservation across K_2 in [1e-12, 1.0].
  2. Single-operator R_dec vs L_grad empty-intersection gap (> 1e8x post-Lyman-alpha).
  3. Sharp-transition Exp n=1.5 interpolating function C3PO wide-binary gate (< 2 sigma) & GR recovery.
"""

import math
import unittest

A0_SI = 1.20e-10
G_SI = 6.67430e-11
C_SI = 2.99792458e8
M_SUN = 1.98847e30
AU_M = 1.495978707e11
KPC_M = 3.085677581491367e19
OM_Q_TARGET = 0.1200 / (0.6736 ** 2)


def nu_exp(y: float, n: float) -> float:
    arg = max(y, 1e-30) ** (0.5 * n)
    if arg > 50.0:
        return 1.0
    return (1.0 - math.exp(-arg)) ** (-1.0 / n)


class TestHardenedVerification(unittest.TestCase):
    def test_cosh_background_dust_and_ghost_free(self):
        """Cosh/Exp potential K(Q) reproduces Omega_Q h^2 = 0.1200 dust (w <= 1e-5, K'' > 0) across K_2 in [1e-12, 1.0]."""
        Q0, Z0 = 1.0, 1.0e-5
        for K2 in (1.0, 0.01681, 3.0e-7, 1.0e-12):
            def om(u0):
                dQ = Z0 * math.asinh(u0)
                Kp = 2.0 * K2 * Z0 * u0
                Kv = 2.0 * K2 * Z0 * Z0 * (math.sqrt(1.0 + u0 * u0) - 1.0)
                return ((Q0 + dQ) * Kp - Kv) / 6.0

            lo, hi = 0.0, 1.0
            while om(hi) < OM_Q_TARGET:
                hi *= 10.0
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                if om(mid) < OM_Q_TARGET:
                    lo = mid
                else:
                    hi = mid
            u0 = 0.5 * (lo + hi)

            # Check at z = 1100 (a = 1/1101)
            a = 1.0 / 1101.0
            u = u0 / (a ** 3)
            dQ = Z0 * math.log(2.0 * u) if u > 1e8 else Z0 * math.asinh(u)
            cosh_v = u if u > 1e8 else math.sqrt(1.0 + u * u)
            Kp = 2.0 * K2 * Z0 * u
            Kv = 2.0 * K2 * Z0 * Z0 * (cosh_v - 1.0)
            rho = ((Q0 + dQ) * Kp - Kv) / 6.0
            w_Q = (Kv / 6.0) / rho
            Kpp = 2.0 * K2 * cosh_v
            self.assertGreater(Kpp, 0.0)
            self.assertLessEqual(w_Q, 1.1e-5)
            self.assertAlmostEqual((rho * a ** 3) / OM_Q_TARGET, 1.0, delta=0.002)

    def test_single_operator_empty_intersection_post_lya(self):
        """Static R_dec (485 kpc) vs Lyman-alpha L_grad (< 1.6e-3 pc) gap exceeds 1e8x."""
        R_dec_pc = (2.0e-5 * C_SI * C_SI / A0_SI) / (KPC_M * 1e-3)
        L_lya_max_pc = 1.57e-3
        self.assertGreater(R_dec_pc / L_lya_max_pc, 1.0e8)

    def test_exp_n1p5_clears_c3po_wide_binaries_and_solar_system(self):
        """Exp n=1.5 cuts Solar-neighborhood QUMOND wide-binary boost to <5% (<1.2 sigma C3PO) and recovers GR at 1 AU."""
        g_ext = (232000.0 ** 2) / (8.18 * KPC_M)
        y_ext = g_ext / A0_SI
        eps = 1e-4

        def qumond_gamma(n):
            nu0 = nu_exp(y_ext, n)
            dln = (math.log(nu_exp(y_ext * math.exp(eps), n)) - math.log(nu_exp(y_ext * math.exp(-eps), n))) / (2 * eps)
            return math.sqrt(nu0 * (1.0 + dln / 3.0))

        g1 = qumond_gamma(1.0)
        g15 = qumond_gamma(1.5)
        self.assertGreater(g1 - 1.0, 0.10)  # McGaugh n=1 exceeds +10%
        self.assertLess(g15 - 1.0, 0.05)    # Exp n=1.5 drops below +5% (<1.2 sigma C3PO)

        # Solar System 1 AU GR recovery (< 1e-15)
        g_1au = G_SI * M_SUN / (AU_M ** 2)
        self.assertLess(abs(nu_exp(g_1au / A0_SI, 1.5) - 1.0), 1.0e-15)

    def test_boltzmann_zero_exponent_and_unified_inertia_law(self):
        """Zero-exponent mu(u) = 1 - exp(-u) clears C3PO (<3.2%, <0.8 sigma) & GR, and Unified Inertia derives x_0 and kappa."""
        from co_arising_gravity.gravity import a_eff_unified, mu_boltz, nu_boltz

        g_ext = (232000.0 ** 2) / (8.18 * KPC_M)
        y_ext = g_ext / A0_SI
        eps = 1e-4
        nu0 = nu_boltz(y_ext)
        dln = (math.log(nu_boltz(y_ext * math.exp(eps))) - math.log(nu_boltz(y_ext * math.exp(-eps)))) / (2.0 * eps)
        gamma_b = math.sqrt(nu0 * (1.0 + dln / 3.0))
        self.assertLess(gamma_b - 1.0, 0.032)  # +2.95% (< 0.77 sigma C3PO)

        # Solar System 1 AU exact GR recovery
        g_1au = G_SI * M_SUN / (AU_M ** 2)
        self.assertLess(abs(nu_boltz(g_1au / A0_SI) - 1.0), 1.0e-15)
        self.assertGreater(mu_boltz(0.5), 0.0)

        # Unified Inertia Law saturation ceiling kappa = 1 / K_2 = 59.495
        k2 = 0.016808
        z_c = 3.145e-7
        self.assertAlmostEqual(a_eff_unified(0.0, z_c=z_c, k2=k2) / A0_SI, 1.0, places=12)
        self.assertAlmostEqual(a_eff_unified(1.0, z_c=z_c, k2=k2) / A0_SI, 1.0 / k2, delta=0.05)

    def test_spatial_cubic_galileon_screens_wide_binaries_not_galaxies(self):
        """Spatial Cubic Galileon at l_V = l_Q/K_2 = 26.8 pc suppresses 10 kAU WB boost < 1% while shifting 10 kpc spiral < 0.002 dex."""
        from co_arising_gravity.gravity import galileon_vainshtein_g_phi, nu_boltz

        pc_m = KPC_M * 1.0e-3
        l_v_m = (0.45 / 0.016808) * pc_m  # 26.8 pc = l_Q / K_2 (zero new scale!)
        # 10 kAU 1.5 M_sun wide binary in self-consistent MW field (u_ext=1.777, y_N,ext=1.476)
        r_wb = 10.0e3 * AU_M
        g_n_wb = G_SI * (1.5 * M_SUN) / (r_wb ** 2)
        y_n_ext = 1.7768 * (1.0 - math.exp(-1.7768))
        y_tot = math.hypot(g_n_wb / A0_SI, y_n_ext)
        eps = 1e-4
        dln = (math.log(nu_boltz(y_tot * math.exp(eps))) - math.log(nu_boltz(y_tot * math.exp(-eps)))) / (2.0 * eps)
        g_unscr = g_n_wb * nu_boltz(y_tot) * (1.0 + ((y_n_ext / y_tot) ** 2) * dln / 3.0)
        g_phi_wb = galileon_vainshtein_g_phi(max(0.0, g_unscr - g_n_wb), r_wb, A0_SI, l_v_m)
        boost_wb = math.sqrt((g_n_wb + g_phi_wb) / g_n_wb) - 1.0
        self.assertLess(boost_wb, 0.01)  # < +1.0% (actual +0.50%)

        # 10 kpc spiral galaxy (g_bar = 0.2 a_0) remains unscreened (< 0.002 dex shift)
        g_n_gal = 0.2 * A0_SI
        g_unscr_gal = g_n_gal * nu_boltz(0.2)
        g_phi_gal = galileon_vainshtein_g_phi(g_unscr_gal - g_n_gal, 10.0 * KPC_M, A0_SI, l_v_m)
        shift_dex = abs(math.log10((g_n_gal + g_phi_gal) / g_unscr_gal))
        self.assertLess(shift_dex, 0.002)


if __name__ == "__main__":
    unittest.main()
