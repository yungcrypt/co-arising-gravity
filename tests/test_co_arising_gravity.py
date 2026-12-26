"""Unit tests for the Canonical Co-Arising Scaling Law in the Gravitational Sector."""

import unittest

from co_arising_gravity.co_arising import (
    C_M_S,
    G_SI,
    K2_CANONICAL,
    co_arising_response,
    f_coh_canonical,
    g_obs_co_arising,
    gravitational_x0_from_healing_length,
    k2_for_reconciled_lock,
)

M_SUN_KG = 1.98847e30
AU_M = 1.495978707e11


class TestCoArisingGravity(unittest.TestCase):
    def test_canonical_response_and_validation(self) -> None:
        self.assertAlmostEqual(co_arising_response(0.0, 5.0, 2.0, +1), 5.0, places=12)
        self.assertAlmostEqual(co_arising_response(2.0, 5.0, 2.0, +1), 10.0, places=12)
        self.assertAlmostEqual(co_arising_response(2.0, 5.0, 2.0, -1), 2.5, places=12)
        with self.assertRaises(ValueError):
            co_arising_response(1.0, 1.0, 1.0, 2)

    def test_solar_system_1au_precision(self) -> None:
        g_n = G_SI * M_SUN_KG / (AU_M ** 2)
        x_sun = G_SI * M_SUN_KG / (AU_M * C_M_S ** 2)
        for x0 in (1.99e-5, 2.58e-5, 3.00e-5):
            g_obs = g_obs_co_arising(g_n, 0.0, x_sun, x0)
            self.assertLess(abs(g_obs - g_n) / g_n, 1e-15)

    def test_neutron_star_and_black_hole_zero_runaway(self) -> None:
        m_ns, r_ns = 1.4 * M_SUN_KG, 12000.0
        g_ns = G_SI * m_ns / (r_ns ** 2)
        x_ns = G_SI * m_ns / (r_ns * C_M_S ** 2)
        self.assertLess(abs(g_obs_co_arising(g_ns, 0.0, x_ns, 2.58e-5) - g_ns) / g_ns, 1e-25)

        m_bh = 10.0 * M_SUN_KG
        r_bh = 2.0 * G_SI * m_bh / (C_M_S ** 2)
        g_bh = G_SI * m_bh / (r_bh ** 2)
        self.assertLess(abs(g_obs_co_arising(g_bh, 0.0, 0.50, 2.58e-5) - g_bh) / g_bh, 1e-25)

    def test_coma_udg_decoherence_and_k2_reconciliation(self) -> None:
        self.assertAlmostEqual(f_coh_canonical(3.19e-4, 2.58e-5), 0.00650, delta=0.0002)
        self.assertAlmostEqual(K2_CANONICAL, 0.0168, delta=0.0005)
        self.assertAlmostEqual(gravitational_x0_from_healing_length(80.0), 2.54e-5, delta=0.05e-5)
        k2_rec = k2_for_reconciled_lock(2.0, 2.0e-5)
        self.assertGreater(k2_rec, 1.0e-5)
        self.assertLess(k2_rec, 2.5e-5)


if __name__ == "__main__":
    unittest.main()
