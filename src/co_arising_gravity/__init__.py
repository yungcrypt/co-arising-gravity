"""Co-Arising Gravitational Vacuum (AeST/EMOND) core package."""
from .constants import load_master_parameters, A0_M_S2, PHI0_OVER_C2, P_WATER
from .gravity import a_eff, f_coh, nu_mond, g_void, sigma_void
from .co_arising import co_arising_response, a_eff_canonical, f_coh_canonical, g_obs_co_arising
