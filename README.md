# Co-Arising Gravitational Vacuum (Paper I — Astrophysics & Cosmology)

**Paper PDF:** [`paper/Paper1_CoArising_Gravitational_Vacuum.pdf`](paper/Paper1_CoArising_Gravitational_Vacuum.pdf) | **LaTeX Source:** [`paper/main.tex`](paper/main.tex)  
**Referee Audit & Theory Notes:** [`docs/boltzmann_eoms.md`](docs/boltzmann_eoms.md) | [`docs/WHERE_THE_LOCK_BREAKS.md`](docs/WHERE_THE_LOCK_BREAKS.md) | [`figures/fig_referee_contours_k2_xi_cad2.svg`](figures/fig_referee_contours_k2_xi_cad2.svg)

Self-contained reproducibility archive containing all equations, ghost/causality/strong-field unit tests (11/11 passing, pure Python 3 stdlib), public datasets (`gravity_master_161.csv`, `rexcess_31_blind.csv`, `clash_umetsu2016_stacked_13.csv`, X-COP `m_over.tex`, `udg_cluster_coords.csv`, `virgo_toloba2023_10.csv`, 215 Planck 2018 PR3 binned `TT+TE+EE` spectra), 1D SSFM merger solvers, and the full conformal-Newtonian relativistic AeST Boltzmann solver.

---

## Single-Command Reproduction & Referee Sensitivity Audits

```bash
# 1. Run all 11 unit tests (strong-field GR, UDG Decoupled-EFE, 400-pt z=10^7..0 Boltzmann stability)
./scripts/run.sh --test

# 2. Reproduce Tables II, III, IV + per-bin CLASH breakdown + r_cut/R_200 & rho in [0, 0.85] sweeps + 17-cluster jackknife
./scripts/run.sh repro_tables.py

# 3. Reproduce self-consistent [2/2] spherical-collapse audit & Eckert+19 true f_gas / HSE audit
./scripts/run.sh experiments/33_self_consistent_nfw_free_audit.py
./scripts/run.sh experiments/34_eckert2019_fgas_and_hse_audit.py

# 4. Reproduce dissociative mergers (4/4) and 20-pt DESI DR1 BAO + eBOSS RSD
./scripts/run.sh experiments/13_v23_merger_ensemble_ssfm.py
./scripts/run.sh experiments/18_n03_joint_planck_desi_rsd.py
```

*(Full relativistic Boltzmann runs in `experiments/31_referee_grid_and_ablation.py` additionally require `numpy`, `scipy`, and `camb`; all pre-computed outputs are archived in `results/`.)*

---

## Headline Results (Consistent Across All Tables)

- **Ghost-Free Stratified Action & Co-Arising Scaling Law:** $R(x) = R_0[1 + (x/x_0)^2]^s$ ($x \equiv |\Phi|/c^2$, $s = +1$ for $a_{\rm eff}$, $s = -1$ for $f_{\rm coh}$), with purely gravitational Aether $W_{\mu\nu} \equiv \nabla_\mu A_\nu - \nabla_\nu A_\mu$ ($K_B = 0.05$, zero photon coupling), ghost-free spatial gradient $-\xi_{\rm cov}^2 q^{\mu\nu}\nabla_\mu Q\nabla_\nu Q$, constant $\mathcal{K}_2 > 0$, $c_{\rm GW} = c$, and automatic GR recovery ($<10^{-15}$ at $1\;\mathrm{AU}$, $<10^{-25}$ on neutron stars and black-hole horizons).
- **161-Point Block Covariance (`repro_tables.py`):** Under the FLRW $2.0\,R_{200}$ turnaround boundary, **both** locks decisively beat 4-parameter Hydro-$\Lambda$CDM + HSE bias across every intra-cluster correlation $\rho \in [0.00, 0.85]$ ($\sigma_{\rm sys} = 0.05\;\mathrm{dex}$):
  - **Strict Canonical $p = 2.00$ ($k = 1$, $x_0 = 2.29\times 10^{-5}$):** $\chi^2_{\rm red} = 0.864$, $\ln B = +45.34$ ($\rho = 0.70$) / $+26.51$ ($\rho = 0.00$ diagonal).
  - **Empirical $p = 1.80$ ($k = 2$, $x_0 = 1.99\times 10^{-5}$):** $\chi^2_{\rm red} = 0.854$, $\ln B = +44.67$ ($\rho = 0.70$) / $+27.19$ ($\rho = 0.00$ diagonal); 17-cluster LOCO jackknife confirms zero single-cluster leverage ($x_0 = 1.86 \pm 0.03\times 10^{-5}$, $p = 1.74 \pm 0.03$).
- **Zero-Overlap Held-Out CLASH 16-Cluster Weak Lensing to $4.86\;\mathrm{Mpc}$ (`Table IV`):** Exact Abel projection kills MOND ($\chi^2 = 450.95$) and un-truncated potentials ($\chi^2 = 266.83$). Because 4/16 CLASH clusters overlap the 161-point calibration, we report both frozen 161-point and strictly zero-overlap $N=151$ recalibrations, separating baryons-only self-consistent $\Phi_{\rm sc}$ from NFW-scaffolded $\Phi_{\rm NFW}$ curves: at $N=151$, baryons-only self-consistent CLASH reaches $\chi^2(13) = 22.2$ ($p=2.0$) and $16.0$ ($p=1.80$) vs. $43.5$ / $30.7$ (bounded $[2/2]$ cap) at $N=161$ and $16.91\text{--}17.70$ NFW-scaffolded.
- **Zero-Parameter Blind REXCESS 31 X-Ray Clusters (`Table III`):** `0.0823 dex` ($\chi^2_{\rm red} = 1.06$, $p=1.80$) and `0.1004 dex` ($\chi^2_{\rm red} = 1.58$, strict $p=2.00$), vs. MOND (`141.6`) and locked Hydro-$\Lambda$CDM (`632.2`), though transparently degraded relative to the un-truncated potential (`0.060 dex`).
- **Unified Boltzmann Interpolating Law & Wide-Binary / Cassini Disclosure (`Table V`):** Zero-exponent closed-form $\mu(u) = 1 - e^{-u}$ clears SPARC (`0.1215 dex`), REXCESS (`0.1119 dex`), and C3PO wide binaries (`+2.95%`, `0.62–0.77 sigma`; `+4.1%` under self-consistent baryonic $g_{\rm ext}$). We explicitly disclose that radial 1 AU GR recovery does not test Cassini's Galactic-EFE tidal quadrupole $Q_2$ (Park et al. 2026) and that strict $<+2\%$ wide-binary bounds require an independent phenomenological small-scale screening scale $\lambda_D$.
- **Full Relativistic AeST Boltzmann CMB + DESI BAO + Lyman-$\alpha$ 7-Parameter MCMC (`Table VI`, `docs/boltzmann_eoms.md`):** Smooth causal $c_{\rm grad}^2 = x^2/(1+3x^2) \le 1/3$ yields exact ULDM isomorphism $m_{\rm eff} = \hbar/(2cL_{\rm grad})$. While Planck 2018 alone yields a CMB-only fixed-parameter ceiling $L_{\rm grad} \le 0.35\;\mathrm{pc}$ (6-param marginalized $2\sigma$ ceiling $\lesssim 3.3\;\mathrm{pc}$), adding Lyman-$\alpha$ forest data tightens the 95% CL limit to **$L_{\rm grad} < 1.57\times 10^{-3}\;\mathrm{pc}$** (XQ-100/eBOSS) / **$< 1.46\times 10^{-4}\;\mathrm{pc}$** (HIRES/MIKE) and $c_{\rm ad}^2 \lesssim 10^{-9}$ with constant $\mathcal{K}_2 > 0$. Direct condensate–photon coupling is closed at $|\lambda_Q| \lesssim 1$.
- **Galactic Double-Counting & Complementary Phase Partition:** Explicitly flags that coexisting cold *Wind* + spatial *Water* double-counts spirals by $2\text{--}2.5\times$, notes that static-Aether freeze-out fails moving Bullet mergers, and points to the Complementary *Water–Wind* Phase Partition ($s=-1$ attenuating *Water* + multi-stream collisionless *Wind*), which also removes the post-hoc $2\,R_{200}$ CLASH cut.

---

## Where the Lock Breaks (Summary — See [`docs/WHERE_THE_LOCK_BREAKS.md`](docs/WHERE_THE_LOCK_BREAKS.md))

1. **Single-operator $(\xi_{\rm cov}, \mathcal{K}_2)$ intersection is empty ($10^6\times$ gap):** Static cluster $R_{\rm dec} = 450\text{--}650\;\mathrm{kpc}$ and Planck CMB $L_{\rm grad} \le 0.35\;\mathrm{pc}$ cannot share one linear operator; $x_0$ must reside in the nonlinear kinetic term $\mathcal{F}(X, Q)$.
2. **Self-consistent baryon-only $\Phi$ & `[2/2]` saturation (`Exp 33`):** Unbounded $p \ge 2$ exhibits a critical feedback bifurcation ($d\Phi_{\rm sc}/dr \propto -\Phi_{\rm sc}^{p/2}$, CLASH $\chi^2 = 69.2$); bounding $a_{\rm eff}$ with a rational `[2/2]` ceiling ($a_{\max} = 45\,a_0$, same $k=2$) cures the runaway and cuts 100% self-consistent CLASH $\chi^2$ to `30.67` (`0.1024 dex`, $\ln B = +32.4 / +17.6$). Exact baryon-only spherical collapse derives $r_{\rm coll}^{\rm MOND} = 3.26\,R_{200}$ ($\chi^2 = 64.9$), while isolated 1-halo integration to $r_{\rm ta}^{\rm MOND} = 6.58\,R_{200}$ ($13.8\;\mathrm{Mpc}$) fails ($\ln B = -2.58$) because it crosses cosmic-web neighbors.
3. **True Eckert+19 $f_{\rm gas}$ & REXCESS AGN-depletion diagnostic (`Exp 34`):** Using exact Eckert et al. (2019) Table 2 cluster gas fractions (`0.140`) cuts strict $p=2.00$ blind CLASH to `14.19` raw / `27.50` SC and brings mass-matched REXCESS ($M_{500} \ge 3\times 10^{14}$) to `0.049 dex` ($k=2$, $\chi^2_{\rm red}=0.38$) / `0.081 dex` ($p=2$, $\chi^2_{\rm red}=1.01$), while isolating an $r = -0.897$ residual anti-correlation with $\log_{10} f_{\rm gas}$ in low-mass ($M < 3\times 10^{14}$) AGN-depleted REXCESS systems.
4. **Live falsification targets:** Virgo GC-UDG `NGVSUDG-11 / VLSB-B` ($+3.9\sigma$, pending stellar $\sigma_*$), full `plik` off-diagonal MCMC + Lyman-$\alpha$ forest constraints on $L_{\rm grad} \le 0.35\;\mathrm{pc}$, and Euclid/DESI $3.6\,R_{500}$ weak-lensing outskirts ($2.5\text{--}3.6\times$ over 1-halo NFW).
