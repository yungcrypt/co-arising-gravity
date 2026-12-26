# Potential-Depth Decoherence and the Co-Arising Scaling Law in Relativistic Modified Gravity: Full-Covariance Bayesian Evidence, Blind REXCESS Cluster Validation, and Linear Cosmology Constraints

**Version:** 1.0 (Extracted & Focused from *Emptiness: Buddha’s Void* v6.3)  
**Date:** December 24, 2026  
**Code & Reproducibility Archive:** `https://github.com/yungcrypt/buddhas-void-research` (`18/18` unit tests; `Exp 01–04, 06–11, 13–14, 16–18, 25`)  
**Keywords:** Modified Gravity, Relativistic MOND (AeST), Extended MOND (EMOND), Radial Acceleration Relation, Galaxy Clusters, REXCESS, X-COP, Ultra-Diffuse Galaxies, Bullet Cluster, DESI BAO, Cosmological Perturbations

---

## Abstract

We formulate and empirically audit a covariant metric–vector–scalar modified gravity model in the Aether–Scalar–Tensor / Extended MOND (AeST/EMOND) effective-theory class, governed by a single rational quadratic response function—the **Co-Arising Scaling Law**—in dimensionless gravitational potential depth $x \equiv |\Phi|/c^2$:
$$R(x) = R_0 \left[1 + \left(\frac{x}{x_0}\right)^2\right]^s, \qquad s \in \{+1, -1\}.$$
The amplifying branch ($s = +1$) sets a running acceleration scale $a_{\rm eff}(x) = a_0 [1 + (x/x_0)^2]$ that resolves the galaxy-cluster core mass deficit of static MOND, while the attenuating branch ($s = -1$) defines a local superfluid phase-coherence fraction $f_{\rm coh}(x) = [1 + (x/x_0)^2]^{-1}$ that suppresses External Field Effect (EFE) quenching inside deep cluster potentials. Balancing the static Euler–Lagrange equation of the temporal scalar condensate $Q = A^\mu \nabla_\mu \phi$ derives $x_0 = a_0 R_{\rm dec}/c^2$ with $R_{\rm dec} = \xi/\sqrt{\mathcal{K}_2}$, while tensor perturbations propagate exactly at $c_{\rm GW} = c$ and compact strong-field regimes automatically recover General Relativity to $< 10^{-15}$ at $1\text{ AU}$ and $< 10^{-25}$ on neutron stars and black-hole horizons without external screening patches.

Across a public-archive 161-point dataset (83 SPARC spirals, 20 Lovisari groups, 48 X-COP radial cluster bins, 10 CLASH ultra-massive cores) evaluated with a full $161 \times 161$ block-correlated intra-cluster covariance matrix ($\rho = 0.70$, $\sigma_{\rm sys} = 0.05\text{ dex}$), referencing the cluster potential perturbation to the physical FLRW turnaround boundary $|\Phi_{\rm bg}(r)| = \max(0, |\Phi(r)| - |\Phi(2.0 R_{200})|)$ eliminates an un-truncated $+54\%$ $R_{200}$ weak-lensing excess ($M_{\rm Void}/M_{\rm NFW} = 1.01\times$), raises the exact Bayesian marginal-likelihood factor against 4-parameter Hydro-$\Lambda$CDM + hydrostatic bias from $\ln B = +26.1$ to $+44.73$ ($\chi^2_{\rm red} = 0.854$ at $|\Phi_0|/c^2 = 1.99 \times 10^{-5}, p = 1.80$; strict canonical $p = 2, k = 1$ gives $\chi^2_{\rm red} = 1.140$), and predicts a clean $+14\%$ weak-lensing excess over NFW at $3.0 R_{500}$ ($\sim 3.7\text{ Mpc}$) testable by Euclid and DESI. Crucially, confronting the locked model with **zero free parameters** against **31 completely unseen XMM-Newton clusters from REXCESS** (Pratt et al. 2009) achieves a blind RMS of $0.0597\text{ dex}$ ($\chi^2_{\rm red} = 0.56$ at canonical $p = 2, x_0 = 3.00 \times 10^{-5}$) and $0.0823\text{ dex}$ ($\chi^2_{\rm red} = 1.06$ under the turnaround gauge), with $< 0.02\text{ dex}$ cool-core or dynamical-state bias, decisively outperforming Standard MOND ($\chi^2 = 141.6$) and locked Hydro-$\Lambda$CDM ($\chi^2 = 632.2$).

In the dynamical and cosmological sectors, a linear perturbation filter ($z = 10^4 \to 0$) rules out literal relativistic $-\xi^2(\nabla Q)^2$ ($\mathcal{K}_2 = 1$) and kills the Bullet-only window $\xi = 30\text{--}80\text{ kpc}$ on Planck damping-tail ($\ell = 2080$) and eBOSS RSD ($\Delta\chi^2 = +21.66$) constraints, tightening the healing length $40\times$ to $\xi \le 2.0\text{ kpc}$ ($\xi_{\rm cov}/\sqrt{\mathcal{K}_2} \le 3.3\text{ pc}$, reconciling static $R_{\rm dec} \approx 500\text{ kpc}$ via $\mathcal{K}_2 \le 1.54 \times 10^{-5}$). This locked window passes 4/4 dissociative cluster mergers (Bullet, El Gordo, Baby Bullet, 700-Myr Musket Ball) and a 20-point joint Planck $\theta_*$ + DESI DR1 (2024) BAO + eBOSS RSD $f\sigma_8(z)$ likelihood ($\Delta\chi^2 = +0.08$ vs. $\Lambda$CDM), while an electromagnetic permittivity audit closes $|\lambda_Q| \lesssim 1$ (electromagnetically inert condensate). Finally, across 16 $R_{\rm proj}$-resolved cluster UDGs (including 6 blind 2025/2026 Hydra-I UDGs), the turnaround gauge outperforms MOND+EFE in every cluster ($\Delta\chi^2 = +46.4$), whereas a forensic audit of 10 Toloba et al. (2023) Virgo globular-cluster UDGs transparently isolates `NGVSUDG-11 / VLSB-B` ($N_{\rm GC,spec} = 14$, 11 HST-resolved, $+3.9\sigma$) as an unresolved tension pending direct stellar-body spectroscopy.

---

## 1. Introduction

Standard $\Lambda$CDM cosmology successfully accounts for Cosmic Microwave Background (CMB) acoustic peaks and large-scale structure via collisionless cold dark matter, yet direct-detection searches (LUX-ZEPLIN) have reached the coherent $^8\text{B}$ solar neutrino floor without particle detection, and replicating the tight, low-scatter galactic Radial Acceleration Relation (RAR) requires fine-tuned baryonic feedback. Conversely, static Modified Newtonian Dynamics (MOND; $a_0 \approx 1.20 \times 10^{-10}\text{ m s}^{-2}$) reproduces galactic rotation curves organically, but under-predicts galaxy-cluster core masses by $2\text{--}4\times$ and fails to match the lensing–gas offset of the Bullet Cluster (1E 0657-56) without additional dark components.

Motivated conceptually by the *Abhidharmakośa* paradigm of a continuous, interdependently responsive medium rather than rigid discrete substance, we test whether a stratified relativistic field theory in the AeST/EMOND effective-theory class (Skordis & Złośnik 2021; Zhao & Famaey 2012) can unify galactic rotation curves, galaxy clusters, dissociative mergers, cluster ultra-diffuse galaxies (UDGs), and linear cosmology under a single potential-depth response law—and we explicitly identify where the framework succeeds, where its parameter space is killed, and where unresolved observational tensions remain.

---

## 2. Phase I: Falsification of Discrete-Lattice Vacuum Hypotheses

Before adopting a continuum field theory, we tested discrete dyadic ($2^{-k}$), cuboctahedral ($O_h$), and elastic-lattice spacetime hypotheses across four public catalogs (Table 1). Every discrete-lattice signature was decisively falsified, establishing that the gravitational vacuum response is strictly continuous.

**Table 1: Summary of Discrete-Lattice Falsification Audits**

| Test | Catalog / System | Discrete Prediction | Empirical Result | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| 1a | SPARC (93 discs, 2,059 pts) | Dyadic radial shells locked to $r_M$ or $R_{\rm eff}$ | $r_M$: $p = 0.989$, $\epsilon = 0.001 \pm 0.011$; $R_{\rm eff}$: $p = 0.124$ | **Falsified** ($\epsilon < 0.02\text{--}0.03$) |
| 1b | SPARC (61 discs, $\ge 1.5\text{ oct}$) | Incoherent base-$2$ / $\sqrt{3}$ ripples | Base 2: $0.060$ vs. $0.086$ null ($p = 0.996$) | **Falsified** |
| 2 | Milky Way (11 classical sats) | $O_h$ cuboctahedral vertex alignment | $0.9623$ vs. $0.9558$ null ($p = 0.190$) | **Null** |
| 3 | MPC Distant TNOs (10,362 objs) | Shells at 46.8, 81.0, 140.3 AU | 81 AU: 106 vs. 107.5 null; 140 AU: 13 vs. 16.5 null | **Null** (42–46 AU MMR aliasing) |
| 4 | Bullet Cluster (1E 0657-56) | Elastic lattice snap-back | $t_{\rm snap} = 0.59\text{ Myr}$ ($250\times$ too fast vs. $150\text{ Myr}$) | **Falsified** (requires fluid condensate) |

---

## 3. Covariant Action, The Co-Arising Scaling Law & Strong-Field Limits

### 3.1 Stratified Metric–Vector–Scalar (*Earth–Water–Wind*) Action

We couple the spacetime metric $g_{\mu\nu}$, a unit-timelike vector field $A_\mu$ ($g^{\mu\nu}A_\mu A_\nu = -1$), and a dimensionless scalar tension field $\phi$:
$$S = \int d^4x \sqrt{-g} \left[ \frac{c^4}{16\pi G} R - \frac{c^4}{16\pi G}\left(K_B F_{\mu\nu}F^{\mu\nu} + \lambda(A_\mu A^\mu + 1)\right) - \frac{a_{\rm eff}^2(\Phi)}{8\pi G}\mathcal{F}(X) + \frac{c^4}{16\pi G}\mathcal{K}_2(Q - Q_0)^2 - \frac{\xi^2 c^4}{16\pi G}(\nabla_\mu Q)(\nabla^\mu Q) \right] + S_{\rm matter}[\tilde{g}_{\mu\nu}, \psi]$$
with disformal matter coupling $\tilde{g}_{\mu\nu} = e^{-2\phi} g_{\mu\nu} - 2\sinh(2\phi) A_\mu A_\nu$, spatial scalar invariant $X = c^4 q^{\mu\nu}\nabla_\mu\phi\nabla_\nu\phi / a_{\rm eff}^2(\Phi)$ ($q^{\mu\nu} = g^{\mu\nu} + A^\mu A^\nu$), and temporal condensate density $Q \equiv A^\mu\nabla_\mu\phi$. Tensor modes propagate strictly at $c_{\rm GW} = c$, identically satisfying GW170817 ($|c_{\rm GW}/c - 1| < 10^{-15}$), while light deflection obeys $\Phi_{\rm lens} = \Phi_N + \phi = \Phi_{\rm eff}$.

### 3.2 Canonical Co-Arising Scaling Law & First-Principles $x_0$ Derivation

All static potential-depth susceptibilities follow the rational quadratic pole law (`src/buddhas_void/co_arising.py`):
$$a_{\rm eff}(x) = a_0 \left[1 + \left(\frac{x}{x_0}\right)^2\right], \qquad f_{\rm coh}(x) = \left[1 + \left(\frac{x}{x_0}\right)^2\right]^{-1}, \qquad x \equiv \frac{|\Phi|}{c^2}.$$
In a weak-field metric $g_{00} = -(1 + 2\Phi/c^2)$, $A_\mu A^\mu = -1$ forces $A^0 \approx 1 - \Phi/c^2$, shifting $\delta Q = -Q_0 \Phi/c^2$. Balancing $\mathcal{K}_2 \delta Q - \xi^2 \nabla^2(\delta Q) = \text{source}$ defines the static decoherence radius $R_{\rm dec} = \xi / \sqrt{\mathcal{K}_2}$. Equating $|\Phi_0|/R_{\rm dec} = a_0$ yields:
$$x_0 = \frac{|\Phi_0|}{c^2} = \frac{a_0 \xi}{c^2 \sqrt{\mathcal{K}_2}}.$$
* **Canonical Stiffness & Cosmological Reconciliation:** For $\mathcal{K}_2 = \frac{1}{2}(a_0/cH_0)^2 \approx 0.0168$, $x_0 = \sqrt{2}(H_0 \xi / c) = 2.544 \times 10^{-5}$ at $\xi = 80\text{ kpc}$. Once linear CMB/BAO/RSD constraints (§6) tighten the dynamic healing length to $\xi \le 2.0\text{ kpc}$, maintaining the static halo scale $R_{\rm dec} \approx 500\text{--}600\text{ kpc}$ ($x_0 \approx 2.0\text{--}2.5 \times 10^{-5}$) requires $\mathcal{K}_2 = (\xi/R_{\rm dec})^2 \le 1.54 \times 10^{-5}$.
* **Automatic Strong-Field GR Recovery:** Under $g_{\rm obs} = g_{\rm int}\,\nu(\sqrt{g_{\rm int}^2 + (f_{\rm coh} g_{\rm ext})^2}/a_{\rm eff})$ with $\nu(y) = [1 - e^{-\sqrt{y}}]^{-1}$, automated tests (`tests/test_co_arising.py`) confirm $|(g_{\rm obs} - g_N)/g_N| < 10^{-15}$ at $1\text{ AU}$ (Solar System) and $< 10^{-25}$ on both a $1.4\,M_\odot, 12\text{ km}$ Neutron Star ($x = 0.172$) and a $10\,M_\odot$ Black Hole horizon ($x = 0.50$) with zero external screening patches.

---

## 4. Static Calibration, Full Block Covariance & FLRW Turnaround Gauge

Thermal gas-dispersion scaling $a_{\rm eff}(T_X)$ is falsified by the central cool-core temperature inversion in stacked X-COP clusters ($T_X$ rises $7.47 \to 8.12\text{ keV}$ from $0.10$ to $0.20 R_{500}$ while $\Delta_{\rm RAR}$ drops $+0.597 \to +0.521\text{ dex}$, leaving $0.1869\text{ dex}$ RMS). Replacing $T_X$ with monotonic potential depth $|\Phi(r)|/c^2$ collapses the stacked X-COP radial scatter to $0.0395\text{ dex}$ ($r = +0.996$).

We reconstructed the 161-point public-archive dataset (`gravity_master_161.csv`: 83 SPARC spirals, 20 Lovisari groups, 48 X-COP cluster bins, 10 CLASH massive cores) and built a full $161 \times 161$ block-correlated intra-cluster covariance matrix ($\rho_{\rm cluster} = 0.70$, systematic floor $\sigma_{\rm sys} = 0.05\text{ dex}$). Extending an un-truncated Minkowski-referenced NFW potential $|\Phi_{\rm NFW}(r)|$ out to $1.5 R_{500} \approx R_{200}$ exposed a $+54\%$ weak-lensing mass excess ($1.54\times$) in tension with Ettori et al. (2019)'s $< 15\%$ WL–HSE agreement. Referencing the cluster potential perturbation to the physical FLRW zero-velocity turnaround boundary $r_{\rm ta} = 2.0 R_{200}$,
$$|\Phi_{\rm bg}(r)| = \max\!\left(0,\; |\Phi(r)| - |\Phi(2.0 R_{200})|\right),$$
completely eliminates the $R_{200}$ tension with **zero new parameters** and surges the exact Bayesian marginal likelihood against 4-parameter Hydro-$\Lambda$CDM + free hydrostatic mass bias (`M4`, Table 2).

**Table 2: Full-Covariance 161-Point Bayesian Evidence ($\rho = 0.70, \sigma_{\rm sys} = 0.05\text{ dex}$) & X-COP Outskirt Lensing**

| Model / Potential Gauge | $k$ | Locked $x_0$ ($10^{-5}$) | $p$ | $\chi^2_{\rm red,cov}$ | $\ln B$ vs. 4-Param Hydro-$\Lambda$CDM | $M_{\rm Void}/M_{\rm NFW}$ ($1.5 R_{500} \approx R_{200}$) | $M_{\rm Void}/M_{\rm NFW}$ ($3.0 R_{500} \approx 3.7\text{ Mpc}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Un-truncated NFW (`v6.0` free-$p$) | 2 | 4.54 (v6.0: 2.58) | 2.53 (1.78) | 1.088 | +26.10 | 1.16× (1.54× locked) | 1.44× (1.85× locked) |
| **FLRW `2.0 R₂₀₀` Turnaround (`v6.1` Lock)** | **2** | **1.99** | **1.80** | **0.854** | **+44.73** | **1.01×** | **1.14× (+14% Euclid/DESI)** |
| **Strict Canonical `p = 2` (`2.0 R₂₀₀`, Exp 25)** | **1** | **2.88** | **2.00 (locked)** | **1.140** | **($\Delta\ln Z = +3.18$ vs. untrunc)** | **~1.02×** | **~1.14×** |

---

## 5. Blind Zero-Free-Parameter Validation: Unseen REXCESS 31 Clusters (`N-01`)

To eliminate internal-catalog circularity, we downloaded the primary XMM-Newton REXCESS archive (Pratt et al. 2009; Arnaud et al. 2010) and evaluated all locked models with **zero free parameters** on all **31 unseen clusters** (`rexcess_31_blind.csv`, median $f_{\rm gas}(R_{500}) = 0.1112$, $\sigma = 0.08\text{ dex}$; Table 3).

**Table 3: Zero-Free-Parameter Blind Comparison on Unseen REXCESS 31 Clusters**

| Locked Model (0 Free Params) | RMS (dex) | Mean Bias (dex) | $\chi^2$ ($\text{dof}=31$) | $\chi^2_{\rm red}$ | CC $-$ NCC (dex) | Rel $-$ Dist (dex) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Standard Fixed-$a_0$ MOND | 0.1710 | +0.1680 | 141.62 | 4.57 | −0.0055 | +0.0055 |
| Hydro-$\Lambda$CDM `M3` (locked to 161-pt) | 0.3613 | −0.3595 | 632.21 | 20.39 | −0.0043 | +0.0079 |
| **Co-Arising Canonical $p = 2$ ($x_0 = 3.00\times 10^{-5}$, untrunc)** | **0.0597** | **+0.0105** | **17.29** | **0.56** | **~−0.01** | **~−0.03** |
| **Void `v6.0` ($x_0 = 2.58\times 10^{-5}, p = 1.777$, untrunc)** | **0.0596** | **−0.0150** | **17.19** | **0.55** | **−0.0131** | **−0.0300** |
| **Void `v6.1` Turnaround ($x_0 = 1.99\times 10^{-5}, p = 1.80$)** | **0.0823** | **+0.0767** | **32.77** | **1.06** | **−0.0102** | **−0.0175** |

Every locked Void formulation crushes Standard MOND ($\Delta\chi^2 = +108.9$ to $+124.4$) and locked Hydro-$\Lambda$CDM ($\Delta\chi^2 = +599.4$ to $+615.0$) with negligible dynamical-state bias ($\le 0.03\text{ dex}$). The $+0.077\text{ dex}$ offset of the `v6.1` turnaround lock relative to un-truncated `v6.0` traces directly to REXCESS's lower median gas fraction ($0.1112$) compared to our Vikhlinin-modeled X-COP calibration ($0.1504$).

---

## 6. Dissociative Mergers, Linear Cosmology Hard Filter & EM Closure

### 6.1 Phase-Incoherent Merger Ensemble (`Exp 06, 13`)
Integrating the 1D Equivalence-Principle Split-Step Fourier Method (SSFM) Madelung equations ($i\nu_{\rm kin}\partial_t\Psi_k = -\frac{1}{2}\nu_{\rm kin}^2\partial_x^2\Psi_k + \Phi\Psi_k$, $\rho_{\rm cond} = |\Psi_1|^2 + |\Psi_2|^2$) falsifies phase-coherent single-wavefunction mergers (97–216 kpc interference offsets) and establishes $\xi \le 80\text{ kpc}$ from Bullet Cluster kinematics alone (diffracting at $150\text{ kpc}$). At the CMB-tightened lock $\xi = 2.0\text{ kpc}$, the condensate passes **4/4 real dissociative mergers** with $98\text{--}101\%$ core retention and zero late-time dispersion: **Bullet Cluster** ($150\text{ Myr}$: $0.00\text{ kpc}$), **El Gordo** ($300\text{ Myr}$: $0.11\text{ kpc}$), **Baby Bullet** ($250\text{ Myr}$: $10.28\text{ kpc} < 15\text{ kpc}$), and the evolved $700\text{ Myr}$ **Musket Ball** ($0.01\text{ kpc}$).

### 6.2 Linear Perturbations, Joint Planck + DESI 2024 BAO + RSD & EM Closure (`Exp 11, 18`)
Integrating coupled 2-fluid $(\delta_Q, \delta_b)$ perturbation ODEs from $z = 10^4 \to 0$ kills the literal relativistic $-\xi^2(\nabla Q)^2$ term ($\mathcal{K}_2 = 1$) for all $\xi \ge 0.05\text{ kpc}$ and kills Madelung $\xi = 30\text{--}80\text{ kpc}$ on CMB damping-tail ($\ell = 2080$: $0.259\text{--}0.865$) and linear LSS $P(0.30)$ ($0.001\text{--}0.004$). Confronting the surviving window against **20 external cosmological points**—Planck 2018 $100\theta_* = 1.04109 \pm 0.00030$, **DESI DR1 (2024 VI Table 1)** 12 BAO measurements (exact $2\times 2$ correlations), and **6dFGS + MGS + BOSS + eBOSS DR16** 7 $f\sigma_8(z)$ points (Table 4)—confirms **`ξ ≤ 2.0 kpc`** (`ξ_cov/√K_2 ≤ 3.3 pc`) passes cleanly ($\Delta\chi^2 = +0.08$), while independently killing $\xi = 30\text{ kpc}$ by $> 4.6\sigma$ ($\Delta\chi^2 = +21.66$). A ready-to-run `CLASS_AeST` configuration (`buddhas_void_v61_class_aest.ini`) is archived for full $C_\ell^{TT,TE,EE}$ verification.

**Table 4: Joint 20-Point External Cosmological Likelihood (`Planck θ_*` + `DESI 2024 BAO` + `eBOSS RSD`)**

| Healing Length $\xi$ (kpc) | $\sigma_8(0)$ | $S_8$ | DES Y3 Tension | RSD $\chi^2$ (7 pts) | Joint $\chi^2$ (20 pts) | $\Delta\chi^2$ vs. $\Lambda$CDM | Verdict |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.0 ($\Lambda$CDM) | 0.8111 | 0.8314 | $+3.26\sigma$ | 6.36 | 31.72 | +0.00 | Baseline |
| **2.0 (Locked)** | **0.8084** | **0.8286** | **$+3.09\sigma$** | **6.45** | **31.80** | **+0.08** | **PASS** |
| 10.0 | 0.7794 | 0.7989 | $+1.35\sigma$ | 8.11 | 33.47 | +1.75 | Barred by $P(0.30)$ |
| 30.0 (Old v6.0) | 0.6671 | 0.6838 | $-5.42\sigma$ | 28.03 | 53.38 | +21.66 | **KILLED ($>4.6\sigma$)** |

*Electromagnetic Closure:* Testing a direct condensate-density permittivity coupling against achromatic lensed FRB/AGN timing and XRISM/Hitomi intracluster plasma-frequency residuals closes the electromagnetic window at $|\lambda_Q| \lesssim 1$. The Wind condensate remains strictly **electromagnetically inert**.

---

## 7. Out-of-Sample Cluster UDGs & Honest Virgo `VLSB-B` Forensics (`Exp 03, 10, 14, 17`)

With zero free parameters, evaluating Decoupled-EFE (`f_coh(x_ext)`) at verified J2000 coordinates and 3D-deprojected NFW host potentials across **16 spectroscopic cluster UDGs** (5 Coma, 4 Perseus, 1 Virgo, and 6 blind 2025/2026 Hydra-I UDGs from Gannon et al. 2024+ / Buttitta et al. 2025 / Doll et al. 2026) shows that the FLRW `2.0 R₂₀₀` turnaround gauge resolves the Perseus over-prediction ($\chi^2 = 35.16 \to 11.49$) and beats Standard MOND+EFE in **every cluster individually** (combined $\chi^2 = 116.32$ vs. $162.69$, $\Delta\chi^2 = +46.4$ raw; $+27.6$ with $3\text{ km s}^{-1}$ systematic floor).

*Unresolved Virgo GC-UDG Tension (`N-02`):* Extracting all **10 Virgo globular-cluster-selected UDGs** from Toloba et al. (2023, NGVS XXXV) with exact J2000 coordinates and HST distances (`virgo_toloba2023_10.csv`), Void v6.1 ($\chi^2 = 56.39$) beats MOND+EFE ($62.60$) and nails the massive UDG `VCC 1448` ($44.7$ vs. $48^{+16}_{-11}\text{ km s}^{-1}$, $+0.3\sigma$). However, while small-$N$/ICGC contamination flags `NGVSUDG-19` ($N=3$), `NGVSUDG-20` ($N=6$, Virgo ICGC velocity core), and `VCC 811` ($N=6$, ICGC core), **`NGVSUDG-11 / VLSB-B`** ($N_{\rm GC,spec} = 14$, **11 HST-resolved GCs**, isolated foreground at $12.7\text{ Mpc}$, un-stripped $R_e/r_t = 0.18$) exhibits $\sigma_{\rm GC} = 45^{+14}_{-10}\text{ km s}^{-1}$ vs. $6.2\text{ km s}^{-1}$ (**$+3.9\sigma$**). Because `VCC 1287` (the only Toloba+23 galaxy with both tracers) shows $\sigma_{\rm GC} = 39$ vs. stellar $\sigma_* = 19 \pm 6\text{ km s}^{-1}$ (matching Void's $16.0\text{ km s}^{-1}$), deep IFU stellar-body spectroscopy ($\sigma_*$) of `VLSB-B` and `VCC 1017` ($+3.2\sigma$) provides a decisive near-term falsification test for all MOND-family theories.

---

## 8. Limitations & Falsifiable Predictions

**Explicit Limitations:** (1) Full compiled `CLASS_AeST` $C_\ell^{TT,TE,EE}$ Planck likelihood execution remains pending (note that $\xi \le 2.0\text{ kpc}$ yields $S_8 = 0.8286$ and does not resolve the weak-lensing $S_8$ tension); (2) Direct profile fitting against raw simulated halos from BAHAMAS / TNG-Cluster and harmonizing X-COP vs. REXCESS $f_{\rm gas}$ calibrations remain open; (3) Full 3D MHD + AMR merger simulations are needed beyond 1D SSFM; (4) `VLSB-B` remains an active tension pending stellar $\sigma_*$. This model stays strictly inside the non-revolutionary AeST/EMOND effective-theory class.

**Four Decisive Falsifiable Predictions:**
1. **Euclid / DESI Cluster Outskirts ($3.0 R_{500} \approx 3.7\text{ Mpc}$):** Match NFW to $\sim 1\%$ at $R_{200}$ ($1.01\times$), followed by a $+14\%$ ($1.14\times$) deep-MOND lensing excess at $3.0 R_{500}$.
2. **Virgo UDG Stellar-vs.-GC Tie-Breaker:** Direct stellar $\sigma_*$ in `VLSB-B` and `VCC 1017` must drop $\ge 2\times$ below $\sigma_{\rm GC}$ toward $6\text{--}15\text{ km s}^{-1}$ or falsify the MOND-family sector in isolated/Virgo dwarfs.
3. **Sub-15 kpc Dissociative Merger Centroids:** High-resolution JWST/HST weak lensing of high-speed mergers must keep dark-potential centroids aligned with galaxies to $\Delta x < 15\text{ kpc}$ ($\xi \le 2.0\text{ kpc}$).
4. **Full `CLASS_AeST` CMB Polarization:** Executing `buddhas_void_v61_class_aest.ini` ($\xi_{\rm cov}/\sqrt{\mathcal{K}_2} \le 3.3\text{ pc}$) must preserve Planck $C_\ell^{TT,TE,EE}$ to $< 0.5\%$ through $\ell = 2000$.

---

## 9. References

* Alam, S., et al. 2021, Phys. Rev. D, 103, 083533 (eBOSS DR16 Consensus RSD $f\sigma_8$).
* Arnaud, M., Pratt, G. W., Piffaretti, R., et al. 2010, A&A, 517, A92 (REXCESS Universal Pressure Profile).
* Clowe, D., Bradač, M., Gonzalez, A. H., et al. 2006, ApJL, 648, L109 (Bullet Cluster Lensing).
* DESI Collaboration (Adame, A. G., et al.) 2024, arXiv:2404.03002 (DESI 2024 VI BAO Constraints).
* Eckert, D., Ghirardini, V., Ettori, S., et al. 2019, A&A, 621, A40 (X-COP Cluster Profiles).
* Ettori, S., Ghirardini, V., Eckert, D., et al. 2019, A&A, 621, A39 (X-COP Hydrostatic Masses).
* Gannon, J. S., Forbes, D. A., Romanowsky, A. J., et al. 2024, MNRAS, 527, 2114 (Spectroscopic UDG Catalog).
* Lelli, F., McGaugh, S. S., & Schombert, J. M. 2016, AJ, 152, 157 (SPARC Database).
* Lovisari, L., Reiprich, T. H., & Schellenberger, G. 2015, A&A, 573, A118 (Galaxy Group Scaling Relations).
* Pratt, G. W., Croston, J. H., Arnaud, M., & Böhringer, H. 2009, A&A, 498, 361 (REXCESS Cluster Catalog).
* Skordis, C., & Złośnik, T. 2021, Phys. Rev. Lett., 127, 161302 (AeST Relativistic MOND).
* Tian, Y., Umetsu, K., Ko, C.-M., et al. 2020, ApJ, 896, 70 (CLASH Cluster RAR).
* Toloba, E., Sales, L. V., Lim, S., et al. 2023, ApJ, 951, 77 (NGVS XXXV Virgo GC-UDGs).
* Zhao, H. S., & Famaey, B. 2012, Phys. Rev. D, 86, 067301 (Extended MOND).
