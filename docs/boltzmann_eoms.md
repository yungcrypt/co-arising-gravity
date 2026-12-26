# Linearized Perturbation Equations, Stability Proof, and Referee Audit of the AeST / Co-Arising Cosmological Sector

*Document ID:* `docs/boltzmann_eoms.md`  
*Companion Code:* `src/buddhas_void/aest_boltzmann.py` | `tests/test_boltzmann_stability.py` | `experiments/31_referee_grid_and_ablation.py`

---

## 1. Ghost-Free Covariant Action & Notation Disambiguation

To eliminate both the **Ostrogradsky ghost** and any notational ambiguity between the gravitational Aether field and Standard Model electromagnetism, we write the stratified *Earth–Water–Wind* action in metric signature $(-,+,+,+)$ as:

$$S = \int d^4x\,\sqrt{-g}\left[ \frac{c^4}{16\pi G}R - \frac{c^4}{16\pi G}\Big(K_B\,W_{\mu\nu}W^{\mu\nu} + \lambda(A_\mu A^\mu + 1)\Big) - \frac{a_{\rm eff}^2(Q)}{8\pi G}\,\mathcal{F}(X) + \frac{c^4}{16\pi G}\,\mathcal{K}(Q) - \frac{\xi_{\rm cov}^2 c^4}{16\pi G}\,q^{\mu\nu}(\nabla_\mu Q)(\nabla_\nu Q) \right] + S_{\rm m}[\tilde{g}_{\mu\nu}, \psi]$$

where:
- **$W_{\mu\nu} \equiv \nabla_\mu A_\nu - \nabla_\nu A_\mu$** is the **gravitational Aether vector field strength** (strictly distinct from the Standard Model electromagnetic tensor $F^{\rm EM}_{\mu\nu}$). The Aether field $A_\mu$ has **zero minimal or non-minimal coupling to photons**; our electromagnetic closure ($|\lambda_Q| \lesssim 1$) specifically constrains direct non-minimal condensate–photon operators $\lambda_Q (Q-Q_0) F^{\rm EM}_{\mu\nu} F^{\rm EM\,\mu\nu}$.
- **$q^{\mu\nu} \equiv g^{\mu\nu} + A^\mu A^\nu$** projects $\nabla_\mu Q$ strictly onto the **spatial hypersurface orthogonal to $A^\mu$**.
  - **Why this projection is mandatory (Ostrogradsky Ghost Elimination):** Because $Q \equiv A^\mu\nabla_\mu\phi$ already contains one time derivative ($\dot{\phi}$), an unprojected $(\nabla_\mu Q)(\nabla^\mu Q) = -c^{-2}(\dot{Q})^2 + (\nabla Q)^2$ contains $(\ddot{\phi})^2$ and propagates an Ostrogradsky ghost. Restricting the gradient operator to $q^{\mu\nu}(\nabla_\mu Q)(\nabla_\nu Q) = a^{-2}(\nabla_i Q)^2$ removes all higher time derivatives identically, leaving a strictly second-order-in-time Hamiltonian with **zero ghosts** for $K_B \in (0, 2)$ and $\mathcal{K}''(Q) > 0$.
- **$\mathcal{K}(Q)$** is the UV-stabilized Cosh/Exp potential (Skordis & Złośnik 2021):
  $$\mathcal{K}(Q) = 2\mathcal{K}_2\,\mathcal{Z}_0^2\!\left[\cosh\!\left(\frac{Q - Q_0}{\mathcal{Z}_0}\right) - 1\right] \xrightarrow{|Q-Q_0|\ll \mathcal{Z}_0} \mathcal{K}_2(Q - Q_0)^2$$
  with **one single constant $\mathcal{K}_2 > 0$** across all cosmic epochs (no re-dialing between radiation era and today).
- **$a_{\rm eff}(Q) \equiv a_0\left[1 + \left(\frac{Q - Q_0}{Q_0\,x_0}\right)^2\right]$** lives directly inside the nonlinear *Water* kinetic sector $\mathcal{F}(X)$ ($X \equiv c^4 q^{\mu\nu}\nabla_\mu\phi\nabla_\nu\phi / a_{\rm eff}^2$). In a static weak-field halo, $Q - Q_0 = -Q_0 \Phi/c^2$, recovering $a_{\rm eff}(x) = a_0[1 + (x/x_0)^2]$ algebraically without invoking the linear gradient operator $\xi_{\rm cov}^2$.

---

## 2. Resolution of the $\mathcal{K}_2$ Stiffness Whiplash (Explicit Empty-Intersection Proof)

If one attempts to derive **both** the static cluster scale $x_0 = a_0 R_{\rm dec}/c^2 \approx 2\times 10^{-5}$ ($R_{\rm dec} = \xi_{\rm cov}/\sqrt{\mathcal{K}_2} \approx 500\text{--}600\;\mathrm{kpc}$) **and** the linear cosmological Jeans cutoff $L_{\rm grad} = \xi_{\rm cov}/\sqrt{\mathcal{K}_2}$ from the **same** linear quadratic operator $\mathcal{K}_2(Q-Q_0)^2 - \xi_{\rm cov}^2 q^{\mu\nu}\nabla_\mu Q\nabla_\nu Q$, the two requirements enter through the **exact same ratio** $\xi_{\rm cov}/\sqrt{\mathcal{K}_2}$:

- **Static cluster calibration:** $\xi_{\rm cov}/\sqrt{\mathcal{K}_2} \in [450, 650]\;\mathrm{kpc}$.
- **Full Planck 2018 Boltzmann `TT+TE+EE` survival (`Exp 29–30`):** $\xi_{\rm cov}/\sqrt{\mathcal{K}_2} \le 0.35\;\mathrm{pc}$ ($<0.5\%$; $2\sigma$ ceiling $0.50\;\mathrm{pc}$).

**No-Go Finding:** In the $(\xi_{\rm cov}, \mathcal{K}_2)$ plane, the two bands are parallel lines separated by **six orders of magnitude ($10^6\times$)**—their intersection is **strictly empty** (plotted explicitly in `figures/fig_referee_contours_k2_xi_cad2.svg` and quantified in `results/31_referee_grid_and_ablation.json`). Dialing $\mathcal{K}_2$ down from $0.0168$ to $3\times 10^{-7}$ at fixed $R_{\rm dec}$ shrinks $\xi_{\rm cov}$ without shrinking $L_{\rm grad}$.

**Clean Resolution (Zero Parameter Whiplash):**
1. **$x_0 \approx 2.0\times 10^{-5}$** is an independent infrared scale of the nonlinear *Water* kinetic coupling $a_{\rm eff}(Q)$ inside $\mathcal{F}(X)$—which is strictly quadratic in spatial gradients $(\nabla\phi)^2$ and therefore **identically dormant** on linear cosmological scales.
2. **$L_{\rm grad} \equiv \xi_{\rm cov}/\sqrt{\mathcal{K}_2} \le 0.35\;\mathrm{pc}$** is a single, epoch-independent constant of the linear *Wind* sector (fixed once for all $z = 10^7 \to 0$ and all merger simulations) with **constant $\mathcal{K}_2 > 0$**.

---

## 3. Exact Linearized Conformal-Newtonian Einstein + $A_\mu$ + $\phi$ Equations

Perturbing flat FLRW in conformal Newtonian gauge ($ds^2 = a^2(\eta)[-(1+2\psi)d\eta^2 + (1-2\phi)\delta_{ij}dx^i dx^j]$, prime $' \equiv d/d\eta$, $\mathcal{H} \equiv a'/a$, Ma & Bertschinger 1995 conventions):
$$\phi_{\rm sc}(\eta,\vec{x}) = \bar{\phi}(\eta) + \varphi(\eta,\vec{x}), \qquad A_\mu = a(\eta)\big(-1 - \psi,\;\partial_i \alpha\big).$$

Define the Skordis–Złośnik (2021) fluid variables $\delta_Q$, $v_Q \equiv \theta_Q/k$ (where $\theta_Q = k^2 \varphi / \bar{\phi}'$), vector electric perturbation $E_\alpha \equiv \alpha' + \psi$, and gauge-invariant combination $\chi \equiv \varphi + \bar{\phi}'\alpha$:

### 3.1 Metric Constraint Equations (Exact GR Form)
$$k^2 \phi + 3\mathcal{H}(\phi' + \mathcal{H}\psi) = -4\pi G a^2\big(\bar{\rho}_Q\delta_Q + \bar{\rho}_b\delta_b + 4\bar{\rho}_\gamma\Theta_0 + 4\bar{\rho}_\nu\mathcal{N}_0\big)$$
$$k^2(\phi - \psi) = -32\pi G a^2\big(\bar{\rho}_\gamma\Theta_2 + \bar{\rho}_\nu\mathcal{N}_2\big)$$
*(Notice the Aether–Scalar sector adds zero anisotropic stress at linear order.)*

### 3.2 *Wind* Condensate Continuity, Euler, and Vector-Aether Equations
$$\delta_Q' = 3\mathcal{H}\big(w_Q\delta_Q - \Pi_Q\big) - (1 + w_Q)\big(k v_Q - 3\phi'\big)$$
$$v_Q' = -\mathcal{H}\big(1 - 3c_{\rm ad}^2\big)v_Q + k\psi + \frac{k}{1 + w_Q}\,\Pi_Q$$
$$K_B\big(E_\alpha' + \mathcal{H}E_\alpha\big) = -(2 - K_B)\mathcal{H}\left[\frac{\Pi_Q}{1+w_Q} + \mathcal{H}\left(\frac{v_Q}{k} + \alpha\right) - 3c_{\rm ad}^2\mathcal{H}\alpha\right], \qquad \alpha' = E_\alpha - \psi$$

where the effective pressure contrast $\Pi_Q$ combines the AeST adiabatic pressure, vector-aether backreaction, and the ghost-free spatial gradient stiffness $-\xi_{\rm cov}^2 q^{\mu\nu}\nabla_\mu Q\nabla_\nu Q$:

$$\Pi_Q = \Big[c_{\rm ad}^2(a) + c_{\rm grad}^2(k, a)\Big]\delta_Q + \frac{c_{\rm ad}^2(a)\,k^2}{8\pi G a^2 \bar{\rho}_Q}\Big[K_B E_\alpha + (2 - K_B)\mathcal{H}\Big(\frac{v_Q}{k} + \alpha\Big)\Big]$$

with **exact causal gradient sound speed squared**:
$$c_{\rm grad}^2(k, a) = \frac{(L_{\rm grad}\,k/a)^2}{1 + 3(L_{\rm grad}\,k/a)^2}, \qquad L_{\rm grad} \equiv \frac{\xi_{\rm cov}}{\sqrt{\mathcal{K}_2}}.$$
*(Note: For $L_{\rm grad} k / a \ll 1$, $c_{\rm grad}^2 = (L_{\rm grad}\,k/a)^2$; at ultra-high physical wavenumbers $k/a \gg L_{\rm grad}^{-1}$, causal relativistic saturation bounds $c_{\rm grad}^2 \le 1/3 < 1$, preventing superluminality!)*

### 3.3 Exact Dispersion Relation $\omega^2(k, a)$ & Derivation of $m_{\rm eff}$

Eliminating $v_Q$ in the sub-horizon, Cosh/Exp-stabilized dust limit ($w_Q \to 0$, $c_{\rm ad}^2 \to 0$, negligible Aether backreaction) yields the exact linearized wave equation for $\delta_Q$:
$$\delta_Q'' + \mathcal{H}\delta_Q' + \left[c_{\rm grad}^2(k, a)\,k^2 - 4\pi G a^2 \bar{\rho}_Q\right]\delta_Q = 4\pi G a^2 \bar{\rho}_b\delta_b.$$

Reading off the physical acoustic frequency $\omega_{\rm phys}^2 = (k_{\rm phys})^2 c_{\rm grad}^2$ (where $k_{\rm phys} = k/a$) for $L_{\rm grad} k_{\rm phys} \ll 1$:
$$\omega_{\rm phys}^2(k, a) = c^2 L_{\rm grad}^2\,\left(\frac{k}{a}\right)^4 \equiv \left(\frac{\hbar}{2 m_{\rm eff}}\right)^2\left(\frac{k}{a}\right)^4 \quad \Longrightarrow \quad m_{\rm eff} = \frac{\hbar}{2 c L_{\rm grad}}.$$
This proves **why** the linear Jeans dispersion of the spatial gradient operator $-\xi_{\rm cov}^2 q^{\mu\nu}\nabla_\mu Q\nabla_\nu Q$ is **mathematically isomorphic** to a non-relativistic ultralight scalar / fuzzy dark matter (ULDM) fluid of mass $m_{\rm eff} = \hbar/(2cL_{\rm grad})$ whenever $c_{\rm ad}^2 \ll c_{\rm grad}^2$ (explaining why our full Boltzmann solver blindly recovered Hložek et al. 2015's $m \gtrsim 10^{-24}\;\mathrm{eV}$ CMB bound!).

### 3.4 Exact Stability Conditions Across $z \in [0, 10^7]$ and $k \in [10^{-4}, 1.0]\;h\,\mathrm{Mpc}^{-1}$

Verified programmatically in `tests/test_boltzmann_stability.py` across 400 $(z, k)$ grid points:
1. **No Ghost:** $0 < K_B < 2$, $\mathcal{K}_2 > 0$, strictly spatial $q^{\mu\nu}\nabla_\mu Q\nabla_\nu Q$ (zero $\ddot{\phi}^2$ Ostrogradsky modes).
2. **No Gradient Instability:** $c_{\rm eff}^2(k, a) = c_{\rm ad}^2(a) + c_{\rm grad}^2(k, a) \ge 0$ everywhere.
3. **Subluminal Causality:** $0 \le c_{\rm eff}^2(k, a) \le 1$ (specifically $\le 2/3 < 1$) for all $(z, k)$, and $c_{\rm GW} = c$ identically.
4. **No Exponential Radiation-Era Runaway:** Eigenvalues of the coupled linear Boltzmann matrix $A(\eta)$ remain bounded and non-singular throughout tight coupling ($z = 10^7 \to 1100$).

---

## 4. Exact Planck 2018 Likelihood Definition, 6-Parameter Marginalization & Caveats

All $\Delta\chi^2_{\rm fix}$ values reported in `Exp 29–31` and Paper I Table V evaluate the **fixed-parameter diagonal binned $\chi^2$** over the 215 official Planck 2018 PR3 binned power-spectrum measurements (`83 TT` R3.01 + `66 TE` R3.02 + `66 EE` R3.02, $\ell = 48\text{--}2499$):
$$\chi^2_{\rm diag} \equiv \sum_{X \in \{TT, TE, EE\}} \sum_{b=1}^{N_X} \left(\frac{D_{\ell_b}^{X,\rm pred} - D_{\ell_b}^{X,\rm obs}}{\sigma_b^X}\right)^2, \qquad D_{\ell}^{X,\rm pred} = D_\ell^{X,\rm CAMB\text{-}lensed}(\vec{\theta}) \times \frac{D_\ell^{X,\rm AeST}}{D_\ell^{X,\Lambda\rm CDM}}.$$

**Explicit Bookkeeping & 6-Parameter Marginalization (`Exp 35`):**
1. **Fixed vs. 6-Parameter Profile-Likelihood Marginalization (`Exp 35`):** Computing the exact 6-parameter Fortran `CAMB 2.0.5` Jacobian over $\vec{\theta} = (H_0, \Omega_b h^2, \Omega_Q h^2, \ln 10^{10} A_s, n_s, \tau)$ with the Planck 2018 low-$\ell$ `SimAll` prior ($\tau = 0.0544 \pm 0.0073$) recovers all six official Planck marginalized uncertainties (`sigma(H0)=0.58`, `sigma(ombh2)=0.00013`, `sigma(omch2)=0.00131`, `sigma(ln10As)=0.0141`, `sigma(ns)=0.0037`, `sigma(tau)=0.0070`). Minimizing over all 6 parameters (verified against exact nonlinear CAMB at $L_{\rm grad}=0.80\;\mathrm{pc}$: linearized $\Delta\chi^2_{\rm marg} = -2.84$ vs. nonlinear $-2.99$) shows:
   - **Fixed-parameter bound:** $L_{\rm grad} \le 0.35\;\mathrm{pc}$ ($\Delta\chi^2_{\rm fix} \le +1.23$, $<0.4\%$ max shift), $2\sigma$ ceiling $0.58\;\mathrm{pc}$ ($\xi \le 0.35\;\mathrm{kpc}$).
   - **6-parameter marginalized Planck-only bound:** Freeing $(H_0, \omega_b, \omega_c, A_s, n_s, \tau)$ relaxes the Planck-only $2\sigma$ ceiling all the way to **$L_{\rm grad} \approx 3.3\;\mathrm{pc}$** ($m_{\rm eff} \gtrsim 9.6\times 10^{-25}\;\mathrm{eV}$—matching Hložek et al. 2015/2018's exact published Planck-only ULDM bound!), while $L_{\rm grad} \in [0.35, 1.20]\;\mathrm{pc}$ mildly improves 215-bin $\chi^2$ ($\Delta\chi^2_{\rm marg} = -0.89$ to $-3.83$) with $<0.7\sigma$ parameter shifts ($|\Delta H_0| \le 0.42$, $|\Delta n_s| \le 0.0006$) and lowers $S_8$ to `0.803` without invoking $c_{\rm ad}^2$. At $L_{\rm grad} = 3.34\;\mathrm{pc}$, however, absorbing the radiation-era shift requires $\Delta H_0 = -1.64\;\mathrm{km\,s^{-1}\,Mpc^{-1}}$ ($H_0 = 65.7$) and $\Delta n_s = -0.0069$ ($\Delta\chi^2_{\rm marg} = +2.35$ with $\tau$ prior; $+13.36$ without $\tau$ prior), conflicting with BAO/distance-ladder constraints. Full `plik` off-diagonal covariance & foreground nuisance MCMC remains an open final step.
2. **Why the 2-Fluid Proxy Missed the Kill (Verified by `Exp 31` Ablation):** Holding the exact same RECFAST visibility, background, photon/neutrino hierarchy, and $(\Phi, \Psi)$ coupling identical while varying only the onset redshift of $c_{\rm grad}^2(k, a)$ at $L_{\rm grad} = 3.336\;\mathrm{pc}$ gives:
   - Full radiation era ($z \le 10^6$): $\Delta\chi^2 = +130.82$ (`max|dTT| = 2.18%`, `max|dEE| = 3.69%`, $S_8 = 0.7776$).
   - $z_{\rm start} = 10^5$: $\Delta\chi^2 = -0.17$ (`max|dTT| = 0.032%`, `max|dEE| = 0.086%`).
   - $z_{\rm start} = 10^4$ (old 2-fluid proxy epoch): $\Delta\chi^2 = +0.09$ (`max|dTT| = 0.008%`, `max|dEE| = 0.044%`).
   - $z_{\rm start} = 3400$ ($z_{\rm eq}$): $\Delta\chi^2 = +0.05$ (`max|dTT| = 0.006%`, `max|dEE| = 0.003%`).
   This proves quantitatively that **99.93%** of the signal originates directly inside the $Q$-sector from $z > 10^4$ radiation-era $(k/a)^2$ Jeans suppression, with zero artifact from RECFAST visibility coupling.


---

## 5. Lyman-$\alpha$ Forest High-$k$ Cutoffs & Full 7-Parameter MCMC (`Exp 52–53`)

Extending the relativistic AeST Boltzmann solver to $z \in \{3.0, 4.2, 5.4\}$ and $k \le 15\,h\;\mathrm{Mpc}^{-1}$ (super-horizon start $\eta_i = \min(0.01/k, 0.5)\;\mathrm{Mpc}$, $z \sim 10^8$) and running three 7-parameter Metropolis-Hastings MCMC ensembles (`120,000` post-burn samples each, $\max\hat{R} \le 1.022$) over $(\Omega_b h^2, \Omega_Q h^2, H_0, n_s, \ln 10^{10}A_s, \tau, L_{\rm grad})$ establishes:
1. **CMB Window Killed by Lyman-$\alpha$:** $L_{\rm grad} = 0.20\text{--}0.35\;\mathrm{pc}$ suppresses $T^2(k = 5\,h\;\mathrm{Mpc}^{-1}, z = 4.2)$ to $0.0051\text{--}0.0000$ ($k_{1/2} = 2.01\text{--}2.60\,h\;\mathrm{Mpc}^{-1}$), blindly reproducing $k_{1/2} \propto m_{\rm eff}^{4/9}$.
2. **7-Parameter MCMC 95% CL Upper Bounds:**
   - **Planck 2018 + DESI DR1 BAO:** $L_{\rm grad} < 1.63\;\mathrm{pc}$ ($m_{\rm eff} > 1.96\times 10^{-24}\;\mathrm{eV}$).
   - **+ XQ-100 / eBOSS Lyman-$\alpha$ (Iršič et al. 2017):** $L_{\rm grad} < 1.57\times 10^{-3}\;\mathrm{pc}$ ($m_{\rm eff} > 2.04\times 10^{-21}\;\mathrm{eV}$, $\xi_{\rm Madelung} < 0.94\;\mathrm{pc}$).
   - **+ HIRES / MIKE Lyman-$\alpha$ (Rogers & Peiris 2021):** $L_{\rm grad} < 1.46\times 10^{-4}\;\mathrm{pc}$ ($m_{\rm eff} > 2.18\times 10^{-20}\;\mathrm{eV}$, $\xi_{\rm Madelung} < 0.088\;\mathrm{pc}$).
3. **Adiabatic Sound Speed Also Closed:** Even at $L_{\rm grad} = 0$, $c_{\rm ad}^2 = 10^{-7}$ ($T^2(5) = 0.1465$) and $c_{\rm ad}^2 = 10^{-8}$ ($T^2(5) = 0.6081$) are excluded by Lyman-$\alpha$, requiring a strictly cold linear *Wind* condensate ($L_{\rm grad} \to 0,\; c_{\rm ad}^2 \lesssim 10^{-9}$).
4. **Cosh/Exp Background & Decoupling Verification (`Exp 53`):** With natural un-tuned $Q_0 = H_0/c$ ($\mathcal{Z}_0 = 10^{-5} H_0/c$), $\mathcal{K}(Q) = 2\mathcal{K}_2\mathcal{Z}_0^2[\cosh((Q-Q_0)/\mathcal{Z}_0)-1]$ preserves $\Omega_Q h^2 = 0.1200$ dust ($w_Q \le 10^{-5}$, $\rho_Q a^3 / \Omega_{Q,0} = 1.00021$ at $z=1100$, $\mathcal{K}''(Q)>0$) across all $\mathcal{K}_2 \in [10^{-12}, 1.0]$, while the post-Lyman-$\alpha$ single-operator gap widens to $3.03\times 10^8\text{--}3.03\times 10^9\times$, confirming mandatory decoupling of $x_0 \in \mathcal{F}(X, Q)$ from $L_{\rm grad} = \xi_{\rm cov}/\sqrt{\mathcal{K}_2}$ at constant $\mathcal{K}_2 = 0.0168$.
