# M-01: Stratified Earth–Water–Wind Action & Gravitational Field Laws

- **Linked Theory:** [`T-01`](../theories/T01_gravitational_stratified_vacuum.md)
- **Code Implementation:** [`src/buddhas_void/gravity.py`](../src/buddhas_void/gravity.py)
- **Tests:** [`tests/test_gravity_math.py`](../tests/test_gravity_math.py)

## 1. Covariant Action (Section 3)

$$
S = \int d^4x \sqrt{-g} \left[
\frac{c^4}{16\pi G} R
- \frac{c^4}{16\pi G}\left(K_B F_{\mu\nu}F^{\mu\nu} + \lambda(A_\mu A^\mu + 1)\right)
- \frac{a_{\mathrm{eff}}^2(\Phi)}{8\pi G} \mathcal{F}(X)
+ \frac{c^4}{16\pi G} K_2 (Q - Q_0)^2
- \frac{\xi^2 c^4}{16\pi G}(\nabla_\mu Q)(\nabla^\mu Q)
\right] + S_{\mathrm{matter}}[\tilde{g}_{\mu\nu}, \psi]
$$

- **Disformal physical metric:** $\tilde{g}_{\mu\nu} = e^{-2\varphi/c^2} g_{\mu\nu} - 2\sinh(2\varphi/c^2) A_\mu A_\nu$
- **Tensor speed:** $c_{\mathrm{GW}} = c$
- **Spatial phonon operator:** $X \equiv \frac{q^{\mu\nu}\nabla_\mu\varphi\nabla_\nu\varphi}{a_{\mathrm{eff}}^2(\Phi)}$, $q^{\mu\nu} = g^{\mu\nu} + A^\mu A^\nu$
- **Temporal condensate operator:** $Q \equiv A^\mu \nabla_\mu \varphi$

## 2. Locked Water Sector Law & FLRW Turnaround Gauge (Sections 4.3–4.4, v6.1)

In an expanding FLRW universe, the potential perturbation relative to the homogeneous cosmological background vanishes at the turnaround radius $r_{\mathrm{ta}} \approx 2.0\,R_{200}$:

$$
|\Phi_{\mathrm{bg}}(r)| = \max\!\left(0,\; |\Phi(r)| - |\Phi(r_{\mathrm{ta}})|\right)
$$

$$
a_{\mathrm{eff}}(\Phi_{\mathrm{bg}}) = a_0 \left[ 1 + \left(\frac{|\Phi_{\mathrm{bg}}|}{\Phi_0}\right)^p \right], \qquad
a_0 = 1.20 \times 10^{-10}\,\mathrm{m\,s^{-2}}, \quad
\frac{|\Phi_0|}{c^2} = 1.99 \times 10^{-5}, \quad
p = 1.80
$$

*(Un-truncated v6.0 NFW reference: $|\Phi_0|/c^2 = 2.58 \times 10^{-5}$, $p = 1.777$; superseded by the turnaround gauge which raises full-covariance Bayes factor vs. 4-param Hydro-$\Lambda$CDM from $\ln B = +26.1 \to +44.7$ and resolves the $R_{200}$ weak-lensing excess from $1.54\times \to 1.01\times$.)*

**Asymptotic Limits (Tested Invariants):**
- Shallow galactic / outskirt limit ($r \ge r_{\mathrm{ta}}$ or $|\Phi_{\mathrm{bg}}| \ll |\Phi_0|$): $a_{\mathrm{eff}} \to a_0$.
- Crossover point ($|\Phi_{\mathrm{bg}}| = |\Phi_0|$): $a_{\mathrm{eff}} = 2 a_0$.
- Deep cluster core ($|\Phi_{\mathrm{bg}}| \gg |\Phi_0|$): $a_{\mathrm{eff}} \propto |\Phi_{\mathrm{bg}}|^p$.

## 3. Wind Sector 1D Schrödinger–Poisson & Linear Cosmology Bound (Sections 5.1–5.3, v6.1)

Under the Madelung transform $\Psi(x, t) = \sqrt{\rho_c(x,t)}\exp(i S(x,t)/\nu)$ with $\nu \equiv \xi v_{\mathrm{char}}$:

$$
i \nu \frac{\partial \Psi}{\partial t} = -\frac{\nu^2}{2}\frac{\partial^2 \Psi}{\partial x^2} + \Phi(x,t)\Psi, \qquad
c_{s,\mathrm{Mad}}^2(k, a) = \left(\frac{\xi v_{\mathrm{char}} k}{2 c a}\right)^2
$$

Phase-incoherent two-field density: $\rho_{\mathrm{cond}}(x,t) = |\Psi_{\mathrm{main}}(x,t)|^2 + |\Psi_{\mathrm{bullet}}(x,t)|^2$. The linear CMB/BAO/LSS hard filter (`V-3.1`) tightens the Bullet-only bound ($\xi \le 80\,\mathrm{kpc}$) by $40\times$ to:

$$
\xi \le 2.0\,\mathrm{kpc} \iff \frac{\xi_{\mathrm{cov}}}{\sqrt{K_2}} \le 3.3\,\mathrm{pc}
$$

## 4. UDG Decoupled-EFE Equations (Section 6)

$$
f_{\mathrm{coh}}(\Phi_{\mathrm{ext}}) = \left[1 + \left(\frac{|\Phi_{\mathrm{ext}}|}{\Phi_0}\right)^p\right]^{-1} = \frac{a_0}{a_{\mathrm{eff}}(\Phi_{\mathrm{ext}})}
$$

$$
g_{\mathrm{Void}} = g_{\mathrm{int}} \cdot \nu\!\left(\frac{\sqrt{g_{\mathrm{int}}^2 + (f_{\mathrm{coh}} g_{\mathrm{ext}})^2}}{a_{\mathrm{eff}}(\Phi_{\mathrm{ext}})}\right), \qquad
\nu(y) = \left[1 - e^{-\sqrt{y}}\right]^{-1}, \qquad
\sigma_{\mathrm{Void}} = \sqrt{\frac{g_{\mathrm{Void}} R_e}{3}}
$$
