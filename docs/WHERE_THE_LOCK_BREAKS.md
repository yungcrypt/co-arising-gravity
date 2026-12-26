# Where the Lock Breaks: Honest Tensions, Gauge Sensitivities, and Open Gaps

*Companion audit script:* `repro_tables.py` (pure Python 3 stdlib; runs in ~3 seconds and prints per-bin CLASH tables, $r_{\rm cut}/R_{200}$ sweeps, $\rho \in [0, 0.85]$ covariance sweeps, 17-cluster LOCO jackknife, and consistent REXCESS bookkeeping).

Rather than hiding edge cases behind headline $\chi^2$ totals, this note documents every regime where the locked Co-Arising gravitational vacuum model strains, depends on astrophysical boundary conditions, or remains open to falsification.

---

## 1. Turnaround Gauge ($r_{\rm ta} = 2.0\,R_{200}$) Is a Boundary Condition, Not Derived From Eq. (1)

- **What Eq. (1) dictates:** The covariant temporal condensate shift $\delta Q(r) = Q(r) - Q_0$ is measured relative to the **cosmological FLRW background** $Q_0$, not spatial infinity of an isolated NFW halo in flat Minkowski space (whose logarithmic potential never vanishes cleanly).
- **What is an astrophysical boundary condition:** Setting the zero-velocity turnaround radius to $r_{\rm ta} = 2.0\,R_{200c}$ is imported from spherical-collapse cosmology (Bertschinger 1985; Busha et al. 2005), not derived analytically from Eq. (1).
- **Sensitivity check (`repro_tables.py` Section 2):** Sweeping $r_{\rm cut}/R_{200} \in \{1.2, 1.5, 1.75, 2.0, 2.5, 3.0, \infty\}$ (refitting on the 161-point catalog and evaluating 0-parameter CLASH lensing) shows a **broad flat plateau across $r_{\rm cut} \in [1.5, 3.0]\,R_{200}$** ($\chi^2_{\rm CLASH}(13) = 16.04\text{--}17.92$; $M/M_{\rm NFW}(R_{200}) = 0.88\text{--}1.00$), whereas only the unphysical isolated boundary $r_{\rm cut} = \infty$ fails ($\chi^2 = 48.15$ even after refitting $p=2.60$, or $266.83$ at the old $p=1.78$ lock). Thus $2.0\,R_{200}$ is not a fine-tuned point, though an *ab initio* N-body/hydrodynamical turnaround calibration in AeST gravity remains open.
- **Outer-gas splashback sensitivity:** The **headline zero-parameter CLASH result** is the **raw un-steepened** curve ($\chi^2(13) = 16.91$ for $p=1.80$, $17.70$ for strict $p=2.00$; $\Sigma_{4.86} = 5.40$ vs. observed $3.75 \pm 2.14\times 10^{13}\,h\,M_\odot\,\mathrm{Mpc}^{-2}$). The splashback-steepened curve ($\chi^2 = 14.05$, $\Sigma_{4.86} = 3.80$) is strictly an **outer-baryon profile sensitivity check**, not part of the gravity lock.

---

## 2. Canonical $p = 2.00$ ($k = 1$) vs. Empirical $p = 1.80$ ($k = 2$) & Self-Consistency Gap

Evaluating the **exact** cluster-by-cluster `m_over.tex` FLRW turnaround potential on the 161-point block covariance corrects an earlier analytical approximation (`x_0 = 2.88e-5` in `Exp 25`) to the true canonical $p = 2.00$ ($k = 1$) lock **$x_0 = 2.29\times 10^{-5}$**, allowing consistent side-by-side reporting across all three tables:

| Dataset (0 Free Params Externally) | Strict Canonical $p = 2.00$ ($k=1$, $x_0 = 2.29\times 10^{-5}$) | Empirical $p = 1.80$ ($k=2$, $x_0 = 1.99\times 10^{-5}$) | Where $p = 2.00$ Strains |
| :--- | :---: | :---: | :--- |
| 161-pt Master ($\rho=0.70, \sigma_{\rm sys}=0.05$) | $\chi^2_{\rm red}=0.864$, **$\ln B = +45.34$** | $\chi^2_{\rm red}=0.854$, $\ln B = +44.67$ | Beats $k=2$ via Occam's razor! |
| 161-pt Master ($\rho=0.00$ diagonal, $\sigma_{\rm sys}=0.05$) | $\chi^2_{\rm red}=0.867$, $\ln B = +26.51$ | $\chi^2_{\rm red}=0.844$, $\ln B = +27.19$ | Decisive even with zero block correlation |
| CLASH 13-bin Raw Un-steepened | **$\chi^2(13) = 17.70$** (`0.0976 dex`), $M/M_{\rm NFW} = 0.876$ | **$\chi^2(13) = 16.91$** (`0.0928 dex`), $M/M_{\rm NFW} = 0.937$ | Runs $\sim 6\%$ lower at $R_{200}$ |
| CLASH 13-bin Self-Consistent Iterative $\Phi$ (at $2 R_{200}$) | $\chi^2(13) = 43.54$ (`0.1117 dex`), $M/M_{\rm NFW} = 0.838$ | $\chi^2(13) = 25.70$ (`0.0987 dex`), $M/M_{\rm NFW} = 0.908$ | **Noticeable self-consistency gap!** |
| CLASH 13-bin 100% NFW-Free Dynamical $r_{\rm ta}^{\rm dyn}$ ($\Delta_{\rm ta}=50$) | — | $\chi^2(13) = 50.59$ ($r_{\rm ta}^{\rm dyn} = 1.80\,R_{200c}$) | Core drops $\sim 12\%$ without NFW $\Phi$ |
| REXCESS 31 Blind X-ray ($R_{500}$) | `0.1004 dex`, Bias `+0.0968`, $\chi^2_{\rm red} = 1.58$ | `0.0823 dex`, Bias `+0.0767`, $\chi^2_{\rm red} = 1.06$ | Larger systematic offset (see §3 below) |

**Key honest takeaway on NFW scaffolding:**
- Removing the NFW potential scaffold and iterating $\Phi_{\rm sc}(r) = \int_r^{r_{\rm ta}} g_{\rm obs}\,dr'$ from baryons alone shifts CLASH $\chi^2(13)$ from `16.91` to `25.70` ($p=1.80$) and `17.70` to `43.54` ($p=2.00$).
- Replacing NFW $2.0\,R_{200c}$ with a purely baryon-derived dynamical density threshold $\bar{\rho}_{\rm eff}(r_{\rm ta}^{\rm dyn}) = 50\,\rho_c(z)$ yields $r_{\rm ta}^{\rm dyn} = 3.76\;\mathrm{Mpc}$ ($1.80\,R_{200c}$) and $\chi^2(13) = 50.59$ (down from $451$ MOND / $267$ un-truncated, but clearly weaker in the inner 5 bins); using an NFW-like $\Delta_{\rm ta} = 18\,\rho_c$ pushes $r_{\rm ta}^{\rm dyn}$ to $6.79\;\mathrm{Mpc}$ ($3.25\,R_{200c}$) because deep-MOND $\bar{\rho}_{\rm eff} \propto r^{-2}$ declines slower than NFW $r^{-3}$, failing at $\chi^2 = 264.6$.
- In addition, turning on a large cosmological background EFE ($g_{\rm ext} = 0.05\,a_0$) breaks CLASH outskirts ($\chi^2(\mathrm{Out4}) = 18.40$), and adding a full CDM 2-halo term double-counts outer mass ($\chi^2(\mathrm{Out4}) = 19.07$).

### 2.1 Self-Consistent $p = 2$ Feedback Bifurcation & Bounded `[2/2]` Saturation (`Exp 33`)

Calibrating $(x_0, p)$ **100% self-consistently** on the 161-point catalog (solving $\Phi_{\rm sc}(r) = \int_r^{r_{\rm cut}} g_{\rm obs}\,dr'$ from baryons alone on every X-COP and CLASH cluster, zero NFW $\Phi$) exposed an exact physical instability of unbounded $a_{\rm eff}(x) = a_0[1+(x/x_0)^p]$:
- In deep cluster cores, $g_{\rm obs} \approx \sqrt{g_{\rm bar}\,a_{\rm eff}} \propto \Phi_{\rm sc}^{p/2} \implies d\Phi_{\rm sc}/dr \propto -\Phi_{\rm sc}^{p/2}$.
- **$p = 2$ is the critical bifurcation exponent** (exponential amplification $\Phi_{\rm sc} \propto \exp(+\tau_{\rm sc})$, and finite-radius singularity for $p > 2$), forcing unbounded self-consistent $p = 2$ up to $x_0 = 2.43\times 10^{-5}$ to avoid blowing up ultra-massive $2.2\times 10^{15}\,M_\odot$ cores—starving the CLASH 16-cluster stack ($\chi^2(13) = 69.18$).
- **Resolution — Bounded `[2/2]` Co-Arising Ceiling ($k=2$):** Replacing unbounded growth with $a_{\rm eff}(x) = a_0[1+(x/x_0)^2]/[1+(x/x_0)^2/\kappa]$ ($\kappa \approx 45$, i.e. $a_{\max} = 45\,a_0$, same parameter count $k=2$, matching Zhao & Famaey's EMOND saturation) cures the core runaway immediately, snapping $x_0$ back to $2.00\times 10^{-5}$ ($\chi^2_{\rm red} = 1.026$, $\ln B = +32.36 / +17.55$ at $\rho = 0.70 / 0.00$), cutting 100% self-consistent blind CLASH $\chi^2(13)$ by $>2.2\times$ (`69.18 -> 30.67`, `0.1024 dex` RMS—tighter than 2-param NFW `0.1228`), and improving blind REXCESS to `0.0882 dex` ($\chi^2_{\rm red} = 1.22$).

### 2.2 Exact Baryon-Only Spherical Collapse Derivation of $r_{\rm coll}$ vs. $r_{\rm ta}$ (`Exp 33`)

Integrating $\ddot{r} = -g_{\rm eff}(r) + H_0^2\Omega_\Lambda r$ strictly from enclosed baryons $M_{\rm bar}(r)$ and $H(z)$ (zero NFW $R_{200c}$!) yields:
- **First-collapse / splashback shell ($t_{\rm ta} = t_{\rm age}/2$):** $r_{\rm coll}^{\rm MOND} = 6.83\;\mathrm{Mpc} = 3.26\,R_{200c}$ on CLASH (within 6% of exact $\Lambda$CDM spherical collapse $6.41\;\mathrm{Mpc} = 3.06\,R_{200c}$) and median $4.13\,R_{200c}$ on X-COP. Calibrating 100% self-consistently on $r_{\rm coll}^{\rm MOND}$ preserves $\ln B = +15.8\text{--}+17.9$, hits $M/M_{\rm NFW}(R_{200}) = 0.972$, and gives blind SC CLASH $\chi^2(13) = 64.86$ (`0.1166 dex`, vs. $451$ MOND / $267$ un-truncated).
- **Current isolated turnaround shell ($t_{\rm ta} = t_{\rm age}$):** $r_{\rm ta}^{\rm MOND} = 13.77\;\mathrm{Mpc} = 6.58\,R_{200c}$ on CLASH ($8.36\,R_{200c}$ on X-COP). Integrating an isolated 1-halo MOND potential out to $14\;\mathrm{Mpc}$ **fails** ($\ln B = -2.58$, CLASH $\chi^2 = 94\text{--}101$) because $14\;\mathrm{Mpc}$ exceeds the mean inter-cluster spacing in the cosmic web—confirming that 1-halo potential truncation physically tracks the $\sim 2\text{--}3\,R_{200}$ splashback/cosmic-web decoupling scale.

---

## 3. True Eckert+19 X-COP $f_{\rm gas}$, Non-Thermal Pressure & the REXCESS $r = -0.897$ Diagnostic (`Exp 34`)

Auditing the 161-point calibration with exact cluster-by-cluster measured gas fractions and non-thermal pressure corrections from **Eckert et al. (2019, A&A 621, A40, `arXiv:1805.00034` Table 2)** (median $f_{\rm gas,500}^{\rm HSE} = 0.1400$, true $f_{\rm gas,500} = 0.1348$, median $M_{\rm tot}/M_{\rm HSE} = 1.051$, A2319 $= 1.56\times$) resolves the REXCESS bias into two clean physical components:

1. **X-COP calibration upgrade:** Replacing universal Vikhlinin gas (`0.1504`) with true measured cluster-by-cluster Eckert+19 $f_{\rm gas}$ (`0.1400`) shifts strict canonical $p = 2.00$ to $x_0 = 2.19\times 10^{-5}$ and improves every metric simultaneously: 161-pt $\chi^2_{\rm red} = 0.856$, blind raw un-steepened CLASH drops `17.69 -> 14.19` (`0.0949 dex`), self-consistent CLASH drops 37% (`43.49 -> 27.50`), and mass-matched REXCESS ($M_{500} \ge 3\times 10^{14}\,M_\odot$, $N=14$) reaches $\chi^2_{\rm red} = 1.01$ (`0.0805 dex`). Adding Eckert+19 non-thermal pressure $M_{\rm tot}$ lowers 161-pt $\chi^2_{\rm red}$ to `0.804` ($k=2$) / `0.837` ($p=2$), boosts pure-diagonal ($\rho = 0.00$) evidence to $\ln B = +37.79 / +36.25$, and brings blind REXCESS to `0.0684 dex` ($\chi^2_{\rm red} = 0.73$; `0.0492 dex` / $\chi^2_{\rm red} = 0.38$ on $M \ge 3\times 10^{14}$).
2. **Smoking gun for low-mass REXCESS ($M_{500} < 3\times 10^{14}\,M_\odot$, $N=17$):** Across all 31 REXCESS clusters, the residual correlates strongly with gas fraction at **$r(\text{residual},\,\log_{10} f_{\rm gas}) = -0.897$** ($r^2 = 80.5\%$ of variance!). In low-mass AGN-depleted systems where $f_{\rm gas}$ drops to `0.06–0.10`, observed $M_{500}$ stays tighter than $f_{\rm gas}^{1/2}$—either pointing to unaccounted warm/cool baryons (WHIM/ICL/$f_*$) or genuine baryon–potential decoupling by AGN gas ejection on $R_{500}$ scales.

---

## 4. Block-Covariance Sensitivity ($\rho \in [0.00, 0.85]$) & LOCO Jackknife

- **Does $\rho = 0.70$ manufacture the Bayesian evidence?** No: sweeping $\rho \in \{0.00, 0.30, 0.50, 0.70, 0.85\}$ at $\sigma_{\rm sys} = 0.05\;\mathrm{dex}$ yields $\ln B(\text{Void vs. 4-param Hydro-}\Lambda\text{CDM}) = +27.19, +29.38, +33.97, +44.67, +70.91$ ($k=2$) and $+26.51, +29.42, +34.33, +45.34, +71.66$ (strict $p=2, k=1$). The preference is already $>26$ log-units at **zero** intra-cluster correlation ($\rho = 0.00$), though we explicitly flag that very high $\rho \ge 0.85$ amplifies $\ln B$ because equicorrelated blocks penalize Hydro-$\Lambda$CDM's radial slope mismatch more strongly.
- **17-Cluster Leave-One-Cluster-Out (LOCO) Jackknife:** $x_0 = (1.86 \pm 0.03)\times 10^{-5}$, $p = 1.744 \pm 0.032$, $\chi^2_{\rm red} = 0.852 \pm 0.024$ — no single cluster drives the calibration.
- **Additional live falsification fronts:** Single-operator $(\xi_{\rm cov}, \mathcal{K}_2)$ unification is ruled out by $10^6\times$ (requiring decoupling $x_0 \in \mathcal{F}(X, Q)$ from $L_{\rm grad} \le 0.35\;\mathrm{pc}$; see `docs/boltzmann_eoms.md`); Virgo GC-UDG `NGVSUDG-11 / VLSB-B` remains a $+3.9\sigma$ tension pending stellar $\sigma_*$ spectroscopy; and Table V uses fixed-parameter diagonal binned Planck $\chi^2_{\rm diag}$ pending full `plik` off-diagonal MCMC + Lyman-$\alpha$ bounds.


---

## 5. C3PO Solar-Neighborhood Wide Binaries & Interpolating-Function Pinch (`Exp 54`)

Auditing 11 interpolating functions $\mathcal{F}(X) / \nu(y)$ simultaneously on 83 SPARC spirals, the 161-pt master catalog, 31 blind REXCESS clusters, 13-bin blind CLASH lensing, and Solar-neighborhood wide binaries ($x_{\rm MW} = 3\times 10^{-7}$, Milky Way EFE $g_{\rm ext} = 1.78\,a_0$, $s = 10\;\mathrm{kAU}$, C3PO `arXiv:2512.19652`) at strict canonical $p = 2.0$:
- **McGaugh RAR (`Exp n=1.0`):** Best SPARC (`0.1160 dex`), CLASH raw `15.92`, **fails C3PO** (`+11.81%` QUMOND boost, `2.50–3.10 sigma`).
- **Super-Sharp (`Exp n>=2.0` / Std MOND `Alg a=2`):** Crushes C3PO (`<0.40–0.73 sigma`), slightly degrades SPARC (`0.1303–0.1401 dex`).
- **Unique Sweet Spot (`Exp n=1.5`, $\nu_{1.5}(y) = [1 - e^{-y^{3/4}}]^{-2/3}$, $x_0 = 2.124\times 10^{-5}$):** **Passes all four gates simultaneously** — SPARC `0.1239 dex`, 161-pt $\chi^2_{\rm red} = 0.947$, blind REXCESS `0.1183 dex`, blind raw CLASH $\chi^2(13) = 15.41$, and C3PO wide binaries `+4.52%` (`0.96–1.19 sigma < 2 sigma`).
