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

---

## 3. Why the Turnaround Gauge Makes REXCESS Bias Worse (`+0.0767` to `+0.0968 dex`)

Under the un-truncated potential, REXCESS gave near-zero bias (`-0.0150` to `+0.0105 dex`, $\chi^2_{\rm red} = 0.55\text{--}0.56$), whereas switching to the turnaround gauge shifts REXCESS bias to **`+0.0767 dex`** ($p=1.80$, $\chi^2_{\rm red}=1.06$) and **`+0.0968 dex`** ($p=2.00$, $\chi^2_{\rm red}=1.58$).

**Quantitative diagnosis (`repro_tables.py` Section 4):**
- REXCESS clusters (Pratt et al. 2009, $M_{500}$ from $Y_X$ hydrostatic scaling) have median $f_{\rm gas}(R_{500}) = 0.1112$, whereas our X-COP Vikhlinin-modeled calibration sample has median $f_{\rm gas}(R_{500}) = 0.1504$.
- In the deep-MOND regime ($g_{\rm obs} \propto \sqrt{g_{\rm bar}\,a_{\rm eff}}$), a lower gas fraction shifts $\log_{10} g_{\rm obs}$ downward by:
  $$\Delta\log_{10} g_{\rm obs} \approx \frac{1}{2}\log_{10}\!\left(\frac{0.1504}{0.1112}\right) = +0.0656\;\mathrm{dex}.$$
- Under the un-truncated potential, the unphysical outer potential excess (the exact excess killed by CLASH weak lensing at $\chi^2 = 266.8$) happened to **fortuitously cancel** REXCESS's lower $f_{\rm gas}$ normalization. Once the turnaround gauge removes that excess, the true $+0.066\;\mathrm{dex}$ gas-fraction offset between X-COP and REXCESS surfaces directly. Harmonizing X-COP vs. REXCESS $f_{\rm gas}$ calibration (and hydrostatic bias $1-b$) is therefore a clear open test.

---

## 4. Block-Covariance Sensitivity ($\rho \in [0.00, 0.85]$) & LOCO Jackknife

- **Does $\rho = 0.70$ manufacture the Bayesian evidence?** No: sweeping $\rho \in \{0.00, 0.30, 0.50, 0.70, 0.85\}$ at $\sigma_{\rm sys} = 0.05\;\mathrm{dex}$ yields $\ln B(\text{Void vs. 4-param Hydro-}\Lambda\text{CDM}) = +27.19, +29.38, +33.97, +44.67, +70.91$ ($k=2$) and $+26.51, +29.42, +34.33, +45.34, +71.66$ (strict $p=2, k=1$). The preference is already $>26$ log-units at **zero** intra-cluster correlation ($\rho = 0.00$), though we explicitly flag that very high $\rho \ge 0.85$ amplifies $\ln B$ because equicorrelated blocks penalize Hydro-$\Lambda$CDM's radial slope mismatch more strongly.
- **17-Cluster Leave-One-Cluster-Out (LOCO) Jackknife:** $x_0 = (1.86 \pm 0.03)\times 10^{-5}$, $p = 1.744 \pm 0.032$, $\chi^2_{\rm red} = 0.852 \pm 0.024$ — no single cluster drives the calibration.
- **Additional live falsification fronts:** Single-operator $(\xi_{\rm cov}, \mathcal{K}_2)$ unification is ruled out by $10^6\times$ (requiring decoupling $x_0 \in \mathcal{F}(X, Q)$ from $L_{\rm grad} \le 0.35\;\mathrm{pc}$; see `docs/boltzmann_eoms.md`); Virgo GC-UDG `NGVSUDG-11 / VLSB-B` remains a $+3.9\sigma$ tension pending stellar $\sigma_*$ spectroscopy; and Table V uses fixed-parameter diagonal binned Planck $\chi^2_{\rm diag}$ pending full `plik` off-diagonal MCMC + Lyman-$\alpha$ bounds.
