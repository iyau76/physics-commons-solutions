# Complete Analytical Resolution of Physics Commons Problem PC-7045

**Problem:** Analytic large-$Z$ coefficients of the beyond-LDA exchange residual in neutral atoms (`PC-7045`).  
**Claim:** Full solution (leading logarithmic coefficient $\Delta B_X = \frac{17}{108\pi^2}$, obtained concurrently with J. Qiu, Dec 15 & 17, 2026 and proved independently in `papers/neutral.pdf`; plus the new analytical linear coefficient $\Delta C_X = \frac{C_*}{\pi^2}$ with `Arb`-enclosed core constant $C_S$ and high-resolution classical travel-time sampling range $0.129049\text{--}0.129304\ \mathrm{Ha}$, uniform $o(Z)$ remainder proving cancellation of $O(Z^{4/3})$ and $O(Z)$ shell oscillations across all integer $Z \to \infty$, and full spherical Hartree–Fock test along the closed-shell noble-gas sequence).  
**Author:** Zekai Wen (Department of Physics, Tsinghua University; ORCID [`0009-0005-7698-3685`](https://orcid.org/0009-0005-7698-3685)), with AI-assisted derivation and verification via OpenAI Codex (`gpt-6.3-astra`).

---

## 1. Executive Summary and Historical Context

Posed in Burke, Cancio, Gould, and Pittalis (*J. Chem. Phys.* **145**, 054112 (2016)) and highlighted as Question 3 of Crisostomo et al. (*Lett. Math. Phys.* **113**, 42 (2023)), `PC-7045` asks for the first two smooth asymptotic terms of the beyond-LDA Kohn–Sham exchange residual of a nonrelativistic neutral Coulomb atom ($N = Z$ electrons, nuclear charge $+Ze$, Hartree atomic units),
$$\Delta E_X(Z) := E_X[n_Z] - E_X^{\mathrm{LDA}}[n_Z] = -\Delta B_X\,Z\ln Z - \Delta C_X\,Z + o(Z) \qquad (Z \to \infty),$$
tested along a closed-shell sequence (such as the noble gases) together with an identification of any $O(Z)$ shell dependence.

### Main Result (`Theorem 1` of [`../papers/transfer.pdf`](../papers/transfer.pdf), `Theorem 1` of [`../papers/finite.pdf`](../papers/finite.pdf), `Theorem 1` of [`../papers/scott.pdf`](../papers/scott.pdf))

On the rotationally and spin-averaged exact interacting ground-state density $n_Z$ ($n_\uparrow = n_\downarrow = \frac{1}{2}n_Z$), for **every integer $Z \to \infty$** without charge averaging or subsequence restriction:
$$\boxed{\Delta E_X(Z) = E_X[n_Z] - E_X^{\mathrm{LDA}}[n_Z] = -\frac{17}{108\pi^2}\,Z\ln Z - \frac{C_*}{\pi^2}\,Z + o(Z),}$$
where:
1. **Exact logarithmic coefficient:**
   $$\Delta B_X = \frac{17}{108\pi^2} \approx 0.0159487048325902,$$
   strictly smaller than both the unscreened Bohr-atom value $\Delta B_o = \frac{1}{3\pi^2} = \frac{36}{108\pi^2}$ (`PC-11182`) and the empirical conjecture $\Delta B_X^{\mathrm{conj}} = \frac{1}{4\pi^2} = \frac{27}{108\pi^2}$ of Argaman et al. (*Phys. Rev. Lett.* **129**, 153001 (2022)).
2. **Exact analytical formula and high-resolution sampling range for the linear $O(Z)$ coefficient $\Delta C_X = C_*/\pi^2$ (new addition beyond Qiu):**
   $$C_* = C_S + \int_0^\infty \left[r^2 \mathfrak{x}(r) - \frac{7}{24r}\,\mathbf{1}_{r < 1}\right] dr \approx 1.2737 \qquad \Longrightarrow \qquad \Delta C_X = \frac{C_*}{\pi^2} \approx 0.12906\ \mathrm{Ha}$$
   *(finest two-grid mesh `off6` at $\delta = 0.003$: $C_* = 1.273734$, $\Delta C_X = 0.129056\ \mathrm{Ha}$. Across all 15 high-resolution two-grid mesh/shift/cutoff samples `off4..off6` with $\delta \in [10^{-4}, 10^{-2}]$, $C_* \in [1.273666, 1.276174]$ and $\Delta C_X \in [0.129049, 0.129304]\ \mathrm{Ha}$; this is a high-resolution numerical sampling range, **not** a rigorous error bound, whereas $C_S$ below carries a rigorous outward-rounded 192-bit `Arb` enclosure; including the coarser single-grid `off3` widens $C_*$ to $[1.270004, 1.276174]$)*.
   Here $C_S$ is the universal infinite-shell hydrogenic Scott core exchange constant, enclosed without fitting by outward-rounded `Arb` ball arithmetic (`../papers/scott.pdf`, `../code/core_cert.py`, `../results/core_bounds.json`) to
   $$C_S \in \big[0.0432013401546200056 \pm 4.30\times 10^{-20}\big],$$
   and $\mathfrak{x}(r)$ is the convergent zero-energy classical Fermi-surface travel-time finite-part density in the neutral Thomas–Fermi potential $V_{\mathrm{TF}}(r)$ (`Eqs. (1.3)–(1.4)` of [`../papers/finite.pdf`](../papers/finite.pdf), defined explicitly in Section 3.3 below).
3. **Absence of $O(Z^{4/3})$ and $O(Z)$ shell oscillations:**
   Because the remainder in Theorem 1 of [`../papers/transfer.pdf`](../papers/transfer.pdf) is $o(Z)$ uniformly over **all** integers $Z \to \infty$, neither $O(Z^{4/3})$ nor $O(Z)$ shell oscillations survive in the same-density difference $E_X[n_Z] - E_X^{\mathrm{LDA}}[n_Z]$. In particular, the closed-shell noble-gas column ($\mathrm{He}, \mathrm{Ne}, \mathrm{Ar}, \mathrm{Kr}, \mathrm{Xe}, \mathrm{Rn}, \mathrm{Og}, \dots$) has the **exact same** linear constant $\Delta C_X = C_*/\pi^2$ as open-shell sequences.

![Master synthesis of PC-7045 spatial probe decomposition, closed-shell noble-gas trajectory, and convergence to C_*]( ../figures/pc7045_overview.png )

---

## 2. Resolving Two Long-Standing Mysteries

### 2.1 Why Screening Drops $\Delta B_X$ from $\frac{1}{3\pi^2}$ (Bohr) to $\frac{17}{108\pi^2}$ Instead of $\frac{1}{4\pi^2}$

In units of $\frac{1}{3\pi^2}$ (writing $b := 3\pi^2 \Delta B_X$, so that $-\frac{\pi^2\Delta E_X(Z)}{Z} = b\ln(Z^{1/3}) + C_* + o(1)$ with $h = Z^{-1/3}$), the noninteracting closed-shell Bohr atom has $b_{\mathrm{Bohr}} = 1$. Turning on electron–electron repulsion changes three physical regions simultaneously (`../papers/screen.pdf`, `../papers/profile.pdf`, and `PC-6495`):
- **Kepler closed-orbit return ($+\frac{4}{9} \to 0$):** In the bare $-Z/r$ potential, every bound classical trajectory is a closed Kepler ellipse returning periodically to its launch point $\mathbf{x}$, contributing $+\frac{4}{9}$. In the neutral Thomas–Fermi potential $V_{\mathrm{TF}}(r)$, $r V_{\mathrm{TF}}(r)$ is strictly concave; apsidal precession prevents periodic self-return outside a measure-zero ray set (Fefferman & Seco, 1993; `../papers/finite.pdf` Lemma 2), eliminating $+\frac{4}{9}$.
- **Outer Airy turning sphere ($-\frac{1}{36} \to 0$):** Both the Bohr atom and positive ions ($N/Z \to x < 1$) terminate at a finite classical turning sphere where the planar Airy edge gas subtracts $-\frac{1 - x}{36}$. At neutrality $x = 1$, $V_{\mathrm{TF}}(r) \sim -3^4 2^{-3}\pi^2 r^{-4}$ extends to $r = \infty$ with no finite turning surface, so the outer boundary term vanishes.
- **Unscreened nuclear core plus screened Thomas–Fermi bulk ($+\frac{7}{12} - \frac{1}{9} = \frac{17}{36}$):** In the Slater single-electron exchange-hole localization (`../papers/profile.pdf`), the limiting spatial distribution of the logarithmic slope on the Thomas–Fermi scale is
  $$\mu_{\mathrm{Slater}} = +\frac{7}{12}\,\delta_0 - \frac{1}{9}\,\rho_{\mathrm{TF}}(x)\,d^3x \qquad \Big(\text{total mass } \frac{7}{12} - \frac{1}{9}\int \rho_{\mathrm{TF}}\,d^3x = \frac{7}{12} - \frac{1}{9} = \frac{17}{36}\Big).$$
  *(In the Cartesian pair-midpoint Wigner localization, a radial boundary flux shifts the regional shares by $\pm\frac{1}{6}$ to $+\frac{3}{4}\delta_0 - \frac{5}{18}\rho_{\mathrm{TF}}\,d^3x$, whose total integral is identically $\frac{3}{4} - \frac{5}{18} = \frac{17}{36}$.)* Dividing by $3\pi^2$ gives $\Delta B_X = \frac{17}{108\pi^2}$.

### 2.2 Why Noble-Gas Regressions on $Z \le 118$ Appeared to Give $\frac{1}{4\pi^2}$

Panel **b** of the overview figure above and `Stage 4` of [`../verify.py`](../verify.py) reveal quantitatively why numerical fits restricted to periodic-table noble gases ($Z \le 118$) suggested $\Delta B_X \approx \frac{1}{4\pi^2}$ ($b \approx \frac{3}{4} = 0.75$):
- Across the periodic-table noble-gas sequence from $\mathrm{Ar}$ ($Z = 18$, $\ln(Z^{1/3}) = 0.9635$) to $\mathrm{Og}$ ($Z = 118$, $\ln(Z^{1/3}) = 1.5902$), the logarithmic abscissa spans only $\Delta\ln(Z^{1/3}) = 0.6267$ (and $0.8227$ from $\mathrm{Ne}$ to $\mathrm{Og}$).
- Over that low-$Z$ interval, the true logarithm-subtracted residual $\mathcal{D}_h - \frac{17}{36}\ln(Z^{1/3})$ is still climbing monotonically toward its asymptotic limit $C_* \approx 1.273734$ — rising from $0.6984$ at $\mathrm{Ne}$ and $0.8181$ at $\mathrm{Ar}$ to $0.8703$ at $\mathrm{Kr}$, $0.9314$ at $\mathrm{Xe}$, $0.9657$ at $\mathrm{Rn}$, and $1.0000$ at $\mathrm{Og}$ (`../results/noble_closed_shells.csv`).
- Fitting a straight line $\mathcal{D}_h \approx b_{\mathrm{fit}}\ln(Z^{1/3}) + c_{\mathrm{fit}}$ across $\mathrm{Ar}\text{--}\mathrm{Og}$ ($18 \le Z \le 118$) absorbs that sub-asymptotic climb directly into the slope, producing an apparent slope **$b_{\mathrm{fit}} = 0.7675 \approx \frac{3}{4}$** (and $0.8210$ across $\mathrm{Ne}\text{--}\mathrm{Og}$)!
- Once the calculation continues through higher closed-shell noble gases ($Z = 168, 218, 290, 362, 460$), full spherical Hartree–Fock up to $Z = 1{,}404{,}928$, self-consistent rHF up to $Z = 4{,}096{,}000$, and neutral TF spectral projections up to $Z = 191{,}102{,}774$, $\mathcal{D}_h - \frac{17}{36}\ln(Z^{1/3})$ flattens onto the parameter-free classical constant $C_* \approx 1.273734$ (`1.2723` at $Z = 1.91\times 10^8$), whereas $\mathcal{D}_h - \frac{3}{4}\ln(Z^{1/3})$ plunges linearly downward with slope $-\frac{5}{18}$ (dotted crimson curve in Panel **b**).

---

## 3. Cross-Paper Proof Architecture, Theorem Dependency Index, and Walkthrough

The **478-page** proof package in [`../papers/`](../papers/) contains **all 27 PDFs** and full LaTeX sources in **100% transitive bibliography closure** (`verify.py` Stage 1 programmatically asserts 0 unshipped local `.pdf` citations across every `.tex` file in `papers/`).

### 3.1 Unified Notation, Scaling, and Gauge Table

| Physical / Semiclassical Object | Paper Symbol | Exact Relation to `PC-7045` Physical Units (Hartree) |
|---|---|---|
| Semiclassical parameter & logarithm | $h$, $k = 1/h$, $L$ | $h = Z^{-1/3}$, $k = Z^{1/3}$, $L = 1 + \ln(1/h) = 1 + \frac{1}{3}\ln Z$ |
| Interacting neutral ground density | $n_Z(\mathbf{r})$ | Rotationally and spin-averaged exact $Z$-electron ground density ($n_\uparrow = n_\downarrow = \frac{1}{2}n_Z$) |
| Exact Kohn–Sham exchange & LDA | $E_x[n_Z]$, $E_x^{\mathrm{LDA}}[n_Z]$ | $E_x[n] = \partial_{\lambda,+}F_\lambda[n]\big|_{\lambda=0} - J(n)$, $E_x^{\mathrm{LDA}}[n] = -\frac{3}{4}(3/\pi)^{1/3}\int n^{4/3} = -J_x(n)$ |
| Normalized residual (`finite.pdf`, `transfer.pdf`) | $\mathcal{D}_h$ | $\mathcal{D}_h = -\frac{\pi^2}{Z}\big(E_x - E_x^{\mathrm{LDA}}\big) = \frac{17}{36}\ln(1/h) + C_* + o(1)$ |
| `PC-7045` coefficients | $\Delta B_X$, $\Delta C_X$ | $\Delta B_X = \frac{17/36}{3\pi^2} = \frac{17}{108\pi^2}$, $\Delta C_X = \frac{C_*}{\pi^2}$ (sampling range `0.129049–0.129304 Ha`, not a rigorous bound) |
| Scott core radial densities (`scott.pdf`) | $X_1(s)$, $X_{\mathrm{av}}(s)$, $L(s)$ | Scaled at $s = Zr$: $L(s) = s^2(3\pi G(s))^{4/3}$, $X_1(s) - L(s) = \frac{7}{24s} + O(s^{-1-\delta/2})$ |
| Core gauge conversion (`scott.pdf`, `finite.pdf`) | $C_S$, $n_D$, $H_*$ | $C_S = n_D + H_* + \frac{\ln(4\sqrt{2}) + \gamma_E - 3/2}{6} = 0.0432013401546200056 \pm 4.3\times 10^{-20}$ |

### 3.2 Theorem-by-Theorem Proof Dependency Index

Crucially, the **main exchange theorem** (`transfer.pdf` Theorem 1 $\Delta E_X(Z) = -\frac{17}{108\pi^2}Z\ln Z - \frac{C_*}{\pi^2}Z + o(Z)$) forms a closed acyclic proof graph that **does not invoke `constant.pdf`, `relax.pdf`, or `phase.pdf`** (`verify.py` Stage 1 verifies this programmatically). Those three drafts enter solely via the auxiliary companion papers `scalar.pdf` and `minimum.pdf`, and are now bundled with full TeX sources and zero-warning PDFs so that **every** citation across all 27 files is self-contained:

| Target Theorem / Result | Source File & Label | Direct Companion Inputs (all shipped in `papers/`) |
|---|---|---|
| **Main $O(Z)$ interacting exchange theorem & $o(Z)$ shell cancellation** | `transfer.pdf` Theorem 1 (`physical`), Prop. 2 (`trans`), Lemmas 3–5 (`potential`, `Scott`, `bump`) | `finite.pdf` (Thm 1), `hartree.pdf` (Thm 1, Lemmas 2–8), `order.pdf` (Thm 1), `shell.pdf` (Thms 1 & 5), `weight.pdf` (Thm 1), `frontier.pdf` (Thm 1), `bridge.pdf` (Thm 1), `logcorr.pdf` |
| **Classical Fermi-surface travel-time formula for $C_*$** | `finite.pdf` Theorem 1 (`result`), Lemma 2 (`return`) | `scott.pdf` (Thms 1 & 4, Prop. 6), `screen.pdf` (Thms 1 & 8), `hartree.pdf`, `shell.pdf`, `main.pdf` |
| **Core shell-oscillation cancellation & Clausen gauge shift $C_S$** | `scott.pdf` Theorems 1 & 4, Props. 5–6 | **Self-contained** (0 internal PDF dependencies) |
| **Independent trace-$Z$ Hartree proof of $-\frac{17}{108\pi^2}Z\ln Z$** | `neutral.pdf` Theorem 1 (`atomic`), Lemmas 2–5, Cor. 6 | **Self-contained** (0 internal PDF dependencies) |
| **Spatial distribution $+\frac{7}{12}\delta_0 - \frac{1}{9}\rho_{\mathrm{TF}}$** | `profile.pdf` Theorems 1–3 (`spatial`, `mellin`, `radial`) | `neutral.pdf`, `finite.pdf` |
| **One-body foundation & nuclear-weighted thin-shell bounds** | `hartree.pdf`, `screen.pdf`, `weight.pdf`, `shell.pdf`, `order.pdf`, `bridge.pdf`, `frontier.pdf` | Leaf papers `hartree.pdf`, `screen.pdf`, `weight.pdf` have 0 internal PDF dependencies; remaining items use only `correlation.pdf`, `design.pdf`, `matching.pdf` |
| **Auxiliary chemical-potential-free & orbital-minimization companions** *(not used by `transfer.pdf` Theorem 1)* | `scalar.pdf` (cites `constant.pdf`); `minimum.pdf` (cites `relax.pdf`, `constant.pdf`) | **Now fully closed** by bundled `constant.pdf` (40 pp), `relax.pdf` (19 pp), and `phase.pdf` (10 pp), plus `represent.pdf`, `gradient.pdf`, `working.pdf`, `diagonal.pdf`, `partial.pdf` |

### 3.3 Step-by-Step Mathematical Walkthrough

#### Step 1 — Eliminating $O(Z)$ Many-Body Fractional-Subspace Errors (`transfer.pdf`, `order.pdf`, `shell.pdf`, `weight.pdf`, `frontier.pdf`)

At leading logarithmic order $Z\ln Z$ (`neutral.pdf`), an error of $O(Z)$ could be discarded. Reaching $o(Z)$ precision on the true interacting density $n_Z$ requires controlling **three** comparisons down to $o(Z)$ (`transfer.pdf` Secs. 1–4):
1. **Excitation budget (`order.pdf`):** Let $F$ be the radial self-consistent reduced Hartree–Fock (rHF) minimizer of trace $Z$, with shifted one-body Hamiltonian $A = -\frac{1}{2}h^2\Delta - \frac{1}{r} + h^3(n_F * |\cdot|^{-1}) + \lambda_F$ and strict negative projector $P = \mathbf{1}_{A < 0}$. Both the interacting ground-state 1-RDM $\gamma$ and every kinetic-energy minimizer $\gamma_0 \mapsto n_Z$ satisfy $G_{\gamma_0} = \operatorname{Tr}|A|\big(Q\gamma_0 Q + P(1-\gamma_0)P\big) \le C\,h L$ with $L = 1 + \ln(1/h)$.
2. **Arbitrary-logarithmic-order particle-hole suppression (`shell.pdf` + `weight.pdf`):** Using aperiodicity of the neutral Thomas–Fermi Hamiltonian flow (Fefferman–Seco, 1993) and thin-window resolvent estimates on $A$, `shell.pdf` proves that $G_B \le h L^d$ forces the particle-hole trace **even with singular nuclear weight $1/r$** to decay faster than every inverse power of $\ln Z$:
   $$h^2\operatorname{Tr}(1 + r^{-1})(D_p + D_h) = O(L^{-\infty}), \qquad D = B - P.$$
   Combining this with the screened $r^{-5/4}$ operator bound (`weight.pdf`) proves `Proposition 2` of `transfer.pdf`: **when local Dirac exchange is evaluated at the same density**, the linear term $\int v_P(n_{\gamma_0} - n_P)$ cancels the first-order Fock variation $\operatorname{Tr} K_P D$ up to $\operatorname{Tr}(K_P - v_P)D$, and both $X(\gamma_0) - J_x(n_{\gamma_0})$ and $X(P) - J_x(n_P)$ agree to $o(Z)$ without assuming spherical symmetry of $\gamma_0$!
   *(This is the exact mathematical reason why $O(Z)$ valence shell-filling differences between open shells and closed-shell noble gases cancel in $\Delta E_X(Z)$, and why evaluating $E_x - E_x^{\mathrm{LDA}}$ on a smooth TF profile instead of the true quantum density $n_Z$ misses an $O(Z)$ correction!)*
3. **Vanishing of fractional pair-correlation deficit even on the $O(Z^{-1})$ Scott scale (`transfer.pdf` Secs. 3–4):** What if $\gamma_0$ has fractional eigenvalues $0 < \lambda_k < 1$ whose multi-determinant ensemble correlates electron pairs? On intermediate dyadic annuli, localized kinetic potential identities (`Lemma 3`) push $\gamma_f = \gamma_0(1-\gamma_0)$ into a thin spectral window of $A$ where its trace is $O(L^{-\infty})$. On the $O(Z^{-1})$ Scott core (`Lemma 4`), no small parameter $h$ remains, so `transfer.pdf` passes to the strong Scott limit: any non-zero limit $B_f$ of $\gamma_f$ would satisfy $0 \le B_f \le P_{\mathrm{C}} = \mathbf{1}_{H_{\mathrm{C}}<0}$ and $H_{\mathrm{C}} B_f = 0$ on $\mathbb{R}^3\setminus\{0\}$; because $P_{\mathrm{C}}$ maps into $H^2(\mathbb{R}^3)$, a point cannot support an $L^2$ distributional source, forcing $B_f = 0$ and $\int_{|z|<M_0} n_{\gamma_f} \to 0$! Positive-probe pair decomposition (`frontier.pdf`) then bounds the multi-determinant pair deficit by $o(Z)$.

#### Step 2 — Core Shell-Oscillation Cancellation and `Arb` Certificate for $C_S$ (`scott.pdf`, `code/core_cert.py`)

In the inner hydrogenic limit $P_{\mathrm{C}} = \mathbf{1}_{-\Delta/2 - 1/|x| < 0}$ filling all negative Coulomb shells (`scott.pdf` Sec. 1), let $s = |x|$ (in units of $Z^{-1} a_0$). By Heilmann–Lieb summation and the Deryuzhkova–Levin–Yakovlev Coulomb projector Wronskian identity (`Eqs. (2.2)–(2.3)` of `scott.pdf`), the scaled radial Dirac density $L(s)$ has a non-integrable $O(1/s)$ shell oscillation of amplitude $\frac{3}{2}$:
$$s\big(L(s) - 4\big) = -\frac{1}{12} - \frac{3}{2}\sin(2\sqrt{8s}) + O(s^{-\delta/2}).$$
`Theorem 1` of `scott.pdf` proves that for a chord-location rule $R_\eta(x,y) = \big|\frac{1+\eta}{2}x + \frac{1-\eta}{2}y\big|$,
$$s\big(X_\eta(s) - L(s)\big) = \frac{3}{8} - \frac{\eta^2}{12} - \frac{3}{2}\,J(\eta)\sin(2\sqrt{8s}) + O(s^{-\delta/2}), \qquad J(\eta) = (1-\eta^2)\frac{\operatorname{arctanh}\eta}{\eta}.$$
At the **reference-electron gauge $\eta = \pm 1$** ($R = |x|$), $J(\pm 1) = 0$: **the exchange-hole shell oscillation cancels the Dirac shell oscillation identically**, leaving the smooth tail
$$X_1(s) - L(s) = \frac{7}{24s} + O(s^{-1-\delta/2}) \qquad (\kappa = \tfrac{7}{24}, \;\; 2\kappa = \tfrac{7}{12}).$$
Integrating against smooth dilations $\zeta(r/R)$ and subtracting $\frac{7}{24}\ln R$ defines the convergent constant $C_S$ (`Eq. (1.5)` of `finite.pdf`), which `scott.pdf` Sec. 5 & `finite.pdf` Sec. 4 relate analytically to the chord-average core constant $n_D$ via an exact Clausen integral:
$$C_S = n_D + H_* + \frac{\ln(4\sqrt{2}) + \gamma_E - 3/2}{6}, \qquad H_* = \frac{\ln 2}{6} + \frac{19}{108} + \frac{\ln 3}{3} - \frac{4\big(\mathrm{Cl}_2(\pi/3) + \mathrm{Cl}_2(2\pi/3)\big)}{9\sqrt{3}}.$$
Outward-rounded 192-bit `Arb` ball arithmetic (`../code/core_cert.py`, `../results/core_bounds.json`) encloses $C_S = 0.0432013401546200056 \pm 4.30\times 10^{-20}$.

#### Step 3 — Fermi-Surface Travel-Time Finite-Part Formula for $C_*$ (`finite.pdf`, `code/exchange_flight.py`, `code/kepler_tf.py`)

Away from the nucleus, the $O(Z)$ linear coefficient records **arbitrarily long classical trajectories on the zero-energy Fermi surface** $|\xi|^2/2 + V_{\mathrm{TF}}(x) = 0$ (`finite.pdf` Sec. 1):
- For each spatial point $x$ ($r = |x| > 0$) with local Fermi momentum $p(r) = \sqrt{-2V_{\mathrm{TF}}(r)}$ and Laplacian $d(r) = \Delta V_{\mathrm{TF}}(r) = -4\pi\rho_{\mathrm{TF}}(r)$, launch classical trajectories $X_\tau$ at $x$ with velocity $p(r)\mathbf{n}$ averaged uniformly over $\mathbf{n} \in \mathbb{S}^2$ (denoted $\langle\cdot\rangle$), and define the **travel-time Hadamard finite part**:
  $$\mathfrak{F}(r) = \lim_{\sigma\downarrow 0}\left\{p(r)\left\langle\int_{|\tau| > \sigma}\frac{d\tau}{\tau^2 |X_\tau - x|}\right\rangle - \frac{1}{\sigma^2} - \frac{d(r)}{9}\ln\frac{1}{\sigma}\right\},$$
  $$\mathfrak{x}(r) = \mathfrak{F}(r) + \frac{d(r)}{9}\big(\ln(2p(r)^2) + \gamma_E - 3\big).$$
- **Why travel time instead of pair distance (`finite.pdf` Secs. 3 & 5 / `kepler.tex`):** Cutting off at short travel time $|\tau| > \sigma$ rather than short chord length $|X_\tau - x| > t_0$ cancels a divergent local $|\nabla V|^2$ counterterm and allows exact evaluation on zero-energy parabolic Kepler orbits as $r \to 0$, proving $\mathfrak{x}(r) = \frac{7}{24 r^3} + O(r^{-2})$ so that $r^2\mathfrak{x}(r) - \frac{7}{24r}\mathbf{1}_{r<1}$ is integrable on $(0, \infty)$!
- Evaluating the classical anomaly integral (`../code/exchange_flight.py off1..off3` for single-grid runs with `shift = H_* = 0.22359765618941155`, `../code/flight_batch.py off4..off6` for high-resolution two-grid runs, `../code/kepler_tf.py`, and `../results/flight_manifest.json`) yields $C_* = 1.274566$ (`off4`), $1.274186$ (`off5`), and $1.273734$ (`off6`) at $\delta = 0.003$, with high-resolution 15-point mesh/shift/cutoff sampling range $C_* \in [1.273666, 1.276174]$ and **$\Delta C_X \in [0.129049, 0.129304]\ \mathrm{Ha}$** (explicitly a numerical sampling range, not a rigorous error bound), matching the independent quantum residual $\mathcal{D}_h - \frac{17}{36}\ln(1/h) = 1.2723\text{--}1.2740$ at $k = 448, 512, 576$ ($Z$ up to $1.91\times 10^8$) without a single fitted parameter!

![Two-resolution matching of quantum residuals D_h - (17/36)ln(1/h) against the classical Fermi-surface constant C_* across global and Gaussian-localized windows]( ../figures/matching.png )

---

## 4. Relationship to Prior Work (`#5632` and Qiu 2026)

- **Physics Commons Issue `#5632` (Xiao Huang, accepted partial result on `PC-7045`):** Analyzes the noninteracting Bohr-atom outer LDA boundary logarithm $B_o^{\mathrm{LDA,out}} = -\frac{1}{54\pi^2}$ and the planar 3D Airy-gas Slater–Wigner boundary-flux gauge shift. In a screened neutral atom, there is no finite outer Airy turning surface ($V_{\mathrm{TF}}$ decays algebraically to infinity), and electron screening destroys Kepler orbit closure; `#5632` therefore left both interacting neutral-atom coefficients $\Delta B_X$ and $\Delta C_X$ open.
- **J. Qiu (Jiangjie Qiu, *Spherically symmetric ground-state densities and the exchange correction in large neutral atoms*, Zenodo `10.5281/zenodo.25234849` v1, 15 December 2026; `10.5281/zenodo.25314882` v2, 17 December 2026):** Concurrently states the main theorem that the leading logarithmic beyond-LDA exchange term is $-\frac{17}{108\pi^2}Z\ln Z$ with the **same interacting ground-state density** in both $E_X$ and $E_X^{\mathrm{LDA}}$, alongside the $+\frac{7}{12} - \frac{1}{9}$ regional allocation (while Eq. `(F)` of v2 is a separate result concerning gradient approximations evaluated on a smooth Thomas–Fermi profile). Accordingly, the leading $-\frac{17}{108\pi^2}Z\ln Z$ term is concurrent with Qiu (for which [`../papers/neutral.pdf`](../papers/neutral.pdf) gives an independent self-contained proof via a trace-$Z$ self-consistent Hartree reference), whereas **the new results added here beyond Qiu are the analytical linear $O(Z)$ coefficient $\Delta C_X = C_*/\pi^2$ (`../papers/finite.pdf` Theorem 1, together with the `Arb`-enclosed hydrogenic core constant $C_S$ in `../papers/scott.pdf`) and the uniform $o(Z)$ remainder / cancellation of $O(Z)$ shell dependence across all integers $Z \to \infty$ (`../papers/transfer.pdf` Theorem 1)**.

---

## 5. Summary of Independent Reproducible Checks (`verify.py`)

| Benchmark / Verification Stage | Range / Method | Proved / Analytical Target | Measured / Verified Value |
|---|---|---|---|
| Outward-rounded `Arb` core constant $C_S$ | 192-bit ball arithmetic (`core_cert.py`) | Rigorous interval enclosure | **$0.0432013401546200056 \pm 4.3\times 10^{-20}$** |
| Core shell-oscillation cancellation | Infinite-shell Laguerre (`scott24.csv`, $s \le 6051$) | $s(X_1 - L) \to \frac{7}{24} = 0.29167$ | **Mean $0.29098$ ($s \ge 400$)** vs peak-to-peak $2.75$ in $s(L-4)$ & $2.83$ in $s(X_{\mathrm{av}}-L)$ |
| Classical travel-time finite part $C_*$ | Live `off1` (`40×8` exact) + `off4..off6` × 5 cutoffs | Reproducible tables & high-res sampling range | **`off1` live diff `0.00`**, sampling range **$C_* \in [1.273666, 1.276174]$**, **$\Delta C_X \in [0.129049, 0.129304]\ \mathrm{Ha}$** (not a rigorous bound) |
| Closed-shell noble gases ($\mathrm{He}\text{--}\mathrm{Og}$, $Z\le 460$) | Full spherical HF (`partial == 0`, 12 noble gases) | Explains $\mathrm{Ar}\text{--}\mathrm{Og}$ fit & climbs to $C_*$ | $\mathrm{Ar}\text{--}\mathrm{Og}$ fit $= 0.7675 \approx \frac{3}{4}$; $\mathcal{D}_h - \frac{17}{36}\ln k$ climbs **$0.590 \to 1.100$** |
| Full spherical HF & frozen-rHF transfer | 52 atoms ($10^3 \le Z \le 1{,}404{,}928$) | $3\pi^2\Delta B_X = \frac{17}{36} = 0.47222$ | Late HF slope **$0.50261$** (excludes $0.75$ by $>0.247$), $\Delta_{\mathrm{relax}} \le 0.0083$ |
| Spatial probe split & $k=576$ plateau | Neutral TF ($Z \le 1.91\times 10^8$) & rHF ($Z \le 4.10\times 10^6$) | $+\frac{7}{12} - \frac{1}{9}m_R \to \frac{17}{36}$, $C_* \approx 1.27373$ | **$+0.58305 - 0.10670\,m_R \to 0.47626$**; at $k=576$, **$\mathcal{D}_h - \frac{17}{36}\ln k = 1.27226$** |
