# Partial Solution to Physics Commons Problem PC-7046

**Problem:** A density functional for the leading beyond-LDA exchange and correlation corrections in three dimensions (`PC-7046`).  
**Claim:** Partial result.  
**Author:** Zekai Wen (Department of Physics, Tsinghua University; ORCID [`0009-0005-7698-3685`](https://orcid.org/0009-0005-7698-3685)), with AI-assisted derivation and verification via OpenAI Codex (`gpt-6.3-astra`).

---

## 1. Problem Formulation and the Core Structural Obstruction

In Hartree atomic units (two spin states, $k(\mathbf{r}) = (3\pi^2 n(\mathbf{r}))^{1/3}$, $s(\mathbf{r}) = \frac{|\nabla n(\mathbf{r})|}{2 k(\mathbf{r}) n(\mathbf{r})}$), `PC-7046` requires explicit density functionals $E_X^{\mathrm{approx}}[n]$ and $E_C^{\mathrm{approx}}[n]$ such that
$$\lim_{\zeta\to\infty} \frac{F_{\mathrm{approx}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]}{F_{\mathrm{exact}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]} = 1$$
for **both**:
1. **Periodic semiclassical scaling:** $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ evaluated per scaled primitive cell $\Omega_\zeta = \zeta^{-1/3}\Omega$, where $s[n_\zeta](\mathbf{r}) = \zeta^{-1/3} s[n](\zeta^{1/3}\mathbf{r}) \to 0$ uniformly while the correlation reduced gradient $t[n_\zeta](\mathbf{r}) = \frac{|\nabla n_\zeta|}{2 k_{s,\zeta} n_\zeta} = t[n](\zeta^{1/3}\mathbf{r})$ ($k_s = \sqrt{4k/\pi}$) remains $O(1)$; and
2. **Coulombic neutral-atom and molecular scaling:** $N_\zeta = \zeta N$ electrons in $v_\zeta(\mathbf{r}) = \zeta^{4/3}v(\zeta^{1/3}\mathbf{r})$.

### Theorem A — Incompatibility of Single-Scale Gradient Expansions ([`../papers/gradient.pdf`](../papers/gradient.pdf), Theorems 1–2)

In both regimes, the dominant beyond-LDA exchange contribution originates from spatial regions where the reduced density gradient $s(\mathbf{r}) \ll 1$:
- Under periodic scaling $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ on a positive $C^2$ periodic profile $n$, the exact second-order gradient expansion holds with $\mu_{\mathrm{GE2}} = \frac{10}{81}$:
  $$E_X^{\mathrm{exact}}[n_\zeta] - E_X^{\mathrm{LDA}}[n_\zeta] = -\zeta\int_\Omega \frac{k(\mathbf{u})^4}{4\pi^3}\,\frac{10}{81}\,s[n](\mathbf{u})^2\,d^3u + o(\zeta).$$
- On the **true interacting neutral-atom ground-state density $n_Z$** ($N = Z \to \infty$), Theorems 1 and 2 of [`../papers/gradient.pdf`](../papers/gradient.pdf) prove (via local Weyl heat-kernel asymptotics, Solovej–Spitzer Scott excitation bounds, and strong $L^2$ radial-gradient convergence across moving intermediate shells $Z^{-1} \ll r \ll Z^{-1/3}$ where $k^2 \simeq 2Z/r$ and $s^2 \simeq \frac{9}{16 k^2 r^2}$) that **any** bounded continuous GGA enhancement $F(s) = 1 + \mu s^2 + O(s^4)$ satisfies
  $$E_{x,F}[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{3\mu}{4\pi^2}\,Z\ln Z - C_F^{\mathrm{GGA}}\,Z + o(Z).$$

Matching the periodic limit forces $\mu = \frac{10}{81}$, which yields $-\frac{5}{54\pi^2}Z\ln Z$ on neutral atoms — off by a factor of $\frac{17}{10}$ from the screened neutral-atom exchange logarithm $-\frac{17}{108\pi^2}Z\ln Z$ (and off by $\frac{27}{10}$ from the earlier $-\frac{1}{4\pi^2}Z\ln Z$ conjecture of Argaman et al., 2022). Conversely, matching the atomic logarithm with a local GGA forces $\mu = \frac{17}{81}$ (or $\mu = \frac{1}{3}$), violating the periodic limit (`R_X^{\mathrm{per}} \to 17/10` or `27/10` instead of `1`).

### Theorem B — Exact Non-Identifiability from Finite Benchmarks ([`../papers/design.pdf`](../papers/design.pdf), Theorem 3 & Corollary 4)

Using the scale-invariant nonlocal charge counter
$$\mathcal{N}[n](\mathbf{x}) = \int_{\mathbb{R}^3}\frac{n(\mathbf{y})\,d^3y}{\big(1 + k(\mathbf{x})^2 a(\mathbf{x})|\mathbf{x}-\mathbf{y}|^2\big)^2}$$
(which satisfies $\mathcal{N}[n](\mathbf{x}) \le \int n$ on isolated systems, $\mathcal{N} \equiv \frac{8}{3}$ on the uniform electron gas, and $\mathcal{N} \to \infty$ in the outer Scott core of $n_Z$ as $Z\to\infty$), Theorem 3 and Corollary 4 of [`../papers/design.pdf`](../papers/design.pdf) prove that for **any** finite particle-number cutoff $N_0 < \infty$, **any** finite list of smooth positive periodic densities, **any** $\eta > 0$, and **any** $C_0 \in \mathbb{R}$, there exists a smooth, translation/rotation/scale-invariant, size-consistent exchange functional bounded in $[1, 1+\kappa]$ that:
1. Agrees *identically* with PBEsol exchange on every trial density of mass $\int n \le N_0$ (hence has identical variational minima and response properties on all atoms and molecules up to $N_0$ electrons) and on neighborhoods of all prescribed periodic crystals;
2. Recovers the exact periodic slowly varying gradient expansion $\mu = \frac{10}{81}$; yet
3. Exhibits $E_x[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{Z}{\pi^2}\big(\frac{4\eta}{3}\ln Z + C_0 + o(1)\big)$ as $Z\to\infty$.

Consequently, empirical fitting on finite molecular and solid datasets cannot determine the large-$Z$ asymptotic constants; they must be built in from first-principles semiclassical analysis.

---

## 2. Explicit Pure-Density Two-Scale Exchange Construction

Unlike the earlier `PC-7046` partial result [`#10144`](https://github.com/OpenRSI-Foundation/physics-commons/issues/10144) — which constructs an implicit orbital model by inverting $v_{\mathrm{TF}}[n] = -\frac{1}{2}(3\pi^2 n)^{2/3}$, solving an auxiliary Schrödinger eigenvalue problem for Kohn–Sham orbitals, and evaluating the double Fock integral numerically — we construct an **explicit pure-density functional** requiring **no potential inversion, no auxiliary eigensolver, and no nuclear coordinates**.

### 2.1 Definition of the Functional Family (`F_\eta`, `D`, `Y`, `B`)

For $\alpha(\mathbf{x}) > 0$ and $j \in \{2, 3\}$, define the normalized spatial Yukawa-moment kernels
$$W_j^\alpha f(\mathbf{x}) = \frac{\alpha(\mathbf{x})^3}{\pi^2}\int_{\mathbb{R}^3}\frac{f(\mathbf{y})\,d^3y}{\big(1 + \alpha(\mathbf{x})^2|\mathbf{x}-\mathbf{y}|^2\big)^j}, \qquad W_2^\alpha 1 \equiv 1.$$
With frozen $\alpha$, $W_2^\alpha$ and $W_3^\alpha$ have radial Fourier symbols $e^{-|\mathbf{q}|/\alpha}$ and $\frac{1}{4}(1 + |\mathbf{q}|/\alpha)e^{-|\mathbf{q}|/\alpha}$, allowing fast $O(N_g \ln N_g)$ plane-wave FFT evaluation in periodic cells via `C^1` Catmull–Rom interpolation in $\ln k(\mathbf{x})$ with exact discrete transpose (`code/plane.py`).

At scale $\alpha = k = (3\pi^2 n)^{1/3}$, define the Sobolev-regularized eighth-moment source and core-distance ratio:
$$M = \frac{W_2^k n}{n}, \qquad b = \frac{2M}{1+M}, \qquad S = (nb)^8 \in L^1(\mathbb{R}^3) \text{ for }\sqrt{n}\in H^1(\mathbb{R}^3),$$
$$B = \frac{W_2^k S}{n^8}, \qquad a = \frac{W_3^k S}{W_2^k S} \in (0, 1], \qquad z_a = \frac{1-a}{a}, \qquad v = \big(B^{1/8} - 1\big)_+, \qquad g = \frac{v^4}{v^4 + c^4} \quad (c = 1).$$

- **Why this separates the periodic and Coulomb limits:**
  - In a **uniform or slowly varying periodic gas** $n_\delta(\mathbf{x}) = n(\delta\mathbf{x})$ ($\delta = \zeta^{-1/3} \to 0$), symmetry of the kernel kills the first derivative so $M = 1 + O(\delta)$, $B = 1 + O(\delta)$, and the fourth power gives **$g = O(\delta^4) = O(\zeta^{-4/3})$** (`Proposition 1` of [`../papers/design.pdf`](../papers/design.pdf)).
  - In the **Coulomb core-to-TF annulus** ($Z^{-1} \ll |\mathbf{x}| \ll Z^{-1/3}$) of a large atom, $S$ concentrates near the nuclear peak ($|z| = O(1)$ in Scott units $z = Z\mathbf{x}$) with rapid tail $\int_{|y|>R} S(y)\,d^3y \le C R^{-9}$, so at observation distance $r = |z| \gg 1$,
    $$a(\mathbf{x}) = \frac{1 + O(r^{-2})}{1 + k(\mathbf{x})^2 r^2}, \qquad B(\mathbf{x}) \ge C^{-1} r^{17/2} \implies 1 - g(\mathbf{x}) = O(r^{-17/4}) = o(a).$$
    Thus $z_a^{-1} = \frac{a}{1-a} \simeq \frac{1}{k^2 r^2}$ reconstructs the inverse squared nuclear distance in Fermi units **purely from the electron density**!

1. **Baseline single-ratio functional (`F_\eta`, Eq. `(2.2)` of [`../papers/design.pdf`](../papers/design.pdf)):**
   $$F_\eta = 1 + (1-g)\frac{\mu s^2}{1 + \mu s^2/\kappa} + g\frac{\eta a}{1 - a + \eta a/\kappa}, \qquad \mu = \frac{10}{81},\quad \kappa = 0.804.$$

2. **Two-scale gradient-guarded and concentration-weighted functionals (`Y`, `B`, Eqs. `(3.1)`, `(7.1)`, `(8.1)` of [`../papers/design.pdf`](../papers/design.pdf)):**
   To distinguish extended crystals from localized valence clouds and prevent a heavy nucleus in a heteronuclear molecule (e.g. $\mathrm{SO}_3$) from distorting $a(\mathbf{x})$ inside a neighboring atom's valence shell, introduce the coarse two-scale ratio
   $$q = \frac{W_2^{k/(4\pi)} n}{W_2^{k/(2\pi)} n} \in \left[\frac{1}{8}, 2\right], \qquad \lambda = \frac{(1-q)_+^4}{(1-q)_+^4 + q^4}, \qquad W = \exp\!\left[-\left(\frac{4\pi^2}{z_a}\right)^2\right],$$
   the Coulomb-annulus compatibility guard (using $s^2 z_a \simeq \frac{9}{16} = O(1) \implies s^4 z_a \to 0$ in a genuine nuclear annulus)
   $$g_p = \frac{g}{1 + (p\,s^4 z_a)^2} \quad (p = 4), \qquad T_{\eta,t} = T_\eta + (\kappa - T_\eta)\frac{t\,a^2 W}{1 + t\,a^2 W}, \qquad T_\eta = \frac{\eta a}{1 - a + \eta a/\kappa},$$
   and valence crossover $\mu_v(s) = \mu + \big(\frac{1}{3}-\mu\big)\frac{(s^2/2)^4}{1 + (s^2/2)^4}$ ($L_\nu(s) = \frac{\nu s^2}{1+\nu s^2/\kappa}$). Defining
   $$F_{\eta,p,t} = 1 + \lambda\big[(1 - g_p W)L_{\mu_v} + g_p W\,T_{\eta,t}\big] + (1-\lambda)\Big[\big(1 - g_p(\tfrac{1}{3} + \tfrac{2}{3}W)\big)L_\mu + g_p(\tfrac{1}{3} + \tfrac{2}{3}W)T_{\eta,t}\Big],$$
   gives the protected functional **`Y`** ($F_{\eta,4,t}$ with $\eta = \frac{17}{144}, t = 59.03$; companion **`YA`** at $\eta = \frac{3}{16}, t = 0$), the unprotected dual **`D`** ($F_{\eta,0,0}$), and the concentration-weighted convex combination **`B`** (companion **`BA`**):
   $$F_{\mathrm{B}} = \theta(q)\,F_{\mathrm{D}} + \big[1 - \theta(q)\big]F_{\eta,4,t}, \qquad \theta(q) = \frac{1}{2}(1 - \lambda)^4.$$
   In bulk crystals ($q \approx 1 \implies \lambda \approx 0$), $\theta(q) \approx \frac{1}{2}$; near an isolated atom ($q \to \frac{1}{8}$), $\theta(q) < 2\times 10^{-14}$.

---

## 3. Summary of Proved Asymptotic Theorems and Quantitative Comparisons

| Regime / Property | Theoretical Guarantee & Proof Location | Numerical / Deterministic Verification (`verify.py`) |
|---|---|---|
| **Exact Coordinate Scaling & Bounds** | $E_x[\lambda^3 n(\lambda\cdot)] = \lambda E_x[n]$; $1 \le F \le 1.804$; separated-fragment additivity (`design.pdf` Prop. 1) | Verified across all 10 variants for $\lambda \in \{0.1, 3.7, 10\}$ to $< 10^{-11}$ relative error (Stage 1) |
| **Periodic Slowly Varying Exchange ($n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$)** | $g = O(\zeta^{-4/3})$, $F[n_\delta] = 1 + \frac{10}{81}s^2 + O(\delta^4)$, so **$R_X^{\mathrm{per}}(\zeta) \to 1$ analytically** (`design.pdf` Prop. 1) | 3D periodic FFT test $\zeta = 10^1 \to 10^4$: $g_{\max}(10^4) < 10^{-11}$, $\|R_X^{\mathrm{per}}(10^4) - 1\| < 2\times 10^{-4}$ (Stage 2) |
| **Neutral-Atom Exchange on True Interacting Density $n_Z$** | $E_{x,F}[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{Z}{\pi^2}\big(\frac{4\eta}{3}\ln Z + C_F + o(1)\big)$ (`design.pdf` Thms. 2 & 4, Prop. 5) | $\eta = \frac{17}{144} \implies -\frac{17}{108\pi^2}Z\ln Z$ (**$R_X^{\mathrm{atom}} \to 1$**); Scott+TF quadrature $C_Y = 1.27399$, $C_B = 0.87654$ (Stage 4) |
| **Survival Under Non-Spherical Orbital Minimization** | Conditional on stated 1-body rHF spectral inputs, variational orbital infima preserve $Z\ln Z$ and $Z$ terms to $o(Z)$ (`working.pdf` Thm. 1; `minimum.pdf` Thms. 1–2) | Derivative-free ball-moment XC (`var_radial.py`) verified on Ne + 16 radial SCF runs up to $Z = 64{,}000$ (Stage 5) |
| **Multicenter Coulomb Molecules & Ions** | $\|E_x - E_x^{\mathrm{LDA}}\| + \|E_c\| + \|E_c^{\mathrm{LDA}}\| \le C\zeta^{5/3 - 1/60}$ for any ground-state nuclear measure (`molecular.pdf` Thm. 1) | Self-consistent Kohn–Sham DFT across 140 W4-11 molecules & 20 solids with exact discrete adjoints $< 2\times 10^{-8}$ (Stages 3 & 6) |
| **Interacting Atomic Local Correlation** | $\int n_Z e(n_Z) = -\frac{2(1-\ln 2)}{3\pi^2}Z\ln Z + Z\big[e_\infty - \frac{\gamma}{3}\int \rho_{\mathrm{TF}}\ln\rho_{\mathrm{TF}}\big] + o(Z)$ (`design.pdf` Prop. 6) | Explains why $Z\ln Z$ cancels in $E_C^{\mathrm{exact}}[n_Z] - E_C^{\mathrm{LDA}}[n_Z] = O(Z)$ |

### Comparison with Prior Partial Result `#10144`

1. **Pure-density explicit functional vs. implicit Schrödinger orbital inversion:** `#10144` inverts $v_{\mathrm{TF}}[n] = -\frac{1}{2}(3\pi^2 n)^{2/3}$ and diagonalizes an auxiliary one-body Schrödinger operator to construct Kohn–Sham orbitals and evaluate the Fock exchange integral; our exchange functionals (`F_\eta`, `Y`, `B`, and the derivative-free ball-moment model of `minimum.pdf`) are explicit pure-density functionals with exact analytical functional derivatives $\delta E_x/\delta n(\mathbf{r})$ (`code/moments.py`, `code/plane.py`, `code/var_radial.py`) suitable for standard self-consistent Kohn–Sham SCF in both molecules and periodic crystals.
2. **Exact periodic GE2 limit ($\mu = 10/81 = 0.12345679\dots$):** In `#10144`, finite-amplitude 1D cosine tests exhibited small-$q$ coefficient drift (`~0.114` vs `10/81`). Here `Proposition 1` proves analytically — and Stage 2 verifies in 3D periodic cells — that $F[n_\delta] = 1 + \frac{10}{81}s^2 + O(\delta^4)$ with $R_X^{\mathrm{per}}(\zeta) \to 1$.
3. **Rigorous theorems on true many-body Coulomb ground-state densities $n_Z$:** `#10144` evaluated exchange numerically on model Bohr ($M=20$), Hartree+xLDA ($Z=2200$), and TF diatomic ($N\le 520$) profiles. Here `Theorems 2 & 4` of `design.pdf` prove the asymptotic expansion directly on the **exact interacting neutral-atom ground-state density $n_Z$** using Solovej–Spitzer Scott bounds and Feynman–Kac local Weyl measures, accommodating both $\eta = \frac{17}{144}$ (`-\frac{17}{108\pi^2}Z\ln Z`) and $\eta = \frac{3}{16}$ (`-\frac{1}{4\pi^2}Z\ln Z`).
4. **Full self-consistent molecular and solid-state validation:** On 140 W4-11 atomization energies (`def2-TZVP`, `60×146`) and 20 cubic solids (`GTH-DZVP-MOLOPT-SR`), `B` and `BA` simultaneously cut PBE's molecular atomization MAE more than in half (`14.472 -> 6.492 / 6.485 kcal/mol`) while improving upon PBEsol's solid lattice-constant MAE (`0.0466 -> 0.0396 / 0.0390 Å`). *(Note: following strict scientific hygiene, because the 12-molecule pilot set and $\mathrm{SO}_3$ diagnostic informed the crossover parameters $\mu_v$, $p=4$, and $\theta(q)$, W4-11 and the 20 solids are reported transparently as development/diagnostic benchmarks rather than blind holdout sets; furthermore, the control `Vb` with the core switch disabled achieves nearly identical finite-system MAEs `6.463 kcal/mol` and `0.0491 Å`, confirming `Theorem 3` that finite-system accuracy and large-$Z$ asymptotics are independent degrees of freedom.)*

---

## 4. Remaining Open Problems for a Full Solution of `PC-7046`

1. **Multicenter heteronuclear exchange ratio ($R_X(\zeta) \to 1$ for $M \ge 2$ unequal nuclear charges $Z_1 \neq Z_2$):** While `molecular.pdf` proves the general multicenter bound $O(\zeta^{5/3 - 1/60})$ and `B`/`Y` remain accurate and size-consistent on real heteronuclear molecules, the global eighth-moment ratio $a = W_3^k S / W_2^k S$ weights nuclear cores by $Z_A^{O(1)}$. Designing a pure-density multi-core localization mechanism that yields $\sum_{A=1}^M Z_A \ln\zeta$ additively across unequal nuclei in a single connected molecule without suppressing lighter cores via $\phi_p$ remains open.
2. **Simultaneous beyond-LDA correlation functional ($R_C(\zeta) \to 1$):** Under periodic scaling $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$, $t[n_\zeta](\mathbf{r}) = t[n](\zeta^{1/3}\mathbf{r})$ stays $O(1)$ rather than vanishing, so the exact periodic beyond-LDA correlation limit depends on the full finite-$t$ inhomogeneity functional of the high-density periodic gas rather than only the $t \to 0$ Ma–Brueckner coefficient $\beta \approx 0.066725$; meanwhile, in neutral atoms and molecules the $Z\ln Z$ correlation term is already captured by PW92/LDA (`Proposition 6`), so $E_C^{\mathrm{exact}}[n_\zeta] - E_C^{\mathrm{LDA}}[n_\zeta] = (B_c - B_c^{\mathrm{LDA}})\zeta + o(\zeta)$ is purely $O(\zeta)$. Proving that one explicit pure-density correlation functional achieves $R_C(\zeta) \to 1$ in both regimes simultaneously remains open.
