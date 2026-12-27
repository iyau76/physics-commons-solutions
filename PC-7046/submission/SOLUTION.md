# Partial Solution to Physics Commons Problem PC-7046

**Problem:** A density functional for the leading beyond-LDA exchange and correlation corrections in three dimensions (`PC-7046`).  
**Claim:** Partial result.  
**Author:** Zekai Wen (Department of Physics, Tsinghua University; ORCID [`0009-0005-7698-3685`](https://orcid.org/0009-0005-7698-3685)), with AI-assisted derivation and verification via OpenAI Codex (`gpt-6.3-astra`).

---

## 1. Problem Formulation, Exact Theorem Numbering, and Proof-Dependency Structure

In Hartree atomic units (two spin states, $k(\mathbf{r}) = (3\pi^2 n(\mathbf{r}))^{1/3}$, $s(\mathbf{r}) = \frac{|\nabla n(\mathbf{r})|}{2 k(\mathbf{r}) n(\mathbf{r})}$), `PC-7046` requires explicit density functionals $E_X^{\mathrm{approx}}[n]$ and $E_C^{\mathrm{approx}}[n]$ such that
$$\lim_{\zeta\to\infty} \frac{F_{\mathrm{approx}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]}{F_{\mathrm{exact}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]} = 1$$
for **both**:
1. **Periodic semiclassical scaling:** $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ evaluated per scaled primitive cell $\Omega_\zeta = \zeta^{-1/3}\Omega$, where $s[n_\zeta](\mathbf{r}) = \zeta^{-1/3} s[n](\zeta^{1/3}\mathbf{r}) \to 0$ uniformly while the correlation reduced gradient $t[n_\zeta](\mathbf{r}) = \frac{|\nabla n_\zeta|}{2 k_{s,\zeta} n_\zeta} = t[n](\zeta^{1/3}\mathbf{r})$ ($k_s = \sqrt{4k/\pi}$) remains $O(1)$; and
2. **Coulombic neutral-atom and molecular scaling:** $N_\zeta = \zeta N$ electrons in $v_\zeta(\mathbf{r}) = \zeta^{4/3}v(\zeta^{1/3}\mathbf{r})$.

*(All theorem, proposition, and corollary numbers below match the compiled single-counter numbering in [`../papers/`](../papers/), which now bundles all 25 primary and companion manuscripts.)*

### 1.1 Single-Scale GGA Incompatibility ([`../papers/gradient.pdf`](../papers/gradient.pdf) Theorem 1 & Proposition 4; [`../papers/neutral.pdf`](../papers/neutral.pdf) Theorem 1)

- Under periodic scaling $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ on a positive $C^2$ periodic profile $n$ bounded away from zero, second-order density-response perturbation theory around the uniform electron gas yields the second-order exchange gradient expansion with $\mu_{\mathrm{GE2}} = \frac{10}{81}$ (Antoniewicz & Kleinman, *Phys. Rev. B* **31**, 6779–6781, 1985; Svendsen & von Barth, *Phys. Rev. B* **54**, 17402–17413, 1996; Perdew et al., *Phys. Rev. Lett.* **100**, 136406, 2008):
  $$E_X^{\mathrm{exact}}[n_\zeta] - E_X^{\mathrm{LDA}}[n_\zeta] = \Delta E_X^{\mathrm{GE2}}[n_\zeta] + o(\zeta), \qquad \Delta E_X^{\mathrm{GE2}}[n_\zeta] := -\zeta\int_\Omega \frac{k(\mathbf{u})^4}{4\pi^3}\,\frac{10}{81}\,s[n](\mathbf{u})^2\,d^3u.$$
  *(Note: Because this exact-exchange periodic asymptotic is taken from the perturbative DFT literature and is not proved as a theorem in our manuscripts, every statement below comparing against $E_X^{\mathrm{exact}}[n_\zeta]$ in the periodic limit — namely $R_X^{\mathrm{per}}(\zeta) \to 1$ and fixing $\mu = \frac{10}{81}$ from $R_X^{\mathrm{per}}(\zeta) \to 1$ in the GGA obstruction — is explicitly **conditional** on this second-order exchange gradient expansion.)*
- On the rotationally and spin-averaged interacting neutral-atom ground-state density $n_Z$ ($N = Z \to \infty$), `Theorem 1` of [`../papers/gradient.pdf`](../papers/gradient.pdf) establishes — conditionally upon the one-body screened rHF and excitation-budget inputs stated in `gradient.pdf` Section 2, whose companion proof drafts [`../papers/hartree.pdf`](../papers/hartree.pdf), [`../papers/correlation.pdf`](../papers/correlation.pdf), [`../papers/screen.pdf`](../papers/screen.pdf), [`../papers/frontier.pdf`](../papers/frontier.pdf), and [`../papers/finite.pdf`](../papers/finite.pdf) are all bundled in [`../papers/`](../papers/) — that **any** bounded continuous GGA enhancement $F(s) = 1 + \mu s^2 + O(s^{2+\nu})$ satisfies
  $$E_{x,F}[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{3\mu}{4\pi^2}\,Z\ln Z - C_F^{\mathrm{GGA}}\,Z + o(Z)$$
  (while `Proposition 4` of `gradient.pdf` derives the corresponding two-term limit for spin-unpolarized PBE-form correlation on $n_Z$).
- Meanwhile, the self-contained 53-page manuscript [`../papers/neutral.pdf`](../papers/neutral.pdf) (`Theorem 1`) proves **unconditionally** that the fixed-$Z$ ensemble constrained-search Kohn–Sham exchange functional $E_x[n_Z] = \partial_{\lambda,+}F_\lambda[n_Z]\big|_{\lambda=0} - J(n_Z)$ satisfies
  $$E_x[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{17}{108\pi^2}\,Z\ln Z + o(Z\ln Z)$$
  (extended to $-\frac{17}{108\pi^2}Z\ln Z - \frac{C_*}{\pi^2}Z + o(Z)$ with $C_* \approx 1.273734$ in [`../papers/transfer.pdf`](../papers/transfer.pdf) `Theorem 1`, [`../papers/finite.pdf`](../papers/finite.pdf) `Theorem 1`, and [`../papers/scott.pdf`](../papers/scott.pdf) `Theorem 1`, also bundled in `../papers/`).

Conditional on the periodic second-order exchange gradient expansion above ($\mu_{\mathrm{GE2}} = \frac{10}{81}$, Antoniewicz & Kleinman 1985; Svendsen & von Barth 1996), achieving $R_X^{\mathrm{per}}(\zeta) \to 1$ in the periodic limit forces $\mu = \frac{10}{81}$ (giving $-\frac{5}{54\pi^2}Z\ln Z$ on neutral atoms), whereas matching exact ensemble neutral-atom exchange requires $\mu = \frac{17}{81}$ (and the earlier $-\frac{1}{4\pi^2}Z\ln Z$ conjecture of Argaman et al., 2022 would require $\mu = \frac{1}{3}$).

### 1.2 Exact Non-Identifiability from Finite Benchmarks ([`../papers/design.pdf`](../papers/design.pdf) Theorem 5 & Corollary 9 — Unconditional)

Using the scale-invariant nonlocal charge counter
$$\mathcal{N}[n](\mathbf{x}) = \int_{\mathbb{R}^3}\frac{n(\mathbf{y})\,d^3y}{\big(1 + k(\mathbf{x})^2 a(\mathbf{x})|\mathbf{x}-\mathbf{y}|^2\big)^2}$$
($\mathcal{N}[n](\mathbf{x}) \le \int n$ on isolated systems, $\mathcal{N} \equiv \frac{8}{3}$ on the uniform electron gas, $\mathcal{N} \to \infty$ in the outer Scott core of $n_Z$ as $Z\to\infty$), `Theorem 5` and `Corollary 9` of [`../papers/design.pdf`](../papers/design.pdf) prove **unconditionally** that for any finite particle-number cutoff $N_0 < \infty$, any finite list of smooth positive periodic densities, any $\eta > 0$, and any $C_0 \in \mathbb{R}$, there exists a smooth, translation/rotation/scale-invariant, size-consistent exchange functional bounded in $[1, 1+\kappa]$ that agrees *identically* with PBEsol exchange on every density of mass $\le N_0$ and neighborhoods of all prescribed periodic crystals, recovers $\mu = \frac{10}{81}$ in the slowly varying periodic limit, yet produces $E_x[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{Z}{\pi^2}\big(\frac{4\eta}{3}\ln Z + C_0 + o(1)\big)$ as $Z\to\infty$.

---

## 2. Explicit Pure-Density Two-Scale Exchange Construction

Unlike earlier `PC-7046` partial result [`#10144`](https://github.com/OpenRSI-Foundation/physics-commons/issues/10144) — which inverts $v_{\mathrm{TF}}[n] = -\frac{1}{2}(3\pi^2 n)^{2/3}$ and solves an auxiliary Schrödinger eigenvalue problem for Kohn–Sham orbitals — we construct an **explicit pure-density functional** requiring **no potential inversion, no auxiliary eigensolver, and no nuclear coordinates**.

For $\alpha(\mathbf{x}) > 0$ and $j \in \{2, 3\}$, define
$$W_j^\alpha f(\mathbf{x}) = \frac{\alpha(\mathbf{x})^3}{\pi^2}\int_{\mathbb{R}^3}\frac{f(\mathbf{y})\,d^3y}{\big(1 + \alpha(\mathbf{x})^2|\mathbf{x}-\mathbf{y}|^2\big)^j}, \qquad W_2^\alpha 1 \equiv 1,$$
and at $\alpha = k = (3\pi^2 n)^{1/3}$,
$$M = \frac{W_2^k n}{n}, \qquad b = \frac{2M}{1+M}, \qquad S = (nb)^8 \in L^1(\mathbb{R}^3) \text{ for }\sqrt{n}\in H^1(\mathbb{R}^3),$$
$$B = \frac{W_2^k S}{n^8}, \qquad a = \frac{W_3^k S}{W_2^k S} \in (0, 1], \qquad z_a = \frac{1-a}{a}, \qquad v = \big(B^{1/8} - 1\big)_+, \qquad g = \frac{v^4}{v^4 + c^4} \quad (c = 1).$$

1. **Baseline single-ratio (`F_\eta`) and unprotected two-scale (`D` = $F_{\eta,0,0}$) functionals (`design.pdf` Eqs. `(2.2)`, `(3.1)` — Unconditional periodic GE2 & atomic proofs; conditional $R_X^{\mathrm{per}} \to 1$):**
   $$F_\eta = 1 + (1-g)\frac{\mu s^2}{1 + \mu s^2/\kappa} + g\frac{\eta a}{1 - a + \eta a/\kappa}, \qquad \mu = \frac{10}{81},\quad \kappa = 0.804.$$
   By `design.pdf` `Proposition 1`, `Theorem 2`, `Theorem 6`, and `Proposition 10` ($p = 0$), together with `neutral.pdf` `Theorem 1`, both $F_{17/144}$ and `D` ($\eta = \frac{17}{144}$) satisfy $F[n_\delta] = 1 + \frac{10}{81}s^2 + O(\delta^4)$ (hence $(E_x^{\mathrm{approx}}[n_\zeta] - E_x^{\mathrm{LDA}}[n_\zeta])/\Delta E_X^{\mathrm{GE2}}[n_\zeta] \to 1$) and **$R_X^{\mathrm{atom}}(Z) \to 1$ unconditionally** (with no inputs outside `design.pdf` and `neutral.pdf`), and therefore satisfy **$R_X^{\mathrm{per}}(\zeta) \to 1$ conditionally** upon the second-order gradient expansion $E_X^{\mathrm{exact}}[n_\zeta] - E_X^{\mathrm{LDA}}[n_\zeta] = \Delta E_X^{\mathrm{GE2}}[n_\zeta] + o(\zeta)$ (Antoniewicz & Kleinman 1985; Svendsen & von Barth 1996).

2. **Gradient-guarded and concentration-weighted two-scale functionals (`Y` = $F_{\eta,4,t}$ and `B`, `design.pdf` Eqs. `(7.1)`, `(8.1)`, Proposition 10 at $p = 4$):**
   With $q = \frac{W_2^{k/(4\pi)} n}{W_2^{k/(2\pi)} n} \in [\frac{1}{8}, 2]$, $\lambda = \frac{(1-q)_+^4}{(1-q)_+^4 + q^4}$, $W = e^{-(4\pi^2/z_a)^2}$, $g_p = \frac{g}{1 + (p s^4 z_a)^2}$ ($p = 4$), $T_{\eta,t} = T_\eta + (\kappa - T_\eta)\frac{t a^2 W}{1 + t a^2 W}$, and $F_{\mathrm{B}} = \theta(q)F_{\mathrm{D}} + [1-\theta(q)]F_{\eta,4,t}$ ($\theta(q) = \frac{1}{2}(1-\lambda)^4$), `Proposition 1` proves $F[n_\delta] = 1 + \frac{10}{81}s^2 + O(\delta^4)$ **unconditionally** for `Y` and `B` (giving **$R_X^{\mathrm{per}}(\zeta) \to 1$ conditionally** upon the $\mu_{\mathrm{GE2}} = \frac{10}{81}$ exact-exchange gradient expansion), while `Proposition 10` ($p = 4$) proves their two-term neutral-atom asymptotics (and hence $R_X^{\mathrm{atom}}(Z) \to 1$ at $\eta = \frac{17}{144}$, with $t = 59.03$ calibrating $C_Y = 1.27399$ and $C_B = 0.87654$) using the density-gradient bounds of `gradient.pdf` (whose companion drafts are all bundled in `../papers/`).

---

## 3. Master Audit Table of Theorems, Dependency Tier, and Verification (`verify.py`)

| Result | Compiled PDF & Exact Theorem Number | Dependency Tier | Deterministic Check (`verify.py`) |
|---|---|---|---|
| Scaling, Lieb–Oxford, periodic GE2 $F[n_\delta]=1+\frac{10}{81}s^2+O(\delta^4)$, and **$R_X^{\mathrm{per}}(\zeta) \to 1$** (`F_\eta`, `D`, `Y`, `B`) | `design.pdf` **Proposition 1** | Scaling, bounds & GE2 ratio **unconditional**; **$R_X^{\mathrm{per}} \to 1$ conditional** on periodic exact-exchange GE2 ($\mu_{\mathrm{GE2}}=10/81$, Antoniewicz & Kleinman 1985; Svendsen & von Barth 1996) | Stages 1–2 (`< 10^{-11}` scaling; 3D FFT GE2 ratio $R_X^{\mathrm{GE2}}(512) = 1.000003$) |
| Finite-benchmark non-identifiability ($Z\ln Z$ & $Z$) | `design.pdf` **Theorem 5 & Corollary 9** | **Unconditional** (single file) | Stage 6 ($\mathcal{N}_{\mathrm{UEG}} = 8/3$; `Vb` control matches `B`/`Y` on W4-11) |
| Two-term atomic exchange of `F_\eta` & `D` ($p=0$) + **$R_X^{\mathrm{atom}}(Z) \to 1$** | `design.pdf` **Theorems 2 & 6, Prop. 10 ($p=0$)** + `neutral.pdf` **Theorem 1** | **Unconditional** (self-contained in `design.pdf` + `neutral.pdf`) | Stage 4 ($\eta = 17/144 \implies -\frac{17}{108\pi^2}Z\ln Z$) |
| Bounded GGA exchange/PBE-corr on $n_Z$, GGA obstruction ($\mu = 17/81$ vs. $10/81$), and `Y`/`B` ($p=4$) atomic two-term limit | `gradient.pdf` **Theorem 1 & Prop. 4**; `design.pdf` **Prop. 10 ($p=4$)**; `transfer.pdf` **Theorem 1** | **Modular** (companion drafts **all bundled in `papers/`**); fixing $\mu = 10/81$ from $R_X^{\mathrm{per}} \to 1$ additionally **conditional** on periodic exact-exchange GE2 | Stage 4 ($C_Y = 1.27399$, $C_B = 0.87654$ reproduced from `mix_constant.py`) |
| General multicenter molecule/ion $O(\zeta^{5/3-1/60})$ bound | `molecular.pdf` **Theorem 1** | **Unconditional** (single file) | Stages 3 & 6 (140 W4-11 molecules & 20 solids SCF) |
| Two-term atomic local correlation on $n_Z$ & $Z\ln Z$ cancellation | `design.pdf` **Proposition 11** (unconditional); `logcorr.pdf` **Theorem 1** (modular, companions bundled) | Local formula **unconditional**; $E_c - E_c^{\mathrm{LDA}} = o(Z\ln Z)$ **modular**; linear $O(Z)$ difference **conjectural** | Documented in Sec. 4 below |
| Finite-$Z$ radial existence & orbital-minimization preservation | `minimum.pdf` **Theorem 1** (unconditional); `working.pdf` **Theorem 1** & `minimum.pdf` **Theorem 2, Cor. 3** (**conditional**) | **Conditional** on stated 1-body rHF spectral inputs (and unbundled `constant`/`relax` for `minimum.pdf` Thm. 2) | Stage 5 (`var_radial.py` on Ne + 16 radial SCF runs up to $Z = 64{,}000$) |

---

## 4. Remaining Open Problems for a Full Solution of `PC-7046`

1. **Multicenter heteronuclear exchange ratio ($R_X(\zeta) \to 1$ for $M \ge 2$ unequal nuclear charges $Z_1 \neq Z_2$):** Designing a pure-density multi-core localization mechanism that yields $\sum_{A=1}^M Z_A \ln\zeta$ additively across unequal nuclei in a single connected molecule without suppressing lighter cores via $\phi_p$ remains open.
2. **Simultaneous beyond-LDA correlation functional ($R_C(\zeta) \to 1$):** Under periodic scaling $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$, $t[n_\zeta](\mathbf{r}) = t[n](\zeta^{1/3}\mathbf{r})$ remains $O(1)$, whereas in neutral atoms the $-\frac{2(1-\ln 2)}{3\pi^2}Z\ln Z$ term cancels between `logcorr.pdf` `Theorem 1` and `design.pdf` `Proposition 11` ($E_c[n_Z] - E_c^{\mathrm{LDA}}[n_Z] = o(Z\ln Z)$). Establishing the conjectured $O(Z)$ linear difference for $E_c^{\mathrm{exact}}[n_\zeta] - E_c^{\mathrm{LDA}}[n_\zeta]$ in atoms/molecules and proving that one explicit pure-density correlation functional achieves $R_C(\zeta) \to 1$ across both regimes simultaneously remain open.

---

## 5. Key Periodic Gradient-Expansion References

- P. R. Antoniewicz and L. Kleinman, *Kohn-Sham exchange potential exact to first order in $\rho(\mathbf{K})/\rho_0$*, *Phys. Rev. B* **31**, 6779–6781 (1985), [`doi:10.1103/PhysRevB.31.6779`](https://doi.org/10.1103/PhysRevB.31.6779).
- P. S. Svendsen and U. von Barth, *Gradient expansion of the exchange energy from second-order density response theory*, *Phys. Rev. B* **54**, 17402–17413 (1996), [`doi:10.1103/PhysRevB.54.17402`](https://doi.org/10.1103/PhysRevB.54.17402).
- J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, and K. Burke, *Restoring the Density-Gradient Expansion for Exchange in Solids and Surfaces*, *Phys. Rev. Lett.* **100**, 136406 (2008), [`doi:10.1103/PhysRevLett.100.136406`](https://doi.org/10.1103/PhysRevLett.100.136406).
