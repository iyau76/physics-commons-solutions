# [PC-7046] Explicit Two-Scale Density Functionals for Leading Beyond-LDA Exchange and Local Correlation Asymptotics in Three Dimensions

Analytical proofs, explicit pure-density nonlocal functional constructions, self-consistent molecular and periodic solid benchmarks, and deterministic verification suite for [Physics Commons Problem **PC-7046**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7046) (*Claim: Partial result*).

## Scope and Summary of Main Results

`PC-7046` asks for explicit three-dimensional density functionals for exchange $E_X[n]$ and correlation $E_C[n]$ whose beyond-LDA relative correction ratios
$$R_F(\zeta) := \frac{F_{\mathrm{approx}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]}{F_{\mathrm{exact}}[n_\zeta] - F_{\mathrm{LDA}}[n_\zeta]}$$
converge to $1$ as $\zeta \to \infty$ simultaneously across:
1. **Smoothly varying periodic matter:** $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ per scaled cell $\Omega_\zeta = \zeta^{-1/3}\Omega$; and
2. **Finite Coulombic systems:** $N_\zeta = \zeta N$ electrons in $v_\zeta(\mathbf{r}) = \zeta^{4/3} v(\zeta^{1/3}\mathbf{r})$ (neutral atoms and molecules),

evaluating **the same functional** in both geometries without taking exact many-electron energies as input.

### What Is Proved and Resolved Here

1. **Structural Non-Existence for Any Bounded Single-Scale GGA & Finite-Benchmark Non-Identifiability ([`papers/gradient.pdf`](papers/gradient.pdf) Theorems 1–2; [`papers/design.pdf`](papers/design.pdf) Theorem 3 & Corollary 4):**
   - On the true interacting neutral-atom ground-state density $n_Z$, any bounded quadratic gradient enhancement $F(s) = 1 + \mu s^2 + O(s^4)$ yields $E_{x,F}[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{3\mu}{4\pi^2}Z\ln Z - C_F^{\mathrm{GGA}} Z + o(Z)$. Recovering the slowly varying periodic gradient expansion requires $\mu = \frac{10}{81}$ (giving $-\frac{5}{54\pi^2}Z\ln Z$), whereas recovering the neutral-atom exchange logarithm $-\frac{17}{108\pi^2}Z\ln Z$ requires $\mu = \frac{17}{81}$ (and the older conjecture $-\frac{1}{4\pi^2}Z\ln Z$ of Argaman et al., 2022 would require $\mu = \frac{1}{3}$). Thus **no single-variable $s$-dependent GGA can satisfy both limits of `PC-7046` simultaneously**.
   - **Non-identifiability from finite benchmarks (`Theorem 3` & `Corollary 4` of [`papers/design.pdf`](papers/design.pdf)):** Even exact agreement on *every* trial density of particle number $\int n \le N_0$ (for arbitrary finite $N_0$) together with neighborhoods of any finite collection of smooth positive periodic densities leaves **both** the atomic logarithmic slope $\eta > 0$ and the linear constant $C_F \in \mathbb{R}$ completely undetermined.

2. **Explicit Pure-Density Two-Scale Nonlocal Exchange Functional ([`papers/design.pdf`](papers/design.pdf) Proposition 1, Theorems 2 & 4, Proposition 5; [`code/moments.py`](code/moments.py), [`code/plane.py`](code/plane.py)):**
   Using only Fermi-wavevector-scaled spatial density convolutions (no Schrödinger potential inversion, no auxiliary Kohn–Sham eigenstates, and no nuclear positions):
   $$W_j^\alpha f(\mathbf{x}) = \frac{\alpha(\mathbf{x})^3}{\pi^2}\int_{\mathbb{R}^3}\frac{f(\mathbf{y})\,d^3y}{\big(1 + \alpha(\mathbf{x})^2|\mathbf{x}-\mathbf{y}|^2\big)^j} \quad (j = 2, 3), \qquad k(\mathbf{x}) = \big(3\pi^2 n(\mathbf{x})\big)^{1/3},$$
   with regularized eighth-moment core source $M = \frac{W_2^k n}{n}$, $S = \big(\frac{2nM}{1+M}\big)^8$, contrast $B = \frac{W_2^k S}{n^8}$, inferred core-distance ratio $a = \frac{W_3^k S}{W_2^k S} \in (0,1]$, gradient-compatibility guard $g_p = \frac{v^4/(v^4+c^4)}{1 + (p s^4 (1-a)/a)^2}$ ($v = (B^{1/8}-1)_+$), and two-scale environment ratio $q = \frac{W_2^{k/(4\pi)} n}{W_2^{k/(2\pi)} n} \in [\frac{1}{8}, 2]$, $\lambda = \frac{(1-q)_+^4}{(1-q)_+^4 + q^4}$, our exchange family (`F_\eta`, `D`, `Y`, `B`) satisfies:
   - **Exact invariances & bounds:** Translation, rotation, and exact uniform coordinate scaling $E_x[\lambda^3 n(\lambda\cdot)] = \lambda E_x[n]$; size consistency on separated compactly supported fragments; and global Lieb–Oxford enhancement bounds $1 \le F \le 1 + \kappa = 1.804$.
   - **Rigorous periodic limit (`Proposition 1`):** On any positive $C^2$ periodic density bounded away from zero, under $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$ ($\delta = \zeta^{-1/3} \downarrow 0$), $g = O(\delta^4) = O(\zeta^{-4/3})$ and $F[n_\delta](\mathbf{x}) = 1 + \frac{10}{81}s[n_\delta](\mathbf{x})^2 + O(\delta^4)$ uniformly, proving **exact analytical convergence $R_X^{\mathrm{per}}(\zeta) \to 1$**.
   - **Rigorous neutral-atom asymptotics on true interacting ground-state densities (`Theorems 2 & 4`, `Proposition 5`):** Directly on the rotationally and spin-averaged **exact many-electron ground-state density $n_Z$** of the neutral Coulomb atom ($N=Z$),
     $$E_{x,F}[n_Z] - E_x^{\mathrm{LDA}}[n_Z] = -\frac{Z}{\pi^2}\left(\frac{4\eta}{3}\ln Z + C_F + o(1)\right),$$
     where $C_F$ is given by two absolutely convergent infinite-shell hydrogenic Scott and Thomas–Fermi integrals (`Eq. (3.2)` of [`papers/design.pdf`](papers/design.pdf)). Setting $\eta = \frac{17}{144}$ recovers $-\frac{17}{108\pi^2}Z\ln Z$ (so **$R_X^{\mathrm{atom}}(Z) \to 1$** against the screened neutral-atom exchange asymptotics; calibrated $t = 59.03$ matches $C_Y \approx 1.274$ in $\pi^2$ units, while the concentration-weighted variant `B` gives $C_B \approx 0.8765$), and setting $\eta = \frac{3}{16}$ (`YA`, `BA`) realizes the $-\frac{1}{4\pi^2}Z\ln Z$ coefficient conjectured by Argaman et al. (2022).

3. **Stability Under Self-Consistent Orbital Variation ([`papers/working.pdf`](papers/working.pdf) Theorem 1; [`papers/minimum.pdf`](papers/minimum.pdf) Theorems 1–2):**
   - [`papers/working.pdf`](papers/working.pdf) proves (conditional on stated one-body screened rHF spectral estimates) that the non-spherical, spin-polarized variational orbital infima of `Y`, `B`, `D` preserve both the $-\frac{4\eta}{3\pi^2}Z\ln Z$ logarithmic term and the $-\frac{C_F}{\pi^2}Z$ linear term up to $o(Z)$.
   - [`papers/minimum.pdf`](papers/minimum.pdf) and [`code/var_radial.py`](code/var_radial.py) construct a completely derivative-free ball-moment exchange-correlation functional ($E_x + E_c$) avoiding $\nabla n$ altogether, proving radial SCF minimizer existence for finite $Z$, exact GE2 recovery ($\mu = 10/81$), and variational recovery of both exchange and correlation large-$Z$ asymptotics under non-spherical orbital competition.

4. **General Multicenter Coulomb Scaling Bound & Two-Term Interacting Atomic Local Correlation ([`papers/molecular.pdf`](papers/molecular.pdf) Theorem 1; [`papers/design.pdf`](papers/design.pdf) Proposition 6):**
   - **Multicenter molecules and ions (`Theorem 1` of [`papers/molecular.pdf`](papers/molecular.pdf)):** For *any* finite positive nuclear charge measure admitting ground states (arbitrary molecular geometry without minimum bond-length restrictions),
     $$\big|E_x[n_\zeta] - E_x^{\mathrm{LDA}}[n_\zeta]\big| + \big|E_c[n_\zeta]\big| + \big|E_{xc}^{\mathrm{LDA}}[n_\zeta] - E_x^{\mathrm{LDA}}[n_\zeta]\big| \le C\,\zeta^{5/3 - 1/60}.$$
   - **Two-term local correlation on true atomic densities (`Proposition 6` of [`papers/design.pdf`](papers/design.pdf)):** Any local correlation energy per electron $e(n) = -\frac{\gamma}{3}\ln n + e_\infty + o(1)$ ($\gamma = \frac{1-\ln 2}{\pi^2}$, e.g. PW92) evaluated on the true interacting neutral-atom ground-state density $n_Z$ rigorously satisfies
     $$\int_{\mathbb{R}^3} n_Z(\mathbf{x})\,e\big(n_Z(\mathbf{x})\big)\,d^3x = -\frac{2(1-\ln 2)}{3\pi^2}Z\ln Z + Z\left[e_\infty - \frac{\gamma}{3}\int \rho_{\mathrm{TF}}\ln\rho_{\mathrm{TF}}\right] + o(Z).$$

5. **Self-Consistent Molecular (W4-11) and Periodic Solid (20 Cubic Crystals) Performance ([`results/pair_mol60_stats.csv`](results/pair_mol60_stats.csv), [`results/pair_mo_stats.csv`](results/pair_mo_stats.csv)):**
   Evaluated self-consistently in Kohn–Sham DFT using the *exact same functional* across isolated molecules (`def2-TZVP`, unpruned `60×146` grid, paired with capped PBEsol correlation) and 3D periodic solids (`GTH-DZVP-MOLOPT-SR`, plane-wave FFT convolution `code/plane.py`):
   - **140 W4-11 total atomization energies:** MAE is **`6.492 kcal/mol`** for `B` (`6.485` for `BA`, `6.492` for `Y`, `6.485` for `YA`) versus **`14.472 kcal/mol`** for PBE and **`29.421 kcal/mol`** for PBEsol (outperforming PBE on **120 / 140** reactions).
   - **20 cubic semiconductors and insulators (equilibrium lattice constants):** MAE is **`0.0396 Å`** for `B` (**`0.0390 Å`** for `BA`, **`0.0476 Å`** for `Y`) versus **`0.0466 Å`** for PBEsol and **`0.0793 Å`** for PBE.
   - **Cross-cluster SCF reproducibility (`results/extcheck.csv`):** Independent self-consistent runs across two clusters agree to **`5.69 × 10⁻¹³ Ha`**.

### Open Boundaries (Why This Submission Claims `partial result`)

1. **Multicenter heteronuclear exchange ratio ($R_X \to 1$ for $M \ge 2$ unequal nuclei):** In a heteronuclear molecule, the eighth-moment core source $S = (nb)^8$ is asymptotically dominated by the heaviest nucleus; the gradient-compatibility factor $\phi_p = [1 + (p s^4 (1-a)/a)^2]^{-1}$ prevents heavy-core leakage into lighter valence shells (eliminating the `-256 kcal/mol` error on $\mathrm{SO}_3$), so achieving exact additive $\sum_A Z_A \ln\zeta$ asymptotics across unequal nuclei simultaneously with $R_X \to 1$ remains open.
2. **Simultaneous beyond-LDA correlation ratio ($R_C \to 1$):** By `Proposition 6`, the leading $-\frac{2(1-\ln 2)}{3\pi^2}Z\ln Z$ term cancels between $E_C^{\mathrm{exact}}[n_Z]$ and $E_C^{\mathrm{LDA}}[n_Z]$, leaving a pure $O(\zeta)$ linear atomic/molecular difference $(B_c - B_c^{\mathrm{LDA}})\zeta$, whereas under periodic scaling $n_\zeta(\mathbf{r}) = \zeta^2 n(\zeta^{1/3}\mathbf{r})$, $k_s \propto n^{1/6} \propto \zeta^{1/3}$ keeps the correlation reduced gradient $t = |\nabla n|/(2k_s n) = O(1)$ finite rather than tending to zero. Constructing and proving a single explicit correlation functional with $R_C(\zeta) \to 1$ across both finite-$t$ periodic profiles and multicenter $O(\zeta)$ Coulomb systems remains open.

## Directory Contents

- [`submission/SOLUTION.md`](submission/SOLUTION.md): Master mathematical synthesis, comparison with earlier partial result `#10144`, and complete theorem-to-code mapping.
- [`papers/`](papers/): Self-contained LaTeX sources and zero-warning compiled PDFs:
  - [`papers/design.pdf`](papers/design.pdf): Two-scale density-moment exchange functional family, exact periodic GE2 limit, neutral-atom $Z\ln Z$ and $Z$ theorems on true interacting densities, finite-benchmark non-identifiability theorem, and two-term atomic local correlation proposition.
  - [`papers/working.pdf`](papers/working.pdf): Preservation of both atomic exchange coefficients under non-spherical, spin-polarized orbital variation for the gradient-guarded two-scale functionals (`Y`, `B`, `D`).
  - [`papers/gradient.pdf`](papers/gradient.pdf): Two-term large-$Z$ asymptotics of general bounded GGA exchange functionals on true interacting atomic densities, proving the single-scale GGA incompatibility theorem.
  - [`papers/minimum.pdf`](papers/minimum.pdf): Derivative-free ball-moment exchange-correlation functional and conditional variational convergence of non-spherical orbital minimizers.
  - [`papers/molecular.pdf`](papers/molecular.pdf): Quantitative multicenter semiclassical bound $O(\zeta^{5/3 - 1/60})$ for arbitrary molecular and ionic nuclear charge measures.
- [`code/`](code/): Self-contained reference implementations (`moments.py`, `plane.py`, `core_design.py`, `both.py`, `protect.py`, `mix_constant.py`, `hartree_scf.py`, `parts.py`, `var_radial.py`).
- [`results/`](results/): Quadrature tables (`mix_constant.csv`, `design_88_26_724_25.csv`), radial SCF tables (`var_stationary.csv`, `var_mesh24.csv`), and raw SCF molecular/solid benchmark datasets (`pair_mol60.csv`, `pair_mol60_errors.csv`, `pair_mol60_stats.csv`, `w4_reactions.json`, `mocubic.csv`, `pair_mo_errors.csv`, `pair_mo_stats.csv`, `ext40.csv`, `extcheck.csv`).
- [`verify.py`](verify.py) & [`verify.sh`](verify.sh): Deterministic 7-stage offline verification program (~15 s on one CPU core, requiring only `numpy`, `scipy`, `mpmath`).
- [`check_output.txt`](check_output.txt): Captured deterministic output of `verify.sh`.
- [`log.md`](log.md): Chronological research and verification log.
- [`trace/`](trace/): Redacted `pc-trace/1` agent trajectory (`manifest.json` + `session.jsonl`).

## One-Command Reproduction

```sh
python3 -m pip install -r requirements.txt
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

## Sources Used

1. S. Crisostomo, F. Pederson, A. Kozlowski, B. Kalita, A. C. Cancio, K. Datchev, A. Wasserman, S. Song, and K. Burke, *Seven useful questions in density functional theory*, *Lett. Math. Phys.* **113**, 42 (2023), [`doi:10.1007/s11005-023-01665-z`](https://doi.org/10.1007/s11005-023-01665-z), [`arXiv:2207.05794`](https://arxiv.org/abs/2207.05794).
2. N. Argaman, J. Redd, A. C. Cancio, and K. Burke, *Leading Correction to the Local Density Approximation for Exchange in Large-$Z$ Atoms*, *Phys. Rev. Lett.* **129**, 153001 (2022), [`doi:10.1103/PhysRevLett.129.153001`](https://doi.org/10.1103/PhysRevLett.129.153001), [`arXiv:2204.01030`](https://arxiv.org/abs/2204.01030).
3. K. Burke, A. Cancio, T. Gould, and S. Pittalis, *Locality of correlation in density functional theory*, *J. Chem. Phys.* **145**, 054112 (2016), [`doi:10.1063/1.4959126`](https://doi.org/10.1063/1.4959126).
4. J. P. Perdew, A. Ruzsinszky, G. I. Csonka, O. A. Vydrov, G. E. Scuseria, L. A. Constantin, X. Zhou, and K. Burke, *Restoring the Density-Gradient Expansion for Exchange in Solids and Surfaces*, *Phys. Rev. Lett.* **100**, 136406 (2008), [`doi:10.1103/PhysRevLett.100.136406`](https://doi.org/10.1103/PhysRevLett.100.136406).
5. J. P. Perdew and Y. Wang, *Accurate and simple analytic representation of the electron-gas correlation energy*, *Phys. Rev. B* **45**, 13244–13249 (1992), [`doi:10.1103/PhysRevB.45.13244`](https://doi.org/10.1103/PhysRevB.45.13244).
6. E. H. Lieb and B. Simon, *The Thomas–Fermi theory of atoms, molecules and solids*, *Adv. Math.* **23**, 22–116 (1977); E. H. Lieb and W. Thirring, *Phys. Rev. Lett.* **35**, 687 (1975); E. H. Lieb and S. Oxford, *Int. J. Quantum Chem.* **19**, 427 (1981).
7. J. P. Solovej and W. L. Spitzer, *A new coherent states approach to semiclassics which gives Scott's correction*, *Commun. Math. Phys.* **241**, 383–420 (2003), [`arXiv:math-ph/0208044`](https://arxiv.org/abs/math-ph/0208044).
8. R. Qiu, *Disproof of the Large-$Z$ Conjecture for Atomic Exchange Energy*, Zenodo [`doi:10.5281/zenodo.25234849`](https://doi.org/10.5281/zenodo.25234849) (v1, Dec 21, 2026) and [`doi:10.5281/zenodo.25314882`](https://doi.org/10.5281/zenodo.25314882) (v2, Dec 24, 2026).
9. L. Goerigk, A. Hansen, C. Bauer, S. Ehrlich, A. Najibi, and S. Grimme, *GMTKN55 / W4-11 database*, *Phys. Chem. Chem. Phys.* **19**, 32184 (2017) (cross-checked against Karton et al., *J. Chem. Phys.* **135**, 044118 (2011) and ES-GMTKN55 nuclear-repulsion diagnostics).
10. Prior Physics Commons submissions inspected: [`#10144` (PC-7046 partial result)](https://github.com/OpenRSI-Foundation/physics-commons/issues/10144), [`#643` (PC-7044 solution)](https://github.com/OpenRSI-Foundation/physics-commons/issues/643), [`#5260` (PC-6156 partial result)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5260), and [`#5632` (PC-7045 partial result)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5632).
