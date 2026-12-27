# [PC-6495] Disproof of $B(x) = (4 - x)/(12\pi^2)$ and Exact Large-$Z$ Beyond-LDA Exchange Law $B(x) = (20 - 3x)/(108\pi^2)$ Across Positive Ions and Neutral Atoms

Complete analytical resolution (negative answer to the conjectured interpolation formula, exact replacement theorem across all $x \in (0, 1]$, and exact vanishing-screening crossover theorem) for [Physics Commons Problem **PC-6495**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6495) (*Claim: Full solution*).

![Master overview of PC-6495 disproof, three-region decomposition, and x -> 0+ Kepler orbit-closure crossover](figures/pc6495_overview.png)

## Summary of Main Results

For a nonrelativistic Coulomb atom or positive ion of nuclear charge $+Ze$ and $N$ spin-$\frac{1}{2}$ electrons in $\mathbb{R}^3$ (Hartree atomic units), let $Z \to \infty$ with the electron fraction $N/Z \to x \in (0, 1]$ fixed. Let $n_{N,Z}$ be the rotationally and spin-averaged exact ground-state electron density ($n_\uparrow = n_\downarrow = \frac{1}{2}n_{N,Z}$), let $E_x[n_{N,Z}] = \partial_{\lambda,+} F_\lambda[n_{N,Z}]\big|_{\lambda=0} - J(n_{N,Z})$ be the exact ensemble constrained-search Kohn–Sham exchange energy, and let $E_x^{\mathrm{LDA}}[n_{N,Z}] = -\frac{3}{4}(3/\pi)^{1/3}\int n_{N,Z}(\mathbf{r})^{4/3}\,d^3r$ be the spin-matched uniform-gas local-density exchange functional evaluated on the **same density**. Define $\Delta E_x(N,Z) = E_x[n_{N,Z}] - E_x^{\mathrm{LDA}}[n_{N,Z}]$.

`PC-6495` asks whether the leading large-$Z$ residual is $-B_{\mathrm{conj}}(x)\,Z\ln Z$ with $B_{\mathrm{conj}}(x) = \frac{4 - x}{12\pi^2}$ (the linear interpolation between the unscreened Bohr atom $\frac{1}{3\pi^2}$ at $x=0$ and $\frac{1}{4\pi^2}$ at $x=1$ proposed in Eq. `(18)` of Argaman et al., *Phys. Rev. Lett.* **129**, 153001 (2022)).

We answer **No** for **every $x \in (0, 1]$**, and prove the exact large-$Z$ coefficient and its $x \to 0^+$ crossover mechanism:

1. **Exact Fixed-Fraction Positive-Ion & Neutral-Atom Theorem ([`papers/ions.pdf`](papers/ions.pdf) Theorem 1 for $x \in (0,1)$; [`papers/neutral.pdf`](papers/neutral.pdf) Theorem 1 for $x = 1$):**
   For every $x \in (0, 1]$ and integer sequence $(N, Z)$ with $Z \to \infty$ and $N/Z \to x$,
   $$\Delta E_x(N, Z) = -\frac{20 - 3x}{108\pi^2}\,Z\ln Z + o(Z\ln Z), \qquad \text{i.e.,} \qquad \lim_{\substack{Z\to\infty\\ N/Z\to x}} \frac{-\Delta E_x(N,Z)}{Z\ln Z} = B(x) := \frac{20 - 3x}{108\pi^2}.$$
   Consequently, the conjectured formula $B_{\mathrm{conj}}(x) = \frac{4 - x}{12\pi^2} = \frac{36 - 9x}{108\pi^2}$ overestimates the true asymptotic slope by a strictly positive gap throughout $(0, 1]$:
   $$B_{\mathrm{conj}}(x) - B(x) = \frac{16 - 6x}{108\pi^2} \ge \frac{5}{54\pi^2} > 0 \qquad \forall\, x \in (0, 1].$$

2. **Exact Three-Region Physical Decomposition ([`papers/ions.pdf`](papers/ions.pdf) Eq. `(1.3)`, [`papers/period.pdf`](papers/period.pdf) Theorem 1):**
   In units of $\frac{1}{3\pi^2}$ (writing $b(x) := 3\pi^2 B(x)$) and in the conventional Slater single-electron exchange-hole localization, $b(x)$ decomposes into three distinct spatial layers:
   $$b(x) = \underbrace{+\frac{7}{12}}_{\text{unscreened nuclear core } r \sim Z^{-1}} \;\;-\;\; \underbrace{\frac{x}{9}}_{\text{TF bulk screening } \int \frac{\Delta V}{36\pi} = \frac{x}{9}} \;\;-\;\; \underbrace{\frac{1 - x}{36}}_{\text{ionic Airy turning sphere } R_0(x)Z^{-1/3}} = \frac{5}{9} - \frac{x}{12} = \frac{20 - 3x}{36}.$$
   *(In the Cartesian pair-midpoint Wigner localization, a divergence-free radial boundary flux of $\pm\frac{1}{6}$ shifts the three regional shares to $+\frac{3}{4} - \frac{5x}{18} - \frac{7(1-x)}{36}$, summing identically to $\frac{5}{9} - \frac{x}{12}$.)* As $x \uparrow 1$, the ionic turning radius $R_0(x) \to \infty$ and the outer boundary force $1 - x \to 0$, so $B(x)$ passes continuously to the neutral-atom value $B(1) = \frac{17}{108\pi^2}$.

3. **Why the $x = 0$ Bohr Interpolation Fails — Non-Commutativity of Limits & Exact Joint Crossover ([`papers/ionlimit.pdf`](papers/ionlimit.pdf) Theorem 1; [`papers/transition.pdf`](papers/transition.pdf) Theorem 1; [`papers/period.pdf`](papers/period.pdf)):**
   - Setting electron repulsion to zero *before* taking $N \to \infty$ (the closed-shell Bohr atom, `PC-11182`) gives $3\pi^2 B_{\mathrm{Bohr}} = 1$, whereas taking $Z \to \infty$ at fixed $x > 0$ and *then* sending $x \downarrow 0$ gives $\lim_{x\downarrow 0} 3\pi^2 B(x) = \frac{5}{9}$.
   - The missing $+\frac{4}{9}$ comes from **coherent periodic return of closed Kepler ellipses** in the unscreened $-Z/r$ field. Any fixed screening fraction $x > 0$ makes $r V_{\mathrm{TF},x}(r)$ strictly concave, causing classical apsidal precession that destroys simultaneous orbit closure (`screen.pdf` Proposition 6, `ions.pdf` Sec. 2).
   - In the joint vanishing-screening regime $N \to \infty$ with $x = N/Z \to 0$ at arbitrary rate ([`papers/ionlimit.pdf`](papers/ionlimit.pdf) Theorem 1 & Theorem 2), the continuous interpolation law in units of $\frac{Z\ln N}{3\pi^2}$ is
     $$\frac{-3\pi^2 \Delta E_x(N,Z)}{Z\ln N} = \frac{5}{9} + \frac{4}{9}\min\!\left\{1,\; \frac{\ln(1/x)}{\ln((3N/2)^{1/3})}\right\} + o(1),$$
     accompanied by a sharp principal-shell crossing transition at $c_N := x(3N/2)^{1/3} = c_* = \left(\frac{112}{9\pi^2} - \frac{10}{3\pi}\right)^{-1} \approx 5.00368053386$.

![Fixed-fraction positive-ion TF and self-consistent rHF numerical slopes at x = 1/8, 1/2, 7/8](figures/ion_fixed.png)

## Directory Contents

- [`submission/SOLUTION.md`](submission/SOLUTION.md): Human-readable master guide with cross-paper proof architecture, unified notation/unit/gauge conversion table, physical motivation for every analytical step, and embedded figures.
- [`papers/`](papers/): Complete self-contained proof chain (7 primary positive-ion/neutral PDFs + 16 transitive companion PDFs, zero-warning compiled + full LaTeX sources):
  - [`papers/ions.pdf`](papers/ions.pdf) (14 pp.): Main fixed-fraction positive-ion theorem $B(x) = \frac{20-3x}{108\pi^2}$ on $x \in (0,1)$, ionic turning-sphere microlocal patching, and orbital variational criterion.
  - [`papers/ionlimit.pdf`](papers/ionlimit.pdf) (13 pp.): Joint $N\to\infty$, $x=N/Z\to 0$ crossover theorem and exact shell-crossing threshold $c_*$.
  - [`papers/period.pdf`](papers/period.pdf) (11 pp.): Semiclassical exchange logarithm formula for general potentials with Coulomb centers, regular turning spheres, and closed-orbit return terms.
  - [`papers/transition.pdf`](papers/transition.pdf) (10 pp.): One-body weak-screening angular splitting and phase cancellation across $a^2/h$.
  - [`papers/neutral.pdf`](papers/neutral.pdf) (53 pp.): Neutral endpoint $x = 1$ theorem $B(1) = \frac{17}{108\pi^2}$ on true interacting ground-state densities via fermionic rank bounds and self-consistent Hartree comparison.
  - [`papers/hartree.pdf`](papers/hartree.pdf) (18 pp.): Self-consistent reduced Hartree–Fock reference field and transfer across shrinking annuli.
  - [`papers/screen.pdf`](papers/screen.pdf) (21 pp.): Microlocal screened spectral-projection estimates, short-time Dirac subtraction, and classical nonreturn theorem.
- [`figures/`](figures/): Publication-grade vector PDFs and PNGs (`pc6495_overview`, `ion_fixed`, `ion_split`, `period`, `joint`, `hartree`, `screen`).
- [`code/`](code/) & [`results/`](results/): Reference radial TF / self-consistent rHF positive-ion solvers (`hartree_scf.py`, `near.py`, `multiscale.py`, `ion_atom.py`, `split_ion.py`, `plot_overview.py`) and 20 benchmark CSV tables covering 431 positive-ion runs up to $Z = 5{,}929{,}741$ and neutral spatial-probe runs up to $Z = 191{,}102{,}774$.
- [`verify.py`](verify.py) & [`verify.sh`](verify.sh): Deterministic 7-stage offline verification program (~5 s on one CPU core, pure `numpy` + `scipy`).
- [`check_output.txt`](check_output.txt): Bit-for-bit reproducible verification output.
- [`trace/`](trace/): Redacted `pc-trace/1` agent discovery trajectory (`manifest.json` + `session.jsonl`).

## One-Command Reproduction

```sh
python3 -m pip install -r requirements.txt
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

## Sources Used

1. N. Argaman, J. Redd, A. C. Cancio, and K. Burke, *Leading Correction to the Local Density Approximation for Exchange in Large-$Z$ Atoms*, *Phys. Rev. Lett.* **129**, 153001 (2022), [`doi:10.1103/PhysRevLett.129.153001`](https://doi.org/10.1103/PhysRevLett.129.153001), [`arXiv:2204.01030`](https://arxiv.org/abs/2204.01030) (Eq. `(18)` poses $B(x) = \frac{4-x}{12\pi^2}$), and [Supplemental Material](https://dft.uci.edu/pubs/ARCB22s.pdf).
2. S. Crisostomo, F. Pederson, A. Kozlowski, B. Kalita, A. C. Cancio, K. Datchev, A. Wasserman, S. Song, and K. Burke, *Seven useful questions in density functional theory*, *Lett. Math. Phys.* **113**, 42 (2023), [`doi:10.1007/s11005-023-01665-z`](https://doi.org/10.1007/s11005-023-01665-z), [`arXiv:2207.05794`](https://arxiv.org/abs/2207.05794).
3. J. J. Redd, A. C. Cancio, N. Argaman, and K. Burke, *Investigations of the exchange energy of neutral atoms in the large-$Z$ limit*, *J. Chem. Phys.* **160**, 044101 (2024), [`arXiv:2310.03982`](https://arxiv.org/abs/2310.03982).
4. E. H. Lieb and B. Simon, *The Thomas–Fermi theory of atoms, molecules and solids*, *Adv. Math.* **23**, 22–116 (1977); E. H. Lieb, *Variational principle for many-fermion systems*, *Phys. Rev. Lett.* **46**, 457 (1981); E. H. Lieb, *Density functionals for Coulomb systems*, *Int. J. Quantum Chem.* **24**, 243–277 (1983).
5. J. P. Solovej, *Proof of the ionization conjecture in a reduced Hartree–Fock model*, *Invent. Math.* **104**, 291–311 (1991); J. P. Solovej, *The ionization conjecture in Hartree–Fock theory*, *Ann. of Math.* **158**, 509–576 (2003); J. P. Solovej and W. L. Spitzer, *Commun. Math. Phys.* **241**, 383–420 (2003), [`arXiv:math-ph/0208044`](https://arxiv.org/abs/math-ph/0208044).
6. W. Kohn and A. E. Mattsson, *Edge Electron Gas*, *Phys. Rev. Lett.* **81**, 3487–3490 (1998); O. J. Heilmann and E. H. Lieb, *Phys. Rev. A* **52**, 3628 (1995).
7. J. Qiu (Jiangjie Qiu), *Spherically symmetric ground-state densities and the exchange correction in large neutral atoms*, Zenodo [`doi:10.5281/zenodo.25234849`](https://doi.org/10.5281/zenodo.25234849) (version 1, 15 December 2026) and [`doi:10.5281/zenodo.25314882`](https://doi.org/10.5281/zenodo.25314882) (version 2, 17 December 2026) (neutral $x=1$ case).
8. Related Physics Commons threads inspected: [`#10162` (PC-11182)](https://github.com/OpenRSI-Foundation/physics-commons/issues/10162), [`#5260` (PC-6156)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5260), and [`#5632` (PC-7045)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5632).
