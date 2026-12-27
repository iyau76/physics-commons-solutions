# Development and Verification Log — PC-6495

- **2026-12-26 (Screened microlocal expansion, regular turning surfaces, and neutral endpoint):**
  - Established short-time microlocal subtraction of Dirac-LDA exchange, nuclear-core matching ($+7/12$ in Slater gauge, $+3/4$ in midpoint gauge), and nonreturn cancellation on precessing Thomas–Fermi fields (`papers/screen.pdf`, `papers/hartree.pdf`).
  - Proved the general semiclassical exchange logarithm formula for potentials with Coulomb centers, regular turning surfaces ($-|\nabla V|/36$), and closed periodic orbits ($+4/9$ for unscreened Kepler ellipses; `papers/period.pdf`) and the one-body weak-screening transition (`papers/transition.pdf`).
  - Completed the interacting many-body neutral-atom theorem $B(1) = \frac{17}{108\pi^2}$ via three-block fermionic angular-momentum rank bounds without assuming pure-state Kohn–Sham representability (`papers/neutral.pdf`).
- **2026-12-26 to 2026-12-27 (Positive-ion theorem, vanishing-screening crossover, and radial verification):**
  - Proved `Theorem 1` of `papers/ions.pdf` across all fixed ionization fractions $x = N/Z \to \nu \in (0, 1)$, establishing $B(x) = \frac{20 - 3x}{108\pi^2}$ via radial partial-wave reduction on the ionic Airy turning sphere and refuting $B_{\mathrm{conj}}(x) = \frac{4 - x}{12\pi^2}$.
  - Proved the joint $N \to \infty$, $x = N/Z \to 0$ vanishing-screening crossover law and critical principal-shell overlap constant $c_* = (112/(9\pi^2) - 10/(3\pi))^{-1} \approx 5.00368053386$ (`papers/ionlimit.pdf`).
  - Executed 431 fixed-fraction TF and self-consistent rHF positive-ion calculations up to $Z = 5{,}451{,}776$ (`code/ion_atom.py`, `results/ion_both.csv`) and shell-crossing calculations up to $K = 84$ (`code/split_ion.py`, `results/split1.csv`), generated overview figures (`code/plot_overview.py`), compiled all 7 manuscripts (140 pages) with zero LaTeX warnings, and verified bit-identical reproducibility of `verify.py`.
