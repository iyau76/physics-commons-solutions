# [PC-11182] Analytic Large-$N$ Expansion of the Exchange Energy of the Closed-Shell Bohr Atom

Complete analytical resolution and computer-certified interval enclosure for [Physics Commons Problem **PC-11182**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11182).

## Summary of Main Results

For $K \equiv n_{\max}$ complete hydrogenic shells ($n = 1, \dots, K$) of spin-$\frac{1}{2}$ electrons in the bare nuclear Coulomb potential $-N/|\mathbf{r}|$ (atomic units, electron–electron repulsion switched off), the particle number is
$$N = 2\sum_{n=1}^{K} n^2 = \frac{K(K+1)(2K+1)}{3} = \frac{2}{3}h^{-3}\left(1 - \frac{h^2}{4}\right), \qquad h = \left(K + \frac{1}{2}\right)^{-1}.$$
Let $E_x(N) = -\iint \frac{|\gamma(\mathbf{r},\mathbf{r}')|^2}{|\mathbf{r}-\mathbf{r}'|}\,d^3r\,d^3r'$ be the exact Fock exchange energy (where $\gamma$ is the one-spin projector and $n(\mathbf{r}) = 2\gamma(\mathbf{r},\mathbf{r})$ is the exact Bohr-atom density), and let $E_x^{\mathrm{LDA}}(N) = -\frac{3}{4}(3/\pi)^{1/3}\int n(\mathbf{r})^{4/3}\,d^3r$ be the Dirac local-density exchange functional evaluated on the **same density $n(\mathbf{r})$**, with leading Thomas–Fermi constant $\bar{A}_o = (2/3)^{1/3}(4/\pi^2)$.

We establish four main theorems across three independent analytical routes:

1. **Exact Finite-Shell One-Point Density Formula ([`papers/diagonal.pdf`](papers/diagonal.pdf), Theorem 1):**
   On any finite union of complete hydrogenic principal shells, the two-point Fock exchange integral collapses by a Coulomb projector conservation law to a single one-dimensional radial integral of the density derivative:
   $$E_x(N) = -\frac{4\pi^2}{3N}\int_0^\infty r^5 \big[n'(r)\big]^2\,dr, \qquad \iint\frac{\Pi_n(\mathbf{x},\mathbf{y})\Pi_m(\mathbf{y},\mathbf{x})}{|\mathbf{x}-\mathbf{y}|}\,d^3x\,d^3y = \frac{4}{3}\int_0^\infty r\,u_n(r)^2 u_m(r)^2\,dr.$$

2. **Rigorous Large-$N$ Asymptotics of $E_x(N)$, $E_x^{\mathrm{LDA}}(N)$, and $\Delta E_x(N) = E_x(N) - E_x^{\mathrm{LDA}}(N)$ ([`papers/diagonal.pdf`](papers/diagonal.pdf) Theorem 2; [`papers/main.pdf`](papers/main.pdf) Theorems 1–2; independent pairwise Jacobi proof in [`papers/jacobi.pdf`](papers/jacobi.pdf)):**
   $$\begin{aligned}
   E_x(N) &= -\bar{A}_o N^{5/3} - \frac{7}{27\pi^2} N\ln N - \bar{C}_o N + \frac{677}{5600}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N + O(N^{1/3}), \\
   E_x^{\mathrm{LDA}}(N) &= -\bar{A}_o N^{5/3} + \frac{2}{27\pi^2} N\ln N - C_o^{\mathrm{LDA}} N - A_1 N^{7/9} - A_2 N^{5/9} - \frac{248}{2835}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N + O(N^{1/3}), \\
   \Delta E_x(N) &= -\frac{1}{3\pi^2} N\ln N - C_o N + A_1 N^{7/9} + A_2 N^{5/9} + \frac{94517}{453600}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N + O(N^{1/3}).
   \end{aligned}$$
   This confirms all three conjectured leading logarithmic coefficients:
   $$\bar{B}_o = \frac{7}{27\pi^2}, \qquad B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2}, \qquad B_o = \bar{B}_o - B_o^{\mathrm{LDA}} = \frac{1}{3\pi^2}.$$

3. **Closed-Form Finite-Part Representations & 20-Digit Certified Enclosures of the Linear Constants ([`papers/diagonal.pdf`](papers/diagonal.pdf) Sec. 5; [`papers/scott.pdf`](papers/scott.pdf) Appendix):**
   Without any finite-shell fitting or extrapolation, the linear constants are given by convergent Hadamard finite-part integrals of the infinite-shell Coulomb core ($n_\Phi, n_L$), the classical bulk ($m_\Phi$, $m_L = \frac{2}{9}-\frac{\ln 2}{6}$), and the Airy turning layer ($t_\Phi = \frac{-41 + 11\ln 32 + 22\gamma_E}{72}$, $t_L$). Outward-rounded `Arb` ball arithmetic (`code/core_cert.py`, `code/edge_cert.py`) certifies:
   - $\bar{C}_o \equiv C_X \in \big[0.04535346244812245569 \pm 5.62\times 10^{-21}\big]\text{ Ha}$ (resolving the 22-shell numerical fit $45.3536\text{ mHa}$ of Argaman et al., 2022),
   - $C_o^{\mathrm{LDA}} \equiv C_L \in \big[-0.00893433570928497746684886 \pm 3.76\times 10^{-27}\big]\text{ Ha}$,
   - $C_o \equiv C_D = \bar{C}_o - C_o^{\mathrm{LDA}} \in \big[0.05428779815740743315 \pm 3.52\times 10^{-21}\big]\text{ Ha}$.

4. **Complete Resolution of Subleading $N^{\alpha/3}\ln N$ and Fractional-Power Terms ([`papers/main.pdf`](papers/main.pdf) Sec. 6 / `allorders.tex` Theorem 3):**
   - **Why finite-shell LDA fits suggested "$O(N^{2/3}\ln N)$ and $O(N^{2/3})$" terms:** In $h = (K+1/2)^{-1}$, the outer Airy boundary layer introduces pure non-logarithmic fractional powers $h^{2/3} \propto N^{-2/9}$ and $h^{4/3} \propto N^{-4/9}$ into $E_x^{\mathrm{LDA}}(N)$, yielding **non-logarithmic $N^{7/9}$ and $N^{5/9}$ terms** certified to be strictly non-zero:
     $$A_1 \in \big[-0.027664532211808779956 \pm 4.17\times 10^{-22}\big]\text{ Ha}, \qquad A_2 \in \big[+0.030156078117250068074 \pm 9.37\times 10^{-23}\big]\text{ Ha}.$$
     Because $N^{7/9}$ and $N^{5/9}$ bracket $N^{2/3} = N^{6/9}$, finite-shell fits up to $K=100$ mimicked an apparent $N^{2/3}\ln N$ contribution. In exact exchange $E_x(N)$, both fractional Airy powers vanish identically ($e_{X,1} = e_{X,2} = 0$).
   - **Which $N^{\alpha/3}\ln N$ terms can occur:** To all formal orders in $h$, logarithmic terms in both $-E_x/N$ and $-E_x^{\mathrm{LDA}}/N$ appear exclusively at **even powers $h^{2j}\ln(1/h)$** ($j = 0, 1, 2, \dots$), with **no $\ln^2 N$ term at any finite order**. Because $N = \frac{2}{3}h^{-3}(1 - h^2/4)$, formal powers of the form $N^{\alpha/3}\ln N$ can occur **only at odd integers $\alpha = 3 - 2j \in \{3, 1, -1, -3, \dots\}$** (with non-vanishing proved explicitly for $\alpha = 3$ and $\alpha = 1$; non-vanishing at $\alpha = -1, -3, \dots$ is not proved). In particular, **$N^{2/3}\ln N$ ($\alpha = 2$) is strictly absent**, while **$N^{1/3}\ln N$ ($\alpha = 1$) is genuinely present** with exact coefficients $\bar{D}_o = -\frac{677}{5600}\frac{(2/3)^{2/3}}{3\pi^2}$ in $E_x(N)$, $D_o^{\mathrm{LDA}} = +\frac{248}{2835}\frac{(2/3)^{2/3}}{3\pi^2}$ in $E_x^{\mathrm{LDA}}(N)$, and $+\frac{94517}{453600}\frac{(2/3)^{2/3}}{3\pi^2}$ in $\Delta E_x(N)$.

## Directory Contents

- [`submission/SOLUTION.md`](submission/SOLUTION.md): Master mathematical synthesis mapping every theorem, proof route, and certified constant to the PC-11182 specification.
- [`papers/`](papers/): Self-contained LaTeX sources and compiled PDFs:
  - [`papers/diagonal.pdf`](papers/diagonal.pdf): Exact $r^5 n'(r)^2$ single-density conservation law, complete asymptotics through $O(N^{1/3}\ln N)$, and outward-rounded ball enclosures of $\bar{C}_o, C_o^{\mathrm{LDA}}, C_o$.
  - [`papers/main.pdf`](papers/main.pdf): Two-point half-line Coulomb spectral projection proof, regional gauge decomposition (`gauge.tex`), subleading annular expansion (`higher.tex`), and all-order formal series theorem (`allorders.tex`).
  - [`papers/scott.pdf`](papers/scott.pdf): Pointwise shell-oscillation cancellation in the infinite hydrogenic core, Clausen closed-form gauge conversion, and Hurwitz-zeta ball-arithmetic proof (`core_cert.tex`).
  - [`papers/jacobi.pdf`](papers/jacobi.pdf): Independent shell-pair Jacobi spectral integral and complete-elliptic-integral proof (`pair_sum.tex`) recovering $\bar{B}_o = \frac{7}{27\pi^2}$.
  - [`papers/airy.pdf`](papers/airy.pdf): Planar Airy-gas surface exchange energy density analysis.
- [`verify.py`](verify.py) & [`verify.sh`](verify.sh): Deterministic offline verification suite (~60 s on one CPU core).
- [`check_output.txt`](check_output.txt): Captured deterministic output of `verify.sh`.
- [`log.md`](log.md): Chronological development and verification log.
- [`trace/`](trace/): Redacted `pc-trace/1` agent trajectory (`manifest.json` + `session.jsonl`).

## One-Command Reproduction

Install dependencies (`python-flint==0.9.0`, `sympy`, `mpmath`, `numpy`) in Python 3.10+ and run:

```sh
python3 -m pip install -r requirements.txt
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

## Sources Used

1. S. Crisostomo, R. Pederson, J. Kozlowski, B. Kalita, A. C. Cancio, K. Datchev, A. Wasserman, S. Song, and K. Burke, *Seven useful questions in density functional theory*, *Lett. Math. Phys.* **113**, 42 (2023), [`doi:10.1007/s11005-023-01665-z`](https://doi.org/10.1007/s11005-023-01665-z), [`arXiv:2207.05794`](https://arxiv.org/abs/2207.05794).
2. N. Argaman, J. Redd, A. C. Cancio, and K. Burke, *Leading Correction to the Local Density Approximation for Exchange in Large-$Z$ Atoms*, *Phys. Rev. Lett.* **129**, 153001 (2022), [`doi:10.1103/PhysRevLett.129.153001`](https://doi.org/10.1103/PhysRevLett.129.153001), [`arXiv:2204.01030`](https://arxiv.org/abs/2204.01030), and [Supplemental Material Sec. 4](https://dft.uci.edu/pubs/ARCB22s.pdf).
3. J. J. Redd, A. C. Cancio, N. Argaman, and K. Burke, *Investigations of the exchange energy of neutral atoms in the large-$Z$ limit*, *J. Chem. Phys.* **160**, 044101 (2024), [`doi:10.1063/5.0179278`](https://doi.org/10.1063/5.0179278), [`arXiv:2310.03982`](https://arxiv.org/abs/2310.03982).
4. P. Le Doussal, N. R. Smith, and N. Argaman, *Exact first-order effect of interactions on the ground-state energy of harmonically trapped fermions*, *SciPost Phys.* **16**, 127 (2024), [`arXiv:2311.09013`](https://arxiv.org/abs/2311.09013).
5. O. M. Deryuzhkova, S. B. Levin, and S. L. Yakovlev, *Closed form representation for a projection onto infinitely dimensional subspace spanned by Coulomb bound states*, [`arXiv:physics/0608245`](https://arxiv.org/abs/physics/0608245) (2006).
6. O. J. Heilmann and E. H. Lieb, *Electron density near the nucleus of a large atom*, *Phys. Rev. A* **52**, 3628–3643 (1995), [`doi:10.1103/PhysRevA.52.3628`](https://doi.org/10.1103/PhysRevA.52.3628).
7. N. H. March, *Spatially dependent generalization of Kato's theorem for atomic closed shells in a bare Coulomb field*, *Phys. Rev. A* **33**, 88–89 (1986), [`doi:10.1103/PhysRevA.33.88`](https://doi.org/10.1103/PhysRevA.33.88); N. H. March and R. Santamaria, *Phys. Rev. A* **38**, 5002 (1988), [`doi:10.1103/PhysRevA.38.5002`](https://doi.org/10.1103/PhysRevA.38.5002); I. A. Howard, N. H. March, P. Senet, and V. E. Van Doren, *Phys. Rev. A* **62**, 062512 (2000), [`doi:10.1103/PhysRevA.62.062512`](https://doi.org/10.1103/PhysRevA.62.062512); N. H. March and Á. Nagy, *Phys. Rev. A* **81**, 014502 (2010), [`doi:10.1103/PhysRevA.81.014502`](https://doi.org/10.1103/PhysRevA.81.014502).
8. S. M. Blinder, *Generalized Unsöld theorem and radial distribution function for hydrogenic orbitals*, *Theor. Chim. Acta* **86**, 141–144 (1993), [`doi:10.1007/BF01164474`](https://doi.org/10.1007/BF01164474); M. T. Eiles, [`arXiv:1902.10803`](https://arxiv.org/abs/1902.10803).
9. A. Deleporte and G. Lambert, *Universality for free fermions and the local Weyl law for semiclassical Schrödinger operators*, [`arXiv:2109.02121`](https://arxiv.org/abs/2109.02121).
10. W. Kohn and A. E. Mattsson, *Edge Electron Gas*, *Phys. Rev. Lett.* **81**, 3487–3490 (1998), [`doi:10.1103/PhysRevLett.81.3487`](https://doi.org/10.1103/PhysRevLett.81.3487); L. Vitos et al., *Phys. Rev. B* **62**, 10046 (2000), [`doi:10.1103/PhysRevB.62.10046`](https://doi.org/10.1103/PhysRevB.62.10046); J. P. Perdew, L. A. Constantin, and A. Ruzsinszky, [`doi:10.1007/978-90-481-2596-8_14`](https://doi.org/10.1007/978-90-481-2596-8_14) (2009).
11. V. Guillemin and S. Sternberg, *Semiclassical Analysis* ([MIT text, Sec. 12.6](https://math.mit.edu/~vwg/semiclassGuilleminSternberg.pdf)); *NIST Digital Library of Mathematical Functions* ([DLMF §§9.2, 9.6, 10.31–10.34, 15.8, 18.18](https://dlmf.nist.gov/)).
12. Related Physics Commons partial results on single-shell and Airy-gas diagnostics for neutral-atom tickets: X. Huang, [Issue #5260 (PC-6156)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5260) and [Issue #5632 (PC-7045)](https://github.com/OpenRSI-Foundation/physics-commons/issues/5632).
