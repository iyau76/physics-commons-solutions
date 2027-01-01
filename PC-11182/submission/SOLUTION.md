# Complete Analytical Solution to Physics Commons Problem PC-11182

**Problem:** Analytic large-$N$ expansion of the exchange energy of the closed-shell Bohr atom (`PC-11182`).  
**Author:** Zekai Wen (Department of Physics, Tsinghua University; ORCID [`0009-0005-7698-3685`](https://orcid.org/0009-0005-7698-3685)), with AI-assisted derivation and verification via OpenAI Codex (`gpt-6.3-astra`).

---

## 1. Setup and Exact Notation Alignment

In Hartree atomic units, fill the first $K \equiv n_{\max}$ complete principal shells ($1 \le n \le K$, $0 \le \ell \le n-1$, $-\ell \le m \le \ell$, two spin states per spatial orbital) of the bare Coulomb Hamiltonian $-\frac{1}{2}\Delta - \frac{N}{|\mathbf{x}|}$ in $\mathbb{R}^3$. The total electron number equals the nuclear charge:
$$N = 2\sum_{n=1}^{K} n^2 = \frac{K(K+1)(2K+1)}{3}.$$
Define the semiclassical parameter $h$ via the midpoint principal action $\nu = K + \frac{1}{2}$:
$$h = \nu^{-1} = \left(K + \frac{1}{2}\right)^{-1}, \qquad N = \frac{2}{3}h^{-3}\left(1 - \frac{h^2}{4}\right), \qquad \ell_h := \ln\frac{1}{h} = \frac{1}{3}\ln\frac{3N}{2} + O(N^{-2/3}).$$

Let $\gamma(\mathbf{x},\mathbf{y})$ denote the one-spin occupied spectral projector, so the spin-summed total electron density is $n(\mathbf{x}) = 2\gamma(\mathbf{x},\mathbf{x})$. Following the exact definitions of `PC-11182`:
$$E_x(N) = -\iint_{\mathbb{R}^3\times\mathbb{R}^3} \frac{|\gamma(\mathbf{x},\mathbf{y})|^2}{|\mathbf{x}-\mathbf{y}|}\,d^3x\,d^3y, \qquad E_x^{\mathrm{LDA}}(N) = -\frac{3}{4}\left(\frac{3}{\pi}\right)^{1/3}\int_{\mathbb{R}^3} n(\mathbf{x})^{4/3}\,d^3x,$$
and the beyond-LDA exchange residual is $\Delta E_x(N) = E_x(N) - E_x^{\mathrm{LDA}}(N)$. Set $\mathcal{X} = -\pi^2 E_x(N)/N$, $\mathcal{L} = -\pi^2 E_x^{\mathrm{LDA}}(N)/N$, and $\bar{A}_o = \left(\frac{2}{3}\right)^{1/3}\frac{4}{\pi^2}$.

---

## 2. Three Independent Analytical Proofs of the Leading and Linear Asymptotics

The full proofs, uniform remainder estimates, and computer-assisted interval enclosures are presented in full detail in the compiled companion papers in [`../papers/`](../papers/). Below is the logical architecture connecting them.

### Route I — Exact Conservation Law and Single-Density Reduction ([`../papers/diagonal.pdf`](../papers/diagonal.pdf) & [`../papers/scott.pdf`](../papers/scott.pdf))

By the Coulomb eigenspace addition formula (Deryuzhkova–Levin–Yakovlev, 2006), the three-dimensional one-spin projector at unit nuclear charge satisfies $P(\mathbf{x},\mathbf{y}) = -\frac{T_\lambda(s)}{4\pi s^2}$, where $s = \frac{|\mathbf{x}|+|\mathbf{y}|}{2}$, $d = \frac{|\mathbf{x}-\mathbf{y}|}{2}$, $\lambda = d^2/s^2$, $B_\lambda(s) = \sum_{j=1}^K u_j(s+d)u_j(s-d)$, $T_\lambda(s) = \partial_\lambda B_\lambda(s)$, and $u_j(r) = 2r j^{-5/2}e^{-r/j}L_{j-1}^1(2r/j)$ are the normalized reduced radial $s$-orbitals.

Because both arguments of $u_j(s+d)u_j(s-d)$ satisfy the same radial Schrödinger equation with the same eigenvalue $-\frac{1}{2j^2}$, subtracting the two radial equations eliminates the eigenvalue and yields the exact identity
$$s\partial_s T_\lambda - 2\partial_\lambda(\lambda T_\lambda) = \frac{2s}{1-\lambda}B_\lambda.$$
Multiplying by $2(1-\lambda)T_\lambda$ and integrating over $\lambda \in [0,1]$ expresses the radially averaged exchange integrand as an exact radial divergence plus a boundary term at coincidence ($\lambda = 0$, where $B_0(s) = -\pi s^2 n'(s)$):
$$X_{\mathrm{av}}(s) = \frac{4\pi^2}{3}s B_0(s)^2 + \frac{d}{ds}\left\{\frac{2\pi^2}{3}s\int_0^1 (1-\lambda)T_\lambda(s)^2\,d\lambda\right\}.$$
For any finite collection of complete shells, the divergence bracket vanishes at $s=0$ and decays exponentially as $s\to\infty$, proving **Theorem 1 of `diagonal.pdf`**:
$$E_x(N) = -\frac{4\pi^2}{3N}\int_0^\infty r^5 \big[n'(r)\big]^2\,dr, \qquad X_{nm} = \frac{4}{3}\int_0^\infty r\,u_n(r)^2 u_m(r)^2\,dr.$$
*(Checked in exact rational arithmetic for all $820$ ordered shell pairs $1 \le m \le n \le 40$ in `verify.py`.)*

This collapses **both** $E_x(N)$ and $E_x^{\mathrm{LDA}}(N)$ onto the diagonal of the rescaled half-line Dirichlet projector $B(x,y) = \mathbf{1}_{(-\infty,-1/2)}\big(-\frac{1}{2}h^2\partial_x^2 - \frac{1}{x}\big)(x,y)$ on $r \in (0,\infty)$, with classical turning point at $r = 2$:
1. **Bulk ($0 < r < 2$)**: Stationary phase on the direct kernel plus the squared reflected Kepler wave gives the averaged first subleading densities:
   $$A_{X,0}(r) = J(r) = \frac{2r-2}{9} + \frac{11}{36(2-r)} + \frac{1}{6(2-r)^2} - \frac{5}{36r} + \frac{r^2}{6(2-r)\sin^2\tau(r)},$$
   $$A_{L,0}(r) = r - \frac{2}{3}r^2 - \frac{1}{12}\left(\frac{1}{r} + \frac{1}{2-r}\right),$$
   where $r = 1 - \cos\theta$ and $\tau(r) = \theta - \sin\theta$. Near the nucleus ($r \to 0^+$), $J(r)$ has simple pole $\frac{17}{72r}$ and $A_{L,0}(r)$ has $-\frac{1}{12r}$; near the turning point ($d = 2-r \to 0^+$), $J(r)$ has $\frac{1}{4d^2} + \frac{11}{24d}$ and $A_{L,0}(r)$ has $-\frac{1}{12d}$.
2. **Matching across the nuclear ($r \sim h^2$, scale $2\ell_h$) and Airy turning ($2-r \sim h^{2/3}$, scale $\frac{2}{3}\ell_h$) boundary layers**:
   $$a_X = 2\cdot\frac{17}{72} + \frac{2}{3}\cdot\frac{11}{24} = \frac{17}{36} + \frac{11}{36} = \frac{7}{9}, \qquad a_L = 2\cdot\left(-\frac{1}{12}\right) + \frac{2}{3}\cdot\left(-\frac{1}{12}\right) = -\frac{2}{9}.$$
   Since $\ell_h = \frac{1}{3}\ln N + \frac{1}{3}\ln\frac{3}{2} + O(N^{-2/3})$ and $E = -\frac{N}{\pi^2}\mathcal{Y}$, dividing by $3\pi^2$ yields directly:
   $$\bar{B}_o = \frac{7}{27\pi^2}, \qquad B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2}, \qquad B_o = \bar{B}_o - B_o^{\mathrm{LDA}} = \frac{1}{3\pi^2}.$$

### Route II — Two-Point Half-Line Spectral Projection & Gauge Distribution ([`../papers/main.pdf`](../papers/main.pdf) & [`../papers/airy.pdf`](../papers/airy.pdf))

Without using the integration-by-parts collapse to $n'(r)^2$, [`../papers/main.pdf`](../papers/main.pdf) analyzes the full two-point kernel $\gamma_h(\mathbf{x},\mathbf{y}) = -\frac{\partial_t B(r+t/2,r-t/2)}{2\pi t}$ directly across microscopic separations $t \sim h$, mesoscopic chords, reflected paths through the Coulomb singularity, and the outer Airy turning sphere. In units of $\frac{1}{\pi^2}\ln(K+1/2)$ per electron, the beyond-LDA logarithm decomposes into a near-diagonal bulk integral ($\frac{7}{9}$), a nuclear endpoint residue ($\frac{5}{12}$), and an outer turning-surface residue ($-\frac{7}{36}$), summing to $\frac{7}{9} + \frac{5}{12} - \frac{7}{36} = 1$, i.e., $B_o = \frac{1}{3\pi^2}$.

Furthermore, `gauge.tex` (in [`../papers/main.pdf`](../papers/main.pdf)) and [`../papers/scott.pdf`](../papers/scott.pdf) resolve the spatial localization ambiguity discussed in the literature:
- Assigning each pair to its **Cartesian midpoint** $\frac{\mathbf{x}+\mathbf{y}}{2}$ distributes the $\frac{1}{3\pi^2}N\ln N$ coefficient across (nuclear core, bulk, turning edge) as $\left(\frac{3}{4},\, \frac{4}{9},\, -\frac{7}{36}\right)$;
- Assigning each pair to **one reference electron** $\mathbf{x}$ (the conventional exchange hole) cancels the leading $\sin(2\sqrt{8s})$ shell oscillation against the radial Dirac density in the Coulomb core ([`../papers/scott.pdf`](../papers/scott.pdf), Theorem 1) and shifts the regional split by a $\pm\frac{1}{6}$ boundary flux to $\left(\frac{7}{12},\, \frac{4}{9},\, -\frac{1}{36}\right)$, again summing identically to $1$.

### Route III — Direct Pairwise Jacobi Spectral Summation Over All Shells ([`../papers/jacobi.pdf`](../papers/jacobi.pdf))

As a completely independent verification of the exact-exchange side that avoids half-line microlocal matching altogether, [`../papers/jacobi.pdf`](../papers/jacobi.pdf) applies the Hille–Hardy bilinear generating function twice to express the ordered exchange integral $X_{nm}$ between any two principal shells $1 \le m \le n$ in closed form as a one-dimensional weighted integral of a Jacobi polynomial spectral projector.
- On the diagonal ($n = m$), $X_{nn}$ reduces to two adjacent coefficients of the square of a complete elliptic integral, giving $\pi^2 X_{nn} = \frac{16}{3}[\ln(16n) + \gamma_E] - 12 + \frac{11}{36n^2} + O(n^{-4})$.
- Off the diagonal ($n > m$, with $j = n-m$, $N_+ = n+m$, $d = 1 - j^2/N_+^2$), removing the turning-point singularity via a third-order differential adjoint identity yields $X_{nm} = \mathcal{F}(d) + D_j + \frac{1}{9\pi^2 N_+^2} + R_{nm}$ with $\sum_{n>m}|R_{nm}| < \infty$ (`pair_sum.tex`).
- Summing the increment at shell $n$ combines the Euler–Maclaurin discrete correction ($\frac{4}{9\pi^2 n}$), the truncated far-shell tail ($\frac{2}{9\pi^2 n}$), and the finite-ratio term ($\frac{1}{9\pi^2 n}$) into $\frac{7}{9\pi^2 n}$, while a Bessel sum rule cancels the $\sum_{j\ge 1} D_j$ constant in the difference, independently proving $\bar{B}_o = \frac{7}{27\pi^2}$.

---

## 3. Analytic Formulas and Certified Intervals for the Linear ($O(N)$) Coefficients

From Theorem 2 and Section 5 of [`../papers/diagonal.pdf`](../papers/diagonal.pdf), the order-$N$ constants in $-\mathcal{Y} = \pi^2 E / N$ are given analytically by
$$c_X = n_\Phi + m_\Phi + t_\Phi, \qquad c_L = n_L + m_L + t_L,$$
where:
- $n_\Phi = \operatorname{FP}\int_0^\infty \big(\frac{4\pi^2}{3}s^5 G'(s)^2 - \frac{8}{3}\big)\,ds$ and $n_L = \operatorname{FP}\int_0^\infty \big(s^2(3\pi G(s))^{4/3} - 4\big)\,ds$, with $G(s) = \pi n_\infty(s)$ the unit-charge infinite-shell hydrogenic density;
- $m_\Phi = \lim_{\delta\downarrow 0}\left[\int_\delta^{2-\delta} J(r)\,dr - \frac{1}{4\delta} - \frac{25}{36}\ln\frac{1}{\delta}\right]$ and $m_L = \frac{2}{9} - \frac{\ln 2}{6}$;
- $t_\Phi = \frac{-41 + 11\ln 32 + 22\gamma_E}{72}$ and $t_L$ is the universal one-dimensional Airy density finite part (`edge_cert.tex`).

Converting from $h = (K+1/2)^{-1}$ to $N = \frac{2}{3}h^{-3}(1 - h^2/4)$ shifts $\frac{8}{3h^2} = \frac{8}{3}(\frac{3}{2}N)^{2/3} + \frac{4}{9} + O(N^{-2/3})$ and $\ell_h = \frac{1}{3}\ln N - \frac{1}{3}\ln\frac{2}{3} + O(N^{-2/3})$, giving
$$\bar{C}_o \equiv C_X = \frac{c_X + \frac{4}{9} - \frac{7}{27}\ln(2/3)}{\pi^2}, \qquad C_o^{\mathrm{LDA}} \equiv C_L = \frac{c_L + \frac{4}{9} + \frac{2}{27}\ln(2/3)}{\pi^2}, \qquad C_o \equiv C_D = \bar{C}_o - C_o^{\mathrm{LDA}}.$$

Outward-rounded `Arb` ball arithmetic (`code/core_cert.py` and `code/edge_cert.py`, verified on two overlapping dyadic partitions up to $R = 24{,}576$ and $R = 32{,}768$ with analytic Hurwitz-zeta and Hankel remainder bounds) encloses every component:

| Constant | Meaning | Certified Outward-Rounded Interval (Hartree) |
|---|---|---|
| $n_\Phi$ | Coulomb-core exchange finite part | $-0.5189581601335087897 \pm 2.27\times 10^{-20}$ |
| $m_\Phi$ | Bulk Kepler-orbit finite part | $+0.280599426373781032288611193 \pm 8.84\times 10^{-28}$ |
| $t_\Phi$ | Turning-layer exchange finite part | $+0.136414438314315485434597676 \pm 3.79\times 10^{-34}$ |
| $n_L$ | Coulomb-core Dirac-LDA finite part | $-0.6180005616485231830341695 \pm 5.06\times 10^{-26}$ |
| $m_L$ | Bulk Dirac-LDA finite part ($\frac{2}{9}-\frac{\ln 2}{6}$) | $+0.106697692128898003986016869 \pm 4.61\times 10^{-34}$ |
| $t_L$ | Turning-layer Dirac-LDA Airy finite part | $+0.0087145184904685254217857 \pm 6.15\times 10^{-26}$ |
| **$\bar{C}_o$ ($C_X$)** | **Linear $N$ coefficient in $-E_x(N)$** | **$+0.04535346244812245569 \pm 5.62\times 10^{-21}$** |
| **$C_o^{\mathrm{LDA}}$ ($C_L$)** | **Linear $N$ coefficient in $-E_x^{\mathrm{LDA}}(N)$** | **$-0.00893433570928497746684886 \pm 3.76\times 10^{-27}$** |
| **$C_o$ ($C_D$)** | **Linear $N$ coefficient in $-\Delta E_x(N)$** | **$+0.05428779815740743315 \pm 3.52\times 10^{-21}$** |

---

## 4. Complete Resolution of Higher-Order $N^{\alpha/3}\ln N$ and Fractional-Power Terms

`PC-11182` specifically asks to *"decide whether the higher-order terms of the form $N^{\alpha/3}\ln N$ suggested by finite-shell fits are genuinely present."* Theorem 2 of [`../papers/diagonal.pdf`](../papers/diagonal.pdf) (see also `higher.tex` and Theorem 3 of `allorders.tex` in [`../papers/main.pdf`](../papers/main.pdf)) settles this completely:

1. **All-order exponent selection rule (Theorem 3, `allorders.tex`):**
   As formal asymptotic series in $h = (K+1/2)^{-1}$,
   $$\mathcal{X} \sim \frac{8}{3h^2} + \sum_{j\ge 0} h^{2j}\big\{a_{X,2j}\ln(1/h) + c_{X,j}\big\}, \qquad \mathcal{L} \sim \frac{8}{3h^2} + \sum_{j\ge 0} h^{2j}\big\{a_{L,2j}\ln(1/h) + c_{L,j}\big\} + \sum_{\substack{k\ge 1\\ 3\nmid k}} e_{L,k} h^{2k/3}.$$
   Keeping the two wave momenta distinct prior to squaring cancels the nuclear pole at every order via $r^2 V''(r) = 2V(r)$ for $V(r) = -1/r$, yielding the closed-form Bernoulli-polynomial bulk logarithmic integrand $\sum_{j\ge 0} h^{2j} H_{X,j}(r) = \frac{M_2(h)}{6} - \frac{r^2}{2h^2}\big(M_4(h)-M_2(h)^2\big)$ (checked in exact rational arithmetic through $h^{12}$ in `code/all_logs.py`). Consequently:
   - **No $\ln^2 N$ (or higher power of $\ln N$) exists at any finite order** in $E_x(N)$ or $E_x^{\mathrm{LDA}}(N)$.
   - Re-expanding $h = \big(\frac{2}{3N}\big)^{1/3}\big(1 + \sum_{m\ge 1} \beta_m N^{-2m/3}\big)$ shows that in total energies $E = -\frac{N}{\pi^2}\mathcal{Y}$, **terms of the form $N^{\alpha/3}\ln N$ can occur only for odd integers $\alpha = 3 - 2j \in \{3, 1, -1, -3, \dots\}$** (with non-vanishing established explicitly for $\alpha = 3$ and $\alpha = 1$; non-vanishing at $\alpha = -1, -3, \dots$ is not proved).

2. **Resolution of the "$N^{2/3}\ln N$" finite-shell fit artifact in $E_x^{\mathrm{LDA}}(N)$:**
   - **$\alpha = 2$ ($N^{2/3}\ln N$) is strictly absent** from both $E_x(N)$ and $E_x^{\mathrm{LDA}}(N)$, as is $N^{2/3}$ itself.
   - Instead, in $E_x^{\mathrm{LDA}}(N)$, the outer Airy boundary layer ($k = 1, 2$ in $h^{2k/3}$) contributes two **non-logarithmic fractional powers $N^{7/9}$ and $N^{5/9}$** (`code/edge_cert.py`):
     $$-A_1 N^{7/9} - A_2 N^{5/9}, \qquad A_1 = \frac{e_{L,1}(2/3)^{2/9}}{\pi^2} \in \big[-0.027664532211808779956 \pm 4.17\times 10^{-22}\big]\text{ Ha}, \quad A_2 = \frac{e_{L,2}(2/3)^{4/9}}{\pi^2} \in \big[+0.030156078117250068074 \pm 9.37\times 10^{-23}\big]\text{ Ha}.$$
     Because the exponents $7/9 \approx 0.778$ and $5/9 \approx 0.556$ closely straddle $2/3 \approx 0.667$ with opposite signs, empirical regressions up to $K=100$ absorbed $-A_1 N^{7/9} - A_2 N^{5/9}$ into effective "$O(N^{2/3}\ln N) + O(N^{2/3})$" basis functions.
   - In exact Fock exchange $E_x(N)$, even these fractional ninth-powers vanish identically ($e_{X,1} = e_{X,2} = 0$).

3. **Exact determination of the genuine $N^{1/3}\ln N$ ($\alpha = 1$) terms:**
   At $j = 1$ ($h^2 \ln(1/h)$ in $\mathcal{Y}$, corresponding to $\alpha = 1$, i.e., $N^{1/3}\ln N$ in total energy), symbolic residue extraction (`code/phi_residues.py`, `code/lda_log.py`, `code/micro_log.py`, `code/ray_log.py`) gives:
   - For $E_x(N)$: nuclear pole residue $-\frac{11527}{403200}$ and turning-point residue $-\frac{367}{3840}$ combine to $b_X = 2\left(-\frac{11527}{403200}\right) + \frac{2}{3}\left(-\frac{367}{3840}\right) = -\frac{677}{5600}$, so $E_x(N)$ contains $+\frac{677}{5600}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N$ (in `PC-11182` notation, $\bar{D}_o = -\frac{677}{5600}\frac{(2/3)^{2/3}}{3\pi^2} \approx -3.11591405\text{ mHa}$).
   - For $E_x^{\mathrm{LDA}}(N)$: nuclear residue $\frac{2}{45}$ and turning-point residue $-\frac{2}{945}$ combine to $b_L = 2\left(\frac{2}{45}\right) + \frac{2}{3}\left(-\frac{2}{945}\right) = +\frac{248}{2835}$, so $E_x^{\mathrm{LDA}}(N)$ contains $-\frac{248}{2835}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N$.
   - For the beyond-LDA difference $\Delta E_x(N) = E_x(N) - E_x^{\mathrm{LDA}}(N)$:
     $$\left(\frac{677}{5600} + \frac{248}{2835}\right)\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N = +\frac{94517}{453600}\frac{(2/3)^{2/3}}{3\pi^2} N^{1/3}\ln N \approx +0.005370586425865061\,N^{1/3}\ln N\text{ Ha}.$$
