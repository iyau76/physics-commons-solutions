# Complete Analytical Resolution of Physics Commons Problem PC-6495

**Problem:** Leading beyond-local exchange coefficient at fixed atomic ionization fraction (`PC-6495`).  
**Claim:** Full solution (negative resolution of $B(x) = \frac{4-x}{12\pi^2}$ for all $x \in (0, 1]$, proof of the exact asymptotic coefficient $B(x) = \frac{20 - 3x}{108\pi^2}$, and exact joint vanishing-screening crossover law).  
**Author:** Zekai Wen (Department of Physics, Tsinghua University; ORCID [`0009-0005-7698-3685`](https://orcid.org/0009-0005-7698-3685)), with AI-assisted derivation and verification via OpenAI Codex (`gpt-6.3-astra`).

---

## 1. Executive Answer and Physical Origin of the Discrepancy

`PC-6495` asks whether, for a nonrelativistic Coulomb positive ion or neutral atom of nuclear charge $+Ze$ and $N$ electrons in the semiclassical limit $Z \to \infty$ at fixed electron fraction $x = N/Z \in (0, 1]$, the beyond-LDA Kohn–Sham exchange residual $\Delta E_x = E_x - E_x^{\mathrm{LDA}}$ obeys
$$-\frac{\Delta E_x}{Z\ln Z} \xrightarrow{Z\to\infty} B_{\mathrm{conj}}(x) \stackrel{?}{=} \frac{4 - x}{12\pi^2} = \frac{1 - x/4}{3\pi^2}.$$

**Answer: No — at every fixed $x \in (0, 1]$, the conjectured formula fails.**  
Instead, on the rotationally and spin-averaged exact ground-state density $n_{N,Z}$ ($n_\uparrow = n_\downarrow = \frac{1}{2}n_{N,Z}$), the exact asymptotic limit is (`Theorem 1` of [`../papers/ions.pdf`](../papers/ions.pdf) for $0 < x < 1$; `Theorem 1` of [`../papers/neutral.pdf`](../papers/neutral.pdf) for $x = 1$):
$$\boxed{\lim_{\substack{Z\to\infty\\ N/Z \to x}} \frac{-\Delta E_x(N,Z)}{Z\ln Z} = B(x) = \frac{20 - 3x}{108\pi^2} = \frac{\frac{5}{9} - \frac{x}{12}}{3\pi^2} \qquad \forall\, x \in (0, 1].}$$

![Master overview of PC-6495]( ../figures/pc6495_overview.png )

### Why Did the Conjecture $B_{\mathrm{conj}}(x) = \frac{4 - x}{12\pi^2}$ Look So Plausible, and Why Does It Fail?

Understanding *why* the literature arrived at $\frac{4 - x}{12\pi^2}$ makes the entire proof transparent:

1. **Where $\frac{4 - x}{12\pi^2}$ came from:** In Argaman et al. (*Phys. Rev. Lett.* **129**, 153001 (2022), Eq. `(18)`), two endpoints were connected by a straight line:
   - At $x = 0$ (the noninteracting closed-shell Bohr atom, where electron–electron repulsion is turned off *first* and filled shells $K \to \infty$ are summed *second*), exact calculation gives $3\pi^2 B_{\mathrm{Bohr}} = 1$, i.e., $B_{\mathrm{Bohr}} = \frac{1}{3\pi^2}$.
   - At $x = 1$ (neutral atoms up to $Z \approx 120$), numerical exchange-only OEP regressions appeared consistent with $\frac{1}{4\pi^2} = \frac{3}{12\pi^2}$.
   - Linearly interpolating between $\frac{4}{12\pi^2}$ at $x=0$ and $\frac{3}{12\pi^2}$ at $x=1$ produced $B_{\mathrm{conj}}(x) = \frac{4 - x}{12\pi^2}$.

2. **Two distinct physical mechanisms break that straight-line interpolation:**
   - **First, a discontinuous jump of $\frac{4}{9}$ (in units of $\frac{1}{3\pi^2}$) occurs at $x = 0^+$ because the limits $Z \to \infty$ and $x \to 0^+$ do not commute.**  
     In the unscreened $-Z/r$ potential of the Bohr atom ($x = 0$ taken first), Bertrand's theorem / Runge–Lenz symmetry forces **every classical bound Kepler orbit to be a closed ellipse**. Semiclassical wavepackets launched from $\mathbf{x}$ return coherently to $\mathbf{x}$ after each Kepler period, contributing an extra $+\frac{4}{9}$ to $-3\pi^2\Delta E_x/(Z\ln Z)$ (`Theorem 1` of [`../papers/period.pdf`](../papers/period.pdf)).  
     By contrast, at **any fixed $x \in (0, 1]$** as $Z \to \infty$, the screening charge $x Z$ modifies the mean-field potential on the Thomas–Fermi scale $r \sim Z^{-1/3}$ so that $r V_{\mathrm{TF},x}(r)$ is strictly concave. Classical trajectories undergo apsidal precession and **almost never return to their starting point** (`Proposition 6` of [`../papers/screen.pdf`](../papers/screen.pdf); `Sec. 2` of [`../papers/ions.pdf`](../papers/ions.pdf)). The $+\frac{4}{9}$ closed-orbit return contribution vanishes identically for every fixed $x > 0$, dropping $\lim_{x\downarrow 0} 3\pi^2 B(x)$ from $1$ to $1 - \frac{4}{9} = \frac{5}{9} = \frac{20}{36}$!
   - **Second, as $x$ increases from $0^+$ to $1$, electron screening and the shrinking outer turning-sphere gradient vary with slope $-\frac{1}{12}$ (not $-\frac{1}{4}$) in units of $\frac{1}{3\pi^2}$:**
     - **Unscreened nuclear core ($r \sim Z^{-1}$):** Deep inside all screening shells, the potential is pure Coulomb $-Z/r$, contributing **$+\frac{7}{12}$** independently of $x$.
     - **Screened Thomas–Fermi interior ($Z^{-1} \ll r < R_0(x)Z^{-1/3}$):** Short-time microlocal expansion of the two-point projector minus the Dirac-LDA kernel leaves a bulk density proportional to $-\Delta V$. By Poisson's equation, $\int_{r < R_0(x)} \Delta V\,\frac{d^3x}{4\pi} = x$, contributing **$-\frac{x}{9}$**.
     - **Outer Airy turning sphere ($r \approx R_0(x)Z^{-1/3}$):** Unlike a neutral Thomas–Fermi atom (whose density decays algebraically to infinity with no finite turning surface), a positive ion with $0 < x < 1$ terminates at a finite Thomas–Fermi free-boundary sphere $R_0(x)Z^{-1/3}$. At that sphere, Gauss's law fixes the unscreened radial electric field to $|\nabla V(R_0)| = \frac{1 - x}{R_0^2}$, so the surface area $4\pi R_0^2$ cancels $R_0^{-2}$ and the Airy edge gas contributes **$-\frac{1 - x}{36}$**!
     - Adding all three pieces gives
       $$3\pi^2 B(x) = \frac{7}{12} - \frac{x}{9} - \frac{1 - x}{36} = \frac{21 - 4x - (1 - x)}{36} = \frac{20 - 3x}{36} = \frac{5}{9} - \frac{x}{12},$$
       which equals $\frac{17}{36}$ ($\implies B(1) = \frac{17}{108\pi^2}$) at neutrality $x = 1$ and approaches $\frac{20}{36} = \frac{5}{9}$ ($\implies \frac{5}{27\pi^2}$) as $x \downarrow 0^+$.

---

## 2. Cross-Paper Proof Architecture and Unified Notation Table

Because the complete 140-page proof is modularized across seven self-contained companion manuscripts in [`../papers/`](../papers/), the table below standardizes all coordinate scales, normalizations, and spatial localization conventions across them.

### 2.1 Unified Notation, Scaling, and Gauge Conversion Table

| Quantity / Convention | Symbol in Papers | Exact Definition & Conversion to `PC-6495` Physical Units (Hartree) |
|---|---|---|
| Semiclassical parameter | $h$ (or $\epsilon$) | $h = Z^{-1/3}$, $L = 1 + \ln(1/h) = 1 + \frac{1}{3}\ln Z$ (so $\ln(1/h) = \frac{1}{3}\ln Z$) |
| Electron fraction | $\nu$ (`ions.pdf`), $x$ (`PC-6495`) | $x \equiv \nu = \lim_{Z\to\infty} N/Z \in (0, 1]$ |
| Thomas–Fermi coordinates | $x_{\mathrm{TF}} = Z^{1/3} x_{\mathrm{phys}}$ | Lengths in $Z^{-1/3} a_0$, one-body operator $A = -\frac{1}{2}h^2\Delta + V(r)$ in units of $Z^{4/3}\text{ Ha}$ |
| Scott nuclear coordinates | $z = Z x_{\mathrm{phys}} = h^{-2} x_{\mathrm{TF}}$ | Lengths in $Z^{-1} a_0$; rescales $h^{-2} A \to H_{\mathrm{C}} = -\frac{1}{2}\Delta_z - \frac{1}{|z|}$ as $h \to 0$ |
| Normalized exchange residual | $\mathcal{D}_h(P, f)$ (`screen.pdf`, `hartree.pdf`) | $\mathcal{D}_h(P, 1) = -\frac{\pi^2}{Z}\big(E_x[2P] - E_x^{\mathrm{LDA}}[2P]\big)$; slope vs $\ln(1/h)$ is **$b(x) = 3\pi^2 B(x)$** |
| **Slater (single-electron) gauge** | $\mathcal{D}_h^S(P, f)$ | Weights pair $(\mathbf{x}, \mathbf{y})$ by $f(\mathbf{x})$: regional shares $\big(\text{core } +\frac{7}{12},\; \text{bulk } -\frac{x}{9},\; \text{edge } -\frac{1-x}{36}\big)$ |
| **Wigner (midpoint) gauge** | $\mathcal{D}_h^W(P, f)$ | Weights pair $(\mathbf{x}, \mathbf{y})$ by $f(\frac{\mathbf{x}+\mathbf{y}}{2})$: shifts shares by boundary flux $\pm\frac{1}{6}$ to $\big(+\frac{3}{4},\; -\frac{5x}{18},\; -\frac{7(1-x)}{36}\big)$ |
| Global sum ($f \equiv 1$) | $B(x)$ | Identical in both gauges: $B(x) = \frac{b(x)}{3\pi^2} = \frac{20 - 3x}{108\pi^2}$ |

### 2.2 Dependency Graph of the Seven Compiled Papers

```
[screen.pdf (21 pp.)]  Microlocal short-time subtraction, core-to-bulk matching, TF nonreturn
        │
        ├──► [period.pdf (11 pp.)]     Turning-sphere Airy term -(1-x)/36 & closed-orbit +4/9 law
        │           │
        │           └──► [transition.pdf (10 pp.)]  One-body weak-screening crossover a^2/h
        ▼
[hartree.pdf (18 pp.)] Self-consistent rHF operator A = -h^2 Δ/2 + V_h with exact trace N
        │
        ├──► [neutral.pdf (53 pp.)]    True many-body neutral endpoint x = 1: B(1) = 17/(108 π^2)
        │
        └──► [ions.pdf (14 pp.)]       True many-body positive ions 0 < x < 1: B(x) = (20-3x)/(108 π^2)
                    │
                    └──► [ionlimit.pdf (13 pp.)]  True many-body joint limit N->∞, x=N/Z->0 & c_* crossing
```

---

## 3. Step-by-Step Walkthrough of the Proof (Without Telegraph Jumps)

### Step 1 — Why We Cannot Simply Plug the Thomas–Fermi Density into an Asymptotic Formula

In a genuine many-electron positive ion or neutral atom, the exact Kohn–Sham exchange energy at the interacting ground-state density $n_{N,Z}$ is defined via the fixed-$N$ ensemble constrained search:
$$F_\lambda[n] = \min_{\Gamma \mapsto n} \operatorname{Tr}\Gamma(T + \lambda V_{ee}), \qquad E_x[n] = \left.\partial_{\lambda,+} F_\lambda[n]\right|_{\lambda=0} - J(n).$$
By trace-norm compactness on finite-kinetic-energy states of fixed density (`neutral.pdf` Sec. 1), $\partial_{\lambda,+} F_0[n]$ equals the minimum electron–electron repulsion $\langle V_{ee}\rangle_{\Gamma_0}$ over all $N$-electron kinetic-energy minimizers $\Gamma_0 \mapsto n_{N,Z}$.

Two fundamental obstacles separate this true many-body quantity from a naive Thomas–Fermi model calculation:
1. **Non-idempotency and pair correlation inside fractional shells:** A kinetic minimizer $\Gamma_0$ reproducing $n_{N,Z}$ need not be a single Slater determinant; its one-body density matrix $\gamma_0$ can have fractional eigenvalues $0 < \lambda_k < 1$ near the Fermi level, and on that fractional subspace Wick's theorem does not determine the two-body repulsion $\langle V_{ee}\rangle_{\Gamma_0}$ from $\gamma_0$ alone! (Indeed, our companion counterexample `phase.pdf` constructs two states with the *exact same* 1-RDM whose Coulomb expectation values differ by $\Theta(Z)$!)
2. **Non-smoothness and moving turning boundaries in positive ions:** For $0 < x < 1$, the limiting Thomas–Fermi ionic potential $V_{\mathrm{TF},x}(r)$ vanishes on a finite sphere $r = R_0(x)$ where $n_{\mathrm{TF},x}(r) \propto (R_0 - r)_+^{3/2}$ is only $C^{1,1/2}$, not $C^\infty$. Worse, covering an Airy turning layer of thickness $h^{2/3}$ around $R_0$ by local balls of radius $h^{2/3}$ requires $O(h^{-4/3})$ patches, so any naive patchwise $O(1)$ remainder would blow up as $O(h^{-4/3})$!

### Step 2 — Self-Consistent Reduced Hartree–Fock Reference & Many-Body Excitation Budget (`hartree.pdf`, `neutral.pdf` Part I, `ions.pdf` Secs. 2–3)

Instead of trying to invert a Kohn–Sham potential for $n_{N,Z}$, we introduce the **self-consistent radial reduced Hartree–Fock (rHF) minimizer** $F$ of trace $N$ (minimizing kinetic plus direct Hartree energy without exchange):
$$A = -\frac{1}{2}h^2\Delta + V_h(r), \qquad V_h(r) = \mu_h - \frac{1}{r} + h^3(n_F * |\cdot|^{-1})(r), \qquad P = \mathbf{1}_{A < 0} \le F \le \mathbf{1}_{A \le 0}.$$
- Comparing the true many-body ground energy and the Solovej–Spitzer Scott semiclassical expansion against $F$ yields the **excitation budget**:
  $$G(\gamma) := \operatorname{Tr}|A|\big(Q\gamma Q + P(1-\gamma)P\big) \le C\,h L, \qquad h^3 J(n_{N,Z} - n_F) \le C\,h L,$$
  both for the true ground-state 1-RDM $\gamma$ and for any kinetic minimizer $\gamma_0 \mapsto n_{N,Z}$ (since $\gamma$ and $\gamma_0$ share the exact same density $n_{N,Z}$, so the multiplication part $V_h$ of $A$ cancels identically in $\operatorname{Tr} A(\gamma - \gamma_0)$!).
- **Eliminating fractional-subspace pair correlations (`neutral.pdf` Sec. 2 / `neutral_many.tex`, `ions.pdf` Sec. 5):**  
  Because $n_{N,Z}$ is spherically symmetric, we may average the kinetic-minimizing ensemble over spatial and spin rotations and decompose $\gamma_0$ by angular momentum $\ell$. Within each fixed $(\ell, m, \sigma)$ radial channel, how many states can be fractionally occupied? By ordering radial occupations within each angular channel and using a three-block spectral split ($A < -\tau$, $|A| \le \tau$, $A > \tau$) combined with fermionic anticommutation bounds, we prove that the rank and energy-weighted variance of the fractional window are too small to contribute at order $Z\ln Z$:
  $$\big|\big(E_x[n_{N,Z}] - E_x^{\mathrm{LDA}}[n_{N,Z}]\big) - \big(E_x^{\mathrm{Fock}}[n_F] - E_x^{\mathrm{LDA}}[n_F]\big)\big| = o(Z\ln Z).$$
  This rigorously reduces the true many-body problem at $n_{N,Z}$ to the Fock exchange residual of the self-consistent radial projector $P$ (plus at most one partially filled degenerate boundary shell of $F - P$, which contributes $O(Z) = o(Z\ln Z)$).

### Step 3 — Four-Zone Semiclassical Evaluation on the Self-Consistent Ionic Field (`screen.pdf`, `period.pdf`, `ions.pdf` Secs. 3–4)

On the self-consistent rHF operator $A = -\frac{1}{2}h^2\Delta + V_h(r)$, Newton's theorem gives $V_h'(r) = q_h(r)/r^2$ with enclosed net charge $q_h(r) = 1 - h^3\int_{|y|<r} n_F(y)\,d^3y \in [1 - N/Z, 1]$. Because $N/Z \to x < 1$, the chemical shift $\mu_h$ is strictly positive and bounded away from $0$, so $V_h(r)$ has a **unique classical turning sphere $r = R_h \to R_0(x) \in (0, \infty)$** with non-degenerate slope $V_h'(R_h) = (1 - N/Z)/R_h^2 \to (1 - x)/R_0(x)^2 > 0$.

1. **Nuclear Core & Shrinking Annuli ($0 < r \lesssim d$, $h^2 \ll d \ll 1$, `screen.pdf` & `neutral_core.tex`):**  
   Rescaling into Scott coordinates $z = x_{\mathrm{TF}}/h^2$, $V_h$ approaches the bare Coulomb potential $-1/|z|$. Matching dyadic shells between fixed Scott radii and small TF radii $d$ yields the universal unscreened Coulomb core logarithm **$+\frac{7}{12}\ln(1/h)$** in the Slater gauge.
2. **Smooth Screened Interior ($d \le r \le R_h - \delta$, `screen.pdf` Theorem 1 & `ions.pdf` Sec. 2):**  
   - **Short flight times ($|\tau| \le \tau_0$):** Subtracting the local Dirac-LDA exchange density cancels the leading $h^{-2}$ Thomas–Fermi singularity pointwise and leaves $\frac{1}{9}\Delta V_h\,\ln(1/h)\,\frac{d^3x}{4\pi}$ in the Slater gauge (`Theorem 1` & `Proposition 3` of `screen.pdf`, where spectral smoothing cancels against the LDA variation). Away from the nucleus, $V_h(r) = \mu_h - \frac{1}{r} + (\rho_F * |\cdot|^{-1})(r)$ with $\rho_F = h^3 n_F$ satisfies Poisson's equation $\Delta V_h = -4\pi \rho_F \le 0$, so integrating over the screened interior gives $\int_{d < r < R_h} \frac{\Delta V_h}{9}\,\frac{d^3x}{4\pi} = -\frac{1}{9}\int_{d < r < R_h} \rho_F\,d^3x \to -\frac{x}{9}$.
   - **Long flight times ($|\tau| > \tau_0$) — Nonreturn proof (`screen.pdf` Proposition 6 & `ions.pdf` Sec. 2):** Because $q_h(r) = 1 - h^3\int_{|y|<r} n_F$ is strictly decreasing wherever $n_F > 0$, the radial classical action derivative $\partial_J \Theta(J)$ of the apsidal angle $\Theta(J) = 2\int_{r_-}^{r_+} \frac{J\,dr}{r^2\sqrt{-2V - J^2/r^2}}$ is non-constant; hence the set of angular momenta $J$ producing closed periodic orbits on $E = 0$ has **measure zero**. Therefore long-time propagator returns contribute $o(\ln(1/h))$ (unlike the Bohr atom where $\Theta(J) \equiv 2\pi$ for all $J$!).
3. **Ionic Turning Layer ($|r - R_h| \le \delta$, `period.pdf` & `ions.pdf` Sec. 4):**  
   To avoid summing $O(h^{-4/3})$ three-dimensional balls over the turning sphere, `ions.pdf` exploits **exact spherical symmetry first**, reducing the two-point exchange integral near $R_h$ to radial partial waves $\ell \lesssim R_h \sqrt{2\delta}/h$ before applying the 1D uniform Airy Langer comparison across the linear turning point $V_h(r) \approx V_h'(R_h)(r - R_h)$. Integrating the planar Airy-gas edge residual ($-\frac{1}{36}|\nabla V_h(R_h)|$ per unit normalized area $dS / 4\pi = R_h^2$) gives
   $$-\frac{1}{36}\,R_h^2 V_h'(R_h) = -\frac{1 - N/Z}{36} \xrightarrow{Z\to\infty} -\frac{1 - x}{36}.$$
4. **Forbidden Exterior ($r > R_h + \delta$):** Exponential Agmon decay of eigenfunctions below $-\mu_h < 0$ makes the exterior contribution $O(h^\infty)$.

Combining the three active regions and substituting $\ln(1/h) = \frac{1}{3}\ln Z$ proves Theorem 1 of `ions.pdf`:
$$\Delta E_x(N,Z) = -\frac{Z}{\pi^2}\left(\frac{7}{12} - \frac{x}{9} - \frac{1-x}{36}\right)\frac{\ln Z}{3} + o(Z\ln Z) = -\frac{20 - 3x}{108\pi^2}\,Z\ln Z + o(Z\ln Z).$$

---

## 4. The Vanishing-Screening Crossover ($N \to \infty$, $x = N/Z \to 0$) and Critical Shell Crossing

To complete the physical picture near $x = 0$, [`../papers/ionlimit.pdf`](../papers/ionlimit.pdf) and [`../papers/transition.pdf`](../papers/transition.pdf) solve the joint limit $N \to \infty$, $x = N/Z \to 0$:

![Weak-screening Kepler level shift and critical shell crossing c_*]( ../figures/ion_split.png )

1. **Logarithmic crossover law (`Theorem 1` of [`../papers/ionlimit.pdf`](../papers/ionlimit.pdf)):**  
   At weak screening $x \ll 1$, classical Kepler ellipses precess by an angle $O(x)$ per period, so coherent returns survive over distances/scales between $x$ and $1$ whenever $x \gg h = O(N^{-1/3})$, accumulating $\frac{4}{9}\ln(1/x)$ instead of $\frac{4}{9}\ln(1/h)$. When $x \lesssim O(N^{-1/3})$, screening splits the $\ell$-degeneracy of the outermost principal shell $K$ without destroying inter-shell Kepler return, and exact linear-plus-quadratic cancellation across angular-momentum subshells (`transition.pdf` Sec. 3) saturates the coefficient at the Bohr value $1$:
   $$\frac{-3\pi^2\Delta E_x(N,Z)}{Z\ln N} = \frac{5}{9} + \frac{4}{9}\min\!\left\{1,\; \frac{\ln(1/x)}{\frac{1}{3}\ln(3N/2)}\right\} + o(1).$$
2. **Critical principal-shell overlap constant $c_*$ (`Theorem 2` of [`../papers/ionlimit.pdf`](../papers/ionlimit.pdf)):**  
   Along magic Bohr electron numbers $N = \frac{1}{3}K(K+1)(2K+1)$ with $x = c\,(3N/2)^{-1/3}$, the self-consistent Hartree perturbation lifts low-$\ell$ penetrating orbitals of shell $K$ less than high-$\ell$ circular orbitals according to the Kepler orbital mean (`code/split_ion.py`):
   $$a(j) = \int_0^\pi \frac{d\theta}{\pi}\,(1 - \sqrt{1-j^2}\cos\theta)\big(v_H(1 - \sqrt{1-j^2}\cos\theta) - \tfrac{1}{2}\big), \qquad j = \frac{\ell + 1/2}{K}.$$
   Shell $K$ first overlaps shell $K+1$ precisely at
   $$c_* = \big(a(1) - a(0)\big)^{-1} = \left(\frac{112}{9\pi^2} - \frac{10}{3\pi}\right)^{-1} \approx 5.003680533860977,$$
   matching our self-consistent rHF `SplitIon` calculations up to $K = 84$ ($N = 399{,}868$ electrons) in the figure above.

---

## 5. Summary of Independent Numerical Verification (`verify.py`)

While the theorem is purely analytical, [`../verify.py`](../verify.py) executes live solver checks and audits 431 positive-ion calculations (`results/ion_both.csv`) plus neutral spatial-probe calculations (`results/resolved_slopes.csv`):

| Electron Fraction $x = N/Z$ | Conjectured $3\pi^2 B_{\mathrm{conj}}(x) = 1 - \frac{x}{4}$ | **Proved $3\pi^2 B(x) = \frac{5}{9} - \frac{x}{12}$** | Large-$Z$ TF Numerical Slope ($k_{\min}=60\text{--}88$) | Self-Consistent rHF Slope ($k_{\min}=36\text{--}60$) |
|---:|---:|---:|---:|---:|
| $x \to 0^+$ (fixed $x$, $Z\to\infty$) | $1.00000$ | **$0.55556$ ($\frac{5}{9}$)** | $0.554$ (Yukawa) | — |
| $x = \frac{1}{8}$ (above $c_*$ scale $Z^{1/3} > 75$) | $0.96875$ ($\frac{31}{32}$) | **$0.54514$ ($\frac{157}{288}$)** | $0.585\text{--}0.614$ (approaching from above $c_*$) | $0.669\text{--}0.715$ (crossing $c_*$ at $Z^{1/3}\approx 75$) |
| $x = \frac{1}{2}$ ($Z$ up to $4.09\times 10^6$) | $0.87500$ ($\frac{7}{8}$) | **$0.51389$ ($\frac{37}{72}$)** | **$0.513\text{--}0.546$** | **$0.515\text{--}0.544$** |
| $x = \frac{7}{8}$ ($Z$ up to $2.19\times 10^6$) | $0.78125$ ($\frac{25}{32}$) | **$0.48264$ ($\frac{139}{288}$)** | **$0.495\text{--}0.503$** | **$0.505\text{--}0.529$** |
| $x = 1$ (neutral, $Z$ up to $1.91\times 10^8$) | $0.75000$ ($\frac{3}{4}$) | **$0.47222$ ($\frac{17}{36}$)** | **$0.4783$** ($256 \le k \le 576$) | **$0.4877$** ($96 \le k \le 160$) |
