# [PC-7045] Analytic Large-$Z$ Two-Term Beyond-LDA Exchange Expansion $\Delta E_X(Z) = -\frac{17}{108\pi^2}Z\ln Z - \frac{C_*}{\pi^2}Z + o(Z)$ and $O(Z)$ Shell Cancellation in Neutral Atoms

Complete analytical resolution, outward-rounded `Arb` core ball-arithmetic certificate, classical Fermi-surface travel-time finite-part evaluation, and closed-shell noble-gas Hartree–Fock verification for [Physics Commons Problem **PC-7045**](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7045) (*Claim: Full solution*).

![Master synthesis of PC-7045 spatial probe decomposition, closed-shell noble-gas trajectory, and convergence to C_*](figures/pc7045_overview.png)

## Summary of Main Results

For a nonrelativistic neutral Coulomb atom of nuclear charge $+Ze$ and $N = Z$ spin-$\frac{1}{2}$ electrons in $\mathbb{R}^3$ (Hartree atomic units), let $n_Z$ be the rotationally and spin-averaged exact ground-state electron density ($n_\uparrow = n_\downarrow = \frac{1}{2}n_Z$), let $E_X[n_Z] = \partial_{\lambda,+}F_\lambda[n_Z]\big|_{\lambda=0} - J(n_Z)$ be the exact fixed-$Z$ ensemble constrained-search Kohn–Sham exchange energy, and let $E_X^{\mathrm{LDA}}[n_Z] = -\frac{3}{4}(3/\pi)^{1/3}\int_{\mathbb{R}^3} n_Z(\mathbf{r})^{4/3}\,d^3r$ be the uniform-gas local-density exchange functional evaluated on the **same density**.

Across our **27-paper** complete transitive proof closure in [`papers/`](papers/) (478 pages total, 0 unshipped local PDF references; see the theorem-by-theorem dependency index in [`submission/SOLUTION.md`](submission/SOLUTION.md)), we establish for **every integer $Z \to \infty$** ([`papers/transfer.pdf`](papers/transfer.pdf) Theorem 1; [`papers/finite.pdf`](papers/finite.pdf) Theorem 1; [`papers/scott.pdf`](papers/scott.pdf) Theorem 1; [`papers/neutral.pdf`](papers/neutral.pdf) Theorem 1):
$$\Delta E_X(Z) := E_X[n_Z] - E_X^{\mathrm{LDA}}[n_Z] = -\Delta B_X\,Z\ln Z - \Delta C_X\,Z + o(Z),$$
with:

1. **Leading Logarithmic Coefficient (Concurrent with Qiu, Dec 2026; Independent Self-Contained Proof in [`papers/neutral.pdf`](papers/neutral.pdf) Theorem 1 & [`papers/profile.pdf`](papers/profile.pdf) Theorem 1):**
   $$\Delta B_X = \frac{17}{108\pi^2} \approx 0.015948704833,$$
   decomposing spatially in units of $\frac{1}{3\pi^2}$ ($3\pi^2\Delta B_X = \frac{17}{36}$) as **$+\frac{7}{12}\delta_0 - \frac{1}{9}\rho_{\mathrm{TF}}$** in the Slater single-electron exchange-hole localization (and **$+\frac{3}{4}\delta_0 - \frac{5}{18}\rho_{\mathrm{TF}}$** in the pair-midpoint Wigner localization). This leading logarithmic term was obtained concurrently in J. Qiu's preprints (Zenodo `10.5281/zenodo.25234849` v1, 15 Dec 2026; `10.5281/zenodo.25314882` v2, 17 Dec 2026) with the same density in both exchange energies; [`papers/neutral.pdf`](papers/neutral.pdf) provides an independent self-contained proof via a trace-$Z$ self-consistent Hartree reference. The new additions claimed here beyond Qiu are the analytical linear $O(Z)$ coefficient $\Delta C_X = C_*/\pi^2$ and the uniform $o(Z)$ remainder / cancellation of $O(Z)$ shell oscillations below.

2. **Exact Analytical Formula and High-Resolution Sampling Range of the Linear Coefficient $\Delta C_X = C_*/\pi^2$ ([`papers/finite.pdf`](papers/finite.pdf) Theorem 1; [`papers/scott.pdf`](papers/scott.pdf) Theorems 1 & 4, Proposition 6):**
   $$\Delta C_X = \frac{C_*}{\pi^2} \approx 0.12906\ \mathrm{Ha}\quad (\text{sampling range } 0.129049\text{--}0.129304\ \mathrm{Ha}), \qquad C_* = C_S + \int_0^\infty \left[r^2 \mathfrak{x}(r) - \frac{7}{24r}\,\mathbf{1}_{r < 1}\right] dr \approx 1.2737\quad (1.273666\text{--}1.276174)$$
   *(finest two-grid mesh `off6` at $\delta = 0.003$: $C_* = 1.273734$, $\Delta C_X = 0.129056\ \mathrm{Ha}$. Across all 15 high-resolution two-grid mesh/shift/cutoff samples `off4..off6` with $\delta \in [10^{-4}, 10^{-2}]$, $C_* \in [1.273666, 1.276174]$ and $\Delta C_X \in [0.129049, 0.129304]\ \mathrm{Ha}$ — a high-resolution numerical sampling range, **not** a rigorous error bound; including the coarser single-grid `off3` widens $C_*$ to $[1.270004, 1.276174]$. By contrast, the core constant $C_S$ below has a rigorous outward-rounded 192-bit `Arb` interval enclosure)*, where:
   - $C_S \in [0.0432013401546200056 \pm 4.30\times 10^{-20}]$ is the infinite-shell hydrogenic Scott core exchange constant enclosed by outward-rounded 192-bit `Arb` ball arithmetic ([`code/core_cert.py`](code/core_cert.py), [`results/core_bounds.json`](results/core_bounds.json)) via the exact Clausen gauge shift $C_1 - C_{\mathrm{av}} = 0.3586115922385825653925965\dots$;
   - $\mathfrak{x}(r) = \mathfrak{F}(r) + \frac{\Delta V_{\mathrm{TF}}(r)}{9}\big(\ln(2p(r)^2) + \gamma_E - 3\big)$ is the convergent classical zero-energy Fermi-surface travel-time Hadamard finite-part integral in the neutral Thomas–Fermi potential ([`code/exchange_flight.py`](code/exchange_flight.py) for `off1..off3`, [`code/flight_batch.py`](code/flight_batch.py) for `off4..off6`, [`code/kepler_tf.py`](code/kepler_tf.py), and [`results/flight_manifest.json`](results/flight_manifest.json)).

3. **Cancellation of $O(Z^{4/3})$ and $O(Z)$ Shell Oscillations & Noble-Gas Closed-Shell Audit ([`papers/transfer.pdf`](papers/transfer.pdf) Proposition 2; [`papers/scott.pdf`](papers/scott.pdf) Theorem 1; [`results/noble_closed_shells.csv`](results/noble_closed_shells.csv)):**
   - Subtracting $E_X^{\mathrm{LDA}}$ at the **same interacting density $n_Z$** cancels both the $O(1/s)$ hydrogenic core shell oscillation $-\frac{3}{2}\sin(2\sqrt{8s})$ (`scott.pdf` Theorem 1) and the first-order valence shell-filling variation $\int v_P(n_Z - n_P)$ (`transfer.pdf` Proposition 2), leaving an $o(Z)$ remainder across **all** integers $Z \to \infty$ (zero $O(Z)$ shell dependence).
   - Full spherical Hartree–Fock calculations across 12 closed-shell noble gases from $\mathrm{He}(2)$ through $\mathrm{Og}(118)$ and $Z = 460$ (`partial == 0`, strict pure-state Slater determinants) plus 52 neutral atoms up to $Z = 1{,}404{,}928$, self-consistent rHF up to $Z = 4{,}096{,}000$, and neutral TF projections up to $Z = 191{,}102{,}774$ explain why $\mathrm{Ar}\text{--}\mathrm{Og}$ fits ($18 \le Z \le 118$) yielded an apparent inflated slope $0.7675 \approx \frac{3}{4}$ ($\frac{1}{4\pi^2}$) while $\mathcal{D}_h - \frac{17}{36}\ln(Z^{1/3})$ converges monotonically to $C_* \approx 1.273734$.

## Directory Contents

- [`submission/SOLUTION.md`](submission/SOLUTION.md): Human-readable master mathematical guide with cross-paper proof architecture, unified notation/gauge conversion table, physical motivation, comparison against `#5632` and Qiu (2026), and embedded figures.
- [`papers/`](papers/): Complete transitive closure of **27 zero-warning compiled PDFs (478 pages)** + full LaTeX sources (0 unshipped local references): core exchange proof chain (`transfer.pdf`, `finite.pdf`, `scott.pdf`, `neutral.pdf`, `profile.pdf`, `hartree.pdf`, `screen.pdf`, `frontier.pdf`, `shell.pdf`, `weight.pdf`, `order.pdf`, `bridge.pdf`, `correlation.pdf`, `logcorr.pdf`, `matching.pdf`, `main.pdf`, `design.pdf`) plus companion drafts including the three newly bundled files (`constant.pdf`, `relax.pdf`, `phase.pdf`, alongside `scalar.pdf`, `minimum.pdf`, `represent.pdf`, `gradient.pdf`, `working.pdf`, `diagonal.pdf`, `partial.pdf`). Note that the main exchange theorem (`transfer.pdf` Theorem 1) does not depend on `constant.pdf`, `relax.pdf`, or `phase.pdf`, which are cited only by `scalar.pdf` and `minimum.pdf`.
- [`figures/`](figures/): Publication-grade vector PDFs and PNGs (`pc7045_overview`, `matching`, `probes`, `profile`, `hartree`, `screen`, `bohr`).
- [`code/`](code/) & [`results/`](results/): Outward-rounded `Arb` core enclosure scripts, runnable single-grid and two-grid classical Fermi-surface travel-time finite-part integrators (`code/exchange_flight.py off1..off3`, `code/flight_batch.py off4..off6`, documented in `results/flight_manifest.json` with reference table `results/windows.csv`), radial rHF and full spherical HF solvers, and 31 benchmark JSON/CSV datasets up to $Z = 191{,}102{,}774$.
- [`verify.py`](verify.py) & [`verify.sh`](verify.sh): Deterministic 7-stage offline verification program (~4 s on one CPU core).
- [`check_output.txt`](check_output.txt): Bit-for-bit reproducible verification output.
- [`trace/`](trace/): Redacted `pc-trace/1` agent discovery trajectory (`manifest.json` + `session.jsonl`).

## One-Command Reproduction

```sh
python3 -m pip install -r requirements.txt
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```
