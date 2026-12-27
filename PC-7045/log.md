# Verification & Packaging Log for PC-7045

1. **Transitive Proof Chain Compilation (`papers/`)**:
   - Compiled all 19 companion manuscripts (58 `.tex` source files, 345 pages total) with TeX Live 2024 `pdflatex` (`0` undefined references, `0` citation warnings).
2. **Outward-Rounded Ball-Arithmetic & Classical Flight Verification (`code/`, `results/`)**:
   - Verified 192-bit `python-flint` / `Arb` ball enclosures for the hydrogenic Scott core constant $C_S = 0.0432013401546200056 \pm 4.30\times 10^{-20}$, Clausen gauge shift $C_1 - C_{\mathrm{av}}$, and smooth charge-averaging moments (`pc6156_moments.json`).
   - Verified cutoff independence of the classical Fermi-surface travel-time finite-part integral $C_* \approx 1.273734$ ($\Delta C_X = C_*/\pi^2 \approx 0.1290562\ \mathrm{Ha}$) across $\delta \in [10^{-4}, 10^{-2}]$.
3. **Closed-Shell Noble-Gas & Large-$Z$ Quantum Audit**:
   - Solved full spherical Hartree–Fock across 24 closed-shell noble-gas and subshell-closed atoms (`He` through `Og` and up to $Z = 460$, verifying `partial == 0` on all 12 noble gases), audited 52 neutral full-HF and 52 frozen-rHF runs up to $Z = 1{,}404{,}928$, self-consistent rHF up to $Z = 4{,}096{,}000$, and neutral TF spectral projections up to $Z = 191{,}102{,}774$.
4. **Deterministic Replay & Redaction**:
   - Verified bit-identical 2-pass offline execution of `verify.py` (`PYTHONDONTWRITEBYTECODE=1`, zero cache residue) and validated redacted `pc-trace/1` trajectory in `trace/`.
