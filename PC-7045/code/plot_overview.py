"""Generate noble_closed_shells.csv and publication-grade synthesis figure pc7045_overview.{pdf,png}."""
from __future__ import annotations

import csv
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CODE_DIR = ROOT / "code"
RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"

if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))


def compute_noble_closed_shells() -> list[dict]:
    import fock_scf

    targets = [
        ("He", 2, "noble_gas"),
        ("Be", 4, "subshell"),
        ("Ne", 10, "noble_gas"),
        ("Mg", 12, "subshell"),
        ("Ar", 18, "noble_gas"),
        ("Ca", 20, "subshell"),
        ("Zn", 30, "subshell"),
        ("Kr", 36, "noble_gas"),
        ("Sr", 38, "subshell"),
        ("Cd", 48, "subshell"),
        ("Xe", 54, "noble_gas"),
        ("Ba", 56, "subshell"),
        ("Yb", 70, "subshell"),
        ("Hg", 80, "subshell"),
        ("Rn", 86, "noble_gas"),
        ("Ra", 88, "subshell"),
        ("Cn", 112, "subshell"),
        ("Og", 118, "noble_gas"),
        ("Z120", 120, "subshell"),
        ("Z168", 168, "noble_gas"),
        ("Z218", 218, "noble_gas"),
        ("Z290", 290, "noble_gas"),
        ("Z362", 362, "noble_gas"),
        ("Z460", 460, "noble_gas"),
    ]
    rows = []
    for sym, z, family in targets:
        M = max(108, int(5.8 * (z ** (1.0 / 3.0)) + 48))
        row = fock_scf.solve_one(f"Z{z}:{M}:1.42:3")
        row["symbol"] = sym
        row["family"] = family
        rem17 = float(row["D"]) - (17.0 / 36.0) * math.log(z) / 3.0
        print(
            f"  {sym:5s} Z={z:4d} partial={int(row['partial'])} "
            f"D={float(row['D']):.6f} D-(17/36)ln(k)={rem17:.6f} rHFD={float(row['rHFD']):.6f}",
            flush=True,
        )
        rows.append(row)

    fields = ["symbol", "family"] + [k for k in rows[0].keys() if k not in ("symbol", "family")]
    out_csv = RES_DIR / "noble_closed_shells.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    return rows


def _read_csv(name: str) -> list[dict]:
    with (RES_DIR / name).open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def build_overview_figure() -> None:
    plt.rcParams.update(
        {
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "font.size": 8.6,
            "axes.labelsize": 9.2,
            "axes.titlesize": 9.4,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.0,
            "axes.linewidth": 0.8,
        }
    )

    navy = "#163a5f"
    teal = "#1b7f79"
    crimson = "#b8332a"
    gold = "#c07d12"
    slate = "#5b6770"

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.65), gridspec_kw={"wspace": 0.27})

    # ---------------- Panel a: Spatial probe decomposition 7/12 - m_R/9 -> 17/36 ----------------
    res_slopes = _read_csv("resolved_slopes.csv")
    tf_pts = sorted(
        [
            (float(r["mass"]), float(r["slope"]))
            for r in res_slopes
            if r["model"] == "TF" and int(r["first"]) == 96
        ],
        key=lambda t: t[0],
    )
    rhf_pts = sorted(
        [
            (float(r["mass"]), float(r["slope"]))
            for r in res_slopes
            if r["model"] == "rHF" and int(r["first"]) == 96
        ],
        key=lambda t: t[0],
    )

    m_grid = np.linspace(0.0, 1.04, 200)
    ax1.plot(
        m_grid,
        7.0 / 12.0 - m_grid / 9.0,
        color=navy,
        lw=1.75,
        label=r"Proved law $\frac{7}{12}-\frac{1}{9}m_R \to \frac{17}{36}$",
    )
    ax1.axhline(
        0.75,
        color=crimson,
        ls="--",
        lw=1.25,
        label=r"Disproved conjecture $3\pi^2\Delta B_X^{\mathrm{conj}}=\frac{3}{4}$",
    )
    ax1.axhline(17.0 / 36.0, color=slate, ls=":", lw=0.9)

    ax1.plot(
        [p[0] for p in tf_pts],
        [p[1] for p in tf_pts],
        "o",
        ms=5.2,
        mfc="white",
        mec=navy,
        mew=1.2,
        label=r"Neutral TF ($96\leq Z^{1/3}\leq 576$, $Z\leq 1.91\times 10^8$)",
    )
    ax1.plot(
        [p[0] for p in rhf_pts],
        [p[1] for p in rhf_pts],
        "^",
        ms=5.0,
        mfc=teal,
        mec=teal,
        alpha=0.88,
        label=r"Self-consistent rHF ($96\leq Z^{1/3}\leq 160$)",
    )

    ax1.annotate(
        r"Nuclear core $+\frac{7}{12}\approx 0.5833$",
        xy=(0.0, 7.0 / 12.0),
        xytext=(0.07, 0.625),
        fontsize=7.9,
        color=navy,
        arrowprops=dict(arrowstyle="->", lw=0.75, color=navy),
    )
    ax1.annotate(
        r"Neutral total $\frac{17}{36}\approx 0.4722$" + "\n" + r"($\Delta B_X=\frac{17}{108\pi^2}$)",
        xy=(1.0, 17.0 / 36.0),
        xytext=(0.48, 0.402),
        fontsize=7.9,
        color=navy,
        arrowprops=dict(arrowstyle="->", lw=0.75, color=navy),
    )

    ax1.set_xlim(-0.03, 1.06)
    ax1.set_ylim(0.38, 0.80)
    ax1.set_xlabel("Enclosed Thomas\u2013Fermi electron fraction " + r"$m_R = \int e^{-(r/R)^2}\rho_{\mathrm{TF}}\,d^3x$")
    ax1.set_ylabel(r"Logarithmic slope $3\pi^2\Delta B_X(f_R)$")
    ax1.set_title(r"a  Spatial decomposition of $\Delta B_X = \frac{17}{108\pi^2}$", loc="left", pad=6, fontweight="bold")
    ax1.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95, edgecolor="#d0d7de")
    ax1.grid(True, ls=":", lw=0.45, alpha=0.55)

    # ---------------- Panel b: Logarithm-subtracted O(Z) constant & closed-shell noble gases ----------------
    c_fits = _read_csv("combined_fits.csv")
    c_star = float(
        next(r["cl"] for r in c_fits if r["system"] == "TF" and float(r["radius"]) > 1e8)
    )

    c_win = _read_csv("combined_windows.csv")
    tf_tot = sorted(
        [(float(r["k"]), float(r["D"])) for r in c_win if r["system"] == "TF" and float(r["radius"]) > 1e8 and float(r["k"]) >= 6],
        key=lambda t: t[0],
    )
    rhf_tot = sorted(
        [(float(r["k"]), float(r["D"])) for r in c_win if r["system"] == "rHF" and float(r["radius"]) > 1e8 and float(r["k"]) >= 4],
        key=lambda t: t[0],
    )
    # Append ultra-large TF points from resolved_high.csv if present
    res_high = _read_csv("resolved_high.csv")
    tf_high_map = {float(k): d for k, d in tf_tot}
    for r in res_high:
        if r.get("model", "TF") == "TF" and float(r.get("R", r.get("radius", 0))) > 1e8:
            kk = float(r["k"])
            dd = float(r["D"])
            tf_high_map[kk] = dd
    tf_all = sorted(tf_high_map.items())

    hf_rows = []
    for fn in ("fock1.csv", "fock2a.csv", "fock2b.csv", "fock3.csv"):
        for r in _read_csv(fn):
            if not str(r["job"]).startswith("Z"):
                hf_rows.append((float(r["k"]), float(r["D"])))
    hf_rows.sort(key=lambda t: t[0])

    noble_rows = [
        r for r in _read_csv("noble_closed_shells.csv")
        if int(float(r["partial"])) == 0 and r["family"] == "noble_gas"
    ]

    ax2.axhline(
        c_star,
        color=gold,
        ls="--",
        lw=1.5,
        label=rf"Analytical core + flight $C_* \approx {c_star:.4f}$ ($\Delta C_X = C_*/\pi^2$)",
    )

    k_tf = np.array([t[0] for t in tf_all])
    d_tf = np.array([t[1] for t in tf_all])
    ax2.plot(
        k_tf,
        d_tf - (17.0 / 36.0) * np.log(k_tf),
        "o",
        ms=3.6,
        mfc="white",
        mec=navy,
        mew=0.9,
        alpha=0.85,
        label=r"Prescribed TF ($Z \leq 1.91\times 10^8$)",
    )

    k_rhf = np.array([t[0] for t in rhf_tot])
    d_rhf = np.array([t[1] for t in rhf_tot])
    ax2.plot(
        k_rhf,
        d_rhf - (17.0 / 36.0) * np.log(k_rhf),
        "^",
        ms=3.8,
        mfc=teal,
        mec=teal,
        alpha=0.80,
        label=r"Self-consistent rHF ($Z \leq 4.10\times 10^6$)",
    )

    k_hf = np.array([t[0] for t in hf_rows])
    d_hf = np.array([t[1] for t in hf_rows])
    ax2.plot(
        k_hf,
        d_hf - (17.0 / 36.0) * np.log(k_hf),
        "D",
        ms=3.3,
        mfc=crimson,
        mec=crimson,
        alpha=0.78,
        label=r"Full spherical HF ($10^3 \leq Z \leq 1.40\times 10^6$)",
    )

    # Also show what subtracting (3/4) ln(k) does on TF: diverges downward!
    ax2.plot(
        k_tf,
        d_tf - 0.75 * np.log(k_tf),
        ":",
        color=crimson,
        lw=1.2,
        label=r"Subtracting $\frac{3}{4}\ln Z^{1/3}$ (diverges as $-\frac{5}{18}\ln Z^{1/3}$)",
    )

    k_nb = np.array([float(r["k"]) for r in noble_rows])
    d_nb = np.array([float(r["D"]) for r in noble_rows])
    rem_nb = d_nb - (17.0 / 36.0) * np.log(k_nb)
    ax2.plot(
        k_nb,
        rem_nb,
        "*",
        ms=7.8,
        mfc="#ffd166",
        mec="#7a4900",
        mew=0.85,
        zorder=6,
        label="Closed-shell noble gases (He\u2013Og, " + r"$Z\leq 460$)",
    )

    offsets = {
        "He": (5, -9),
        "Ne": (5, -9),
        "Ar": (-17, 6),
        "Kr": (5, -10),
        "Xe": (-17, 6),
        "Rn": (5, -10),
        "Og": (-17, 7),
    }
    for r, kk, yy in zip(noble_rows, k_nb, rem_nb):
        sym = r["symbol"]
        if sym in offsets:
            ax2.annotate(
                sym,
                xy=(kk, yy),
                xytext=offsets[sym],
                textcoords="offset points",
                fontsize=6.9,
                color="#5a3500",
                fontweight="bold",
            )

    ax2.set_xscale("log")
    ax2.set_xlim(1.1, 700.0)
    ax2.set_ylim(-0.55, 1.48)
    ax2.set_xticks([1.26, 2.15, 4.90, 10, 32, 100, 258, 576])
    ax2.set_xticklabels(["1.3", "2.2", "4.9", "10", "32", "100", "258", "576"])
    ax2.set_xlabel(r"Inverse semiclassical scale $Z^{1/3} = 1/h$")
    ax2.set_ylabel(r"$\mathcal{D}_h - b\ln(Z^{1/3})$  (units of $Z/\pi^2\ \mathrm{Ha}$)")
    ax2.set_title(r"b  Convergence to $C_*$ & $O(Z)$ shell cancellation", loc="left", pad=6, fontweight="bold")
    ax2.legend(loc="lower left", fontsize=6.9, frameon=True, framealpha=0.95, edgecolor="#d0d7de")
    ax2.grid(True, ls=":", lw=0.45, alpha=0.55)

    fig.tight_layout()
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / "pc7045_overview.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / "pc7045_overview.png", dpi=260, bbox_inches="tight")
    plt.close(fig)
    print("Saved figures/pc7045_overview.pdf and figures/pc7045_overview.png")


if __name__ == "__main__":
    if "--compute-noble" in sys.argv or not (RES_DIR / "noble_closed_shells.csv").exists():
        compute_noble_closed_shells()
    build_overview_figure()
