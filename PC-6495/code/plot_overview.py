"""Generate the 2-panel master physical & asymptotic overview figure for PC-6495."""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"


def main() -> None:
    plt.rcParams.update({
        "font.size": 9.8,
        "mathtext.fontset": "stix",
        "font.family": "STIXGeneral",
        "axes.titlesize": 11.0,
        "axes.labelsize": 10.5,
        "pdf.fonttype": 42,
    })

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.4, 3.85), layout="constrained", width_ratios=[1.18, 1.0])

    # Panel a: B(x) across x = N/Z in [0, 1] in units of 1/(3*pi^2)
    x = np.linspace(0.004, 1.0, 400)
    b_true = 5.0 / 9.0 - x / 12.0
    b_conj = 1.0 - x / 4.0
    b_nuc = np.full_like(x, 7.0 / 12.0)
    b_scr = -x / 9.0
    b_edg = -(1.0 - x) / 36.0

    ax.plot(x, b_conj, ls="--", lw=1.6, color="#7b3f98", label=r"Refuted conjecture $3\pi^2 B_{\mathrm{conj}}(x)=1-x/4$")
    ax.plot(x, b_true, lw=2.1, color="#1b4f72", label=r"Proved limit $3\pi^2 B(x)=\frac{5}{9}-\frac{x}{12}=\frac{20-3x}{36}$")
    ax.plot(x, b_nuc, ls=":", lw=1.2, color="#2e7d32", label=r"Nuclear core $+\frac{7}{12}$")
    ax.plot(x, 7.0 / 12.0 + b_scr, ls="-.", lw=1.15, color="#c06014", label=r"Core + TF bulk $\frac{7}{12}-\frac{x}{9}$")

    # Closed-shell Bohr point at x = 0 (unscreened Kepler closure +4/9)
    ax.scatter([0.0], [1.0], s=46, color="#1b4f72", zorder=7)
    ax.scatter([0.0], [5.0 / 9.0], s=42, facecolors="white", edgecolors="#1b4f72", lw=1.4, zorder=7)
    ax.annotate(
        "",
        xy=(0.015, 0.985),
        xytext=(0.015, 0.57),
        arrowprops=dict(arrowstyle="<->", color="#b03a2e", lw=1.15),
    )
    ax.text(0.035, 0.775, r"$+\frac{4}{9}$ Kepler-orbit" + "\nclosure jump at $x=0$", fontsize=8.4, color="#b03a2e", va="center")

    # Overlay large-Z numerical slopes from ion_windows.csv and neutral probes
    win_path = RESULTS / "ion_windows.csv"
    if win_path.exists():
        rows = list(csv.DictReader(win_path.open(encoding="utf-8")))
        tf_pts, sc_pts = [], []
        for target_eta, tf_start, sc_start in [(0.125, 88, 60), (0.5, 60, 48), (0.875, 60, 48)]:
            for r in rows:
                if r["selection"] == "all" and abs(float(r["eta"]) - target_eta) < 1e-9:
                    if r["system"] == "tf" and int(r["start"]) == tf_start:
                        tf_pts.append((target_eta, float(r["slope"])))
                    if r["system"] == "sc" and int(r["start"]) == sc_start:
                        sc_pts.append((target_eta, float(r["slope"])))
        if tf_pts:
            ax.scatter([p[0] for p in tf_pts], [p[1] for p in tf_pts], marker="o", s=34, facecolors="white", edgecolors="#1f618d", lw=1.2, zorder=8, label="TF numerical slope")
        if sc_pts:
            ax.scatter([p[0] for p in sc_pts], [p[1] for p in sc_pts], marker="^", s=34, color="#ca562c", zorder=8, label="Self-consistent rHF slope")

    # Neutral x=1 point
    ax.scatter([1.0], [17.0 / 36.0], marker="D", s=38, color="#1b4f72", zorder=8)
    ax.annotate(r"Neutral $x=1$: $\frac{17}{36}$" + "\n" + r"($B(1)=\frac{17}{108\pi^2}$)", xy=(1.0, 17.0 / 36.0), xytext=(0.64, 0.355),
                arrowprops=dict(arrowstyle="->", lw=0.85, color="#333333"), fontsize=8.4)

    ax.set_xlim(-0.04, 1.05)
    ax.set_ylim(0.32, 1.24)
    ax.set_yticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel(r"Fixed electron fraction $x = N/Z \in (0, 1]$")
    ax.set_ylabel(r"Normalized coefficient $3\pi^2 B(x) = \lim_{Z\to\infty}\frac{-3\pi^2\Delta E_x}{Z\ln Z}$")
    ax.set_title(r"$\mathbf{a}$   Disproof of $(4-x)/(12\pi^2)$ and exact three-region law", loc="left")
    ax.legend(frameon=False, fontsize=7.9, loc="upper right", ncol=2, columnspacing=0.8, handlelength=1.45)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", lw=0.45, color="#dce2e7")
    ax.set_axisbelow(True)

    # Panel b: Non-commutativity of (Z -> inf) and (x -> 0+) along x = N^( -alpha / 3 )
    alpha = np.linspace(0.0, 1.6, 320)
    b_joint = 5.0 / 9.0 + (4.0 / 9.0) * np.minimum(1.0, alpha)
    bx.plot(alpha, b_joint, lw=2.2, color="#1b4f72", label=r"$\frac{5}{9}+\frac{4}{9}\min\!\left(1,\,\frac{\ln(1/x)}{\frac{1}{3}\ln N}\right)$")
    bx.axhline(1.0, ls=":", lw=1.0, color="#555555")
    bx.axhline(5.0 / 9.0, ls=":", lw=1.0, color="#555555")
    bx.axvline(1.0, ls="--", lw=1.0, color="#b03a2e")
    bx.scatter([0.0], [5.0 / 9.0], s=44, color="#ca562c", zorder=7)
    bx.scatter([1.0], [1.0], s=44, color="#1b4f72", zorder=7)
    bx.text(0.05, 0.50, r"Fixed $x\in(0,1]$, $Z\to\infty$" + "\n" + r"($\alpha\to 0^+$: precession kills return)", fontsize=8.2, color="#ca562c")
    bx.text(1.03, 0.87, r"$x \ll N^{-1/3}$" + "\n(unscreened\nBohr limit = 1)", fontsize=8.2, color="#1b4f72")
    bx.text(0.30, 0.80, r"Partial Kepler" + "\nreturn window", fontsize=8.4, color="#1b4f72", rotation=32)

    bx.set_xlim(-0.04, 1.58)
    bx.set_ylim(0.46, 1.09)
    bx.set_xlabel(r"Screening exponent $\alpha = \ln(1/x)\,/\,\ln(N^{1/3})$")
    bx.set_ylabel(r"Asymptotic ratio $\frac{-3\pi^2\Delta E_x}{Z\ln N}$")
    bx.set_title(r"$\mathbf{b}$   Joint vanishing-screening crossover ($N\to\infty,\ x\to 0^+$)", loc="left")
    bx.legend(frameon=False, fontsize=8.4, loc="lower right")
    bx.spines[["top", "right"]].set_visible(False)
    bx.grid(axis="y", lw=0.45, color="#dce2e7")
    bx.set_axisbelow(True)

    fig.savefig(FIGURES / "pc6495_overview.pdf", bbox_inches="tight", pad_inches=0.03)
    fig.savefig(FIGURES / "pc6495_overview.png", bbox_inches="tight", pad_inches=0.03, dpi=180)
    plt.close(fig)
    print("Generated figures/pc6495_overview.pdf and figures/pc6495_overview.png")


if __name__ == "__main__":
    main()
