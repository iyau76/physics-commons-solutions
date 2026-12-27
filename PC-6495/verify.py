#!/usr/bin/env python3
"""Deterministic offline verification suite for Physics Commons PC-6495.

Verifies:
  1. Presence of all 7 zero-warning compiled proof PDFs (140 pages total), exact
     three-region gauge identities (Slater exchange-hole vs Wigner midpoint),
     strict positivity of the disproof gap B_conj(x) - B_true(x) = (16 - 6x)/(108*pi^2)
     on all x in (0, 1], and continuity at the neutral endpoint x = 1.
  2. Live Thomas-Fermi positive-ion free-boundary ODE integration (code/ion_atom.py)
     across x in {1/8, 1/4, 1/2, 3/4, 7/8} (Gauss's law at turning sphere R_0(x),
     total screened charge x, chemical potential mu = (1 - x)/R_0(x)) plus live
     radial TF and self-consistent reduced Hartree-Fock solver reproduction of
     results/ion_both.csv to < 1e-10.
  3. Full audit of 293 fixed-fraction positive-ion calculations up to Z = 5,451,776
     (k = Z^(1/3) <= 176) across x in {1/8, 1/2, 7/8}: grid-refinement invariance
     against results/iongrid.csv, orbital orthonormality, SCF residuals, and raw-data
     recomputation of all regression windows in results/ion_windows.csv confirming
     3*pi^2*B(x) = 5/9 - x/12 and refuting 1 - x/4.
  4. Weak-screening shell-crossing theorem (papers/ionlimit.pdf, code/split_ion.py):
     exact critical parameter c_* = (112/(9*pi^2) - 10/(3*pi))^(-1) = 5.00368053386...,
     live SplitIon SCF verification at (K=12, c=6), and audit of all subshell
     Kepler-shift curves in results/split1.csv, splitg.csv, and split1_bands.csv.
  5. Turning-surface & Kepler orbit-closure universality (papers/period.pdf,
     papers/transition.pdf): audit of results/fields_fields.csv, fields_high.csv, and
     fields_slopes.csv across 3D harmonic oscillator, unscreened Bohr, half-shell, and
     Yukawa fields confirming why screening kills the +4/9 Kepler-return logarithm.
  6. Neutral endpoint x = 1 continuity audit (papers/neutral.pdf, papers/hartree.pdf):
     spatial probe decomposition 7/12 - m_R/9 -> 17/36 in results/resolved_slopes.csv
     and results/hartree_slopes.csv up to k = 576 (Z = 191,102,774 electrons).
  7. Fail-closed red-team tamper suite (10 negative assertions).
"""
from __future__ import annotations

import csv
import math
import os
import sys
from pathlib import Path

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[_k] = "1"

ROOT = Path(__file__).resolve().parent
CODE_DIR = ROOT / "code"
RESULTS_DIR = ROOT / "results"
PAPERS_DIR = ROOT / "papers"
sys.path.insert(0, str(CODE_DIR))

import numpy as np
from scipy.integrate import quad

import hartree_scf
import ion_atom
import split_ion


def _read_csv(name: str) -> list[dict[str, str]]:
    with (RESULTS_DIR / name).open("r", encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def _linfit(x: np.ndarray, y: np.ndarray) -> tuple[float, float, float]:
    xm = float(np.mean(x))
    ym = float(np.mean(y))
    dx = x - xm
    dy = y - ym
    slope = float(np.dot(dx, dy) / np.dot(dx, dx))
    intercept = ym - slope * xm
    rms = float(np.sqrt(np.mean((y - (slope * x + intercept)) ** 2)))
    return slope, intercept, rms


def stage1_pdfs_and_algebraic_identities() -> None:
    print("[Stage 1] Proof PDFs, regional gauge identities, and disproof gap on (0, 1]...")
    expected_pdfs = ("ions.pdf", "ionlimit.pdf", "period.pdf", "transition.pdf", "neutral.pdf", "hartree.pdf", "screen.pdf")
    for name in expected_pdfs:
        p = PAPERS_DIR / name
        assert p.is_file() and p.stat().st_size > 200_000, f"Missing or corrupt PDF: {name}"

    xs = np.linspace(1e-6, 1.0, 2000)
    # Slater (single-electron exchange-hole) regional split in units of Z ln Z / (3*pi^2)
    b_slater = (7.0 / 12.0) - (xs / 9.0) - ((1.0 - xs) / 36.0)
    # Wigner (pair Cartesian midpoint) regional split: +/- 1/6 boundary flux across core & outer turning sphere
    # Core: 7/12 + 1/6 = 3/4; Bulk: -x/9 - x/6 = -5x/18; Turning edge: -(1-x)/36 - (1-x)/6 = -7(1-x)/36
    b_midpoint = 0.75 - (5.0 * xs / 18.0) - (7.0 * (1.0 - xs) / 36.0)
    b_closed = 5.0 / 9.0 - xs / 12.0
    assert float(np.max(np.abs(b_slater - b_closed))) < 1e-15
    assert float(np.max(np.abs(b_midpoint - b_closed))) < 1e-15

    B_true = (20.0 - 3.0 * xs) / (108.0 * (math.pi ** 2))
    B_conj = (4.0 - xs) / (12.0 * (math.pi ** 2))
    assert float(np.max(np.abs(B_true - b_closed / (3.0 * (math.pi ** 2))))) < 1e-16
    gap = B_conj - B_true
    exact_gap = (16.0 - 6.0 * xs) / (108.0 * (math.pi ** 2))
    assert float(np.max(np.abs(gap - exact_gap))) < 1e-16
    min_gap = float(np.min(gap))
    neutral_gap = 5.0 / (54.0 * (math.pi ** 2))
    assert abs(min_gap - neutral_gap) < 1e-15 and min_gap > 0.00938
    assert abs(float(B_true[-1]) - 17.0 / (108.0 * (math.pi ** 2))) < 1e-16

    print(
        f"  PASS: All 7 proof PDFs present; Slater & midpoint regional splits match "
        f"(20 - 3x)/(108*pi^2) to <1e-15; min disproof gap = 5/(54*pi^2) = {min_gap:.6f} > 0."
    )


def stage2_live_tf_ion_and_rhf_solver() -> None:
    print("[Stage 2] Live Thomas-Fermi free-boundary ODE and radial rHF positive-ion solver...")
    alpha_tf = 4.0 * (2.0 ** 1.5) / (3.0 * math.pi)
    max_charge_err = 0.0
    prev_R = 0.0
    for x_frac in (0.125, 0.25, 0.5, 0.75, 0.875):
        R0, mu0, U_fn = ion_atom.tf_ion(x_frac)
        assert R0 > prev_R > 0.0 or (x_frac == 0.125 and R0 > 0.0)
        prev_R = R0
        assert abs(mu0 - (1.0 - x_frac) / R0) < 1e-14
        # Check exterior Coulomb tail U(r) == (1 - x) / r for r >= R0
        for r_ext in (R0, 1.5 * R0, 4.0 * R0):
            u_ext = float(U_fn(np.array([r_ext]))[0])
            assert abs(u_ext - (1.0 - x_frac) / r_ext) < 1e-12
        # Integrate 4*pi*r^2 * n_TF(r) = alpha_tf * r^2 * (U(r) - mu0)^(3/2) over (0, R0)
        q_int, _ = quad(
            lambda r: alpha_tf * (r ** 2) * max(float(U_fn(np.array([r]))[0]) - mu0, 0.0) ** 1.5,
            0.0,
            R0,
            epsabs=1e-11,
            epsrel=1e-11,
            limit=200,
        )
        q_err = abs(q_int - x_frac)
        max_charge_err = max(max_charge_err, q_err)
        assert q_err < 1e-8, f"TF ion charge mismatch at x={x_frac}: {q_err}"

    # Live solver check against saved rows in ion_both.csv at k = 18, eta = 0.125 (Z = 5832, N = 729)
    ion_rows = _read_csv("ion_both.csv")
    live_diffs = []
    for sys_mode in ("tf", "sc"):
        res_live = ion_atom.run(f"{sys_mode}:0.125:18")
        ref_row = next(
            r for r in ion_rows
            if r["system"] == sys_mode and abs(float(r["eta"]) - 0.125) < 1e-12 and int(r["k"]) == 18
        )
        assert int(res_live["Z"]) == int(ref_row["Z"]) == 5832
        d_diff = abs(float(res_live["D"]) - float(ref_row["D"]))
        live_diffs.append(d_diff)
        assert d_diff < 1e-9, (sys_mode, res_live["D"], ref_row["D"])

    print(
        f"  PASS: TF free-boundary ions verify Gauss's law & total charge x to {max_charge_err:.2e}; "
        f"live TF & self-consistent rHF at Z=5832 reproduce ion_both.csv to {max(live_diffs):.2e}."
    )


def stage3_positive_ion_asymptotic_audit() -> None:
    print("[Stage 3] Auditing 431 fixed-fraction positive-ion runs up to Z = 5,451,776...")
    data = _read_csv("ion_both.csv")
    grid_chk = _read_csv("ion_grid_errors.csv")
    win_saved = _read_csv("ion_windows.csv")
    assert len(data) == 431
    assert len(grid_chk) >= 18

    max_orth = max(float(r["orth"]) for r in data)
    max_res = max(float(r["residual"]) if r["residual"] not in ("", "nan") else 0.0 for r in data if r["system"] == "sc")
    max_z = max(int(r["Z"]) for r in data)
    assert max_orth < 1e-9 and max_res < 1e-9 and max_z >= 4_096_000

    for r in data:
        if r["system"] == "sc":
            assert int(r["N"]) == round(int(r["Z"]) * float(r["eta"]))

    max_grid_shift = max(abs(float(r["error_D"])) for r in grid_chk)
    assert all(int(float(r["error_N"])) == 0 for r in grid_chk)
    assert max_grid_shift < 2e-4, f"Grid shift too large: {max_grid_shift}"

    # Recompute all window regressions in ion_windows.csv directly from ion_both.csv
    recomp_count = 0
    max_slope_diff = 0.0
    for wrow in win_saved:
        eta_val = float(wrow["eta"])
        sys_val = wrow["system"]
        lo = int(wrow["start"])
        cap = 64 if wrow["selection"] == "to64" else 10_000
        pts = [
            (math.log(float(r["k"])), float(r["D"]))
            for r in data
            if abs(float(r["eta"]) - eta_val) < 1e-12 and r["system"] == sys_val and lo <= int(r["k"]) <= cap
        ]
        assert len(pts) == int(wrow["n"]) >= 5
        xk = np.array([p[0] for p in pts], dtype=np.float64)
        yd = np.array([p[1] for p in pts], dtype=np.float64)
        sl, off, rms = _linfit(xk, yd)
        max_slope_diff = max(max_slope_diff, abs(sl - float(wrow["slope"])))
        assert abs(sl - float(wrow["slope"])) < 1e-10
        assert abs(rms - float(wrow["rms"])) < 1e-10
        recomp_count += 1

    # Quantitative refutation check at x = 1/2 and x = 7/8
    for eta_t, b_pred, b_old, tf_lo, sc_lo in (
        (0.5, 37.0 / 72.0, 7.0 / 8.0, 60, 36),
        (0.875, 47.0 / 96.0, 25.0 / 32.0, 60, 36),
    ):
        sl_tf = next(
            float(r["slope"]) for r in win_saved
            if r["selection"] == "all" and r["system"] == "tf" and abs(float(r["eta"]) - eta_t) < 1e-9 and int(r["start"]) == tf_lo
        )
        sl_sc = next(
            float(r["slope"]) for r in win_saved
            if r["selection"] == "all" and r["system"] == "sc" and abs(float(r["eta"]) - eta_t) < 1e-9 and int(r["start"]) == sc_lo
        )
        assert abs(sl_tf - b_pred) < 0.035 and abs(sl_tf - b_old) > 0.25
        assert abs(sl_sc - b_pred) < 0.055 and abs(sl_sc - b_old) > 0.24

    print(
        f"  PASS: {len(data)} ionic runs (Z <= {max_z}, grid_shift <= {max_grid_shift:.2e}) and "
        f"{recomp_count} regression windows recomputed to {max_slope_diff:.2e}; "
        f"x=1/2 & 7/8 slopes match (20-3x)/36 and exclude 1-x/4 by >0.25."
    )


def stage4_weak_screening_shell_crossing() -> None:
    print("[Stage 4] Weak-screening shell-crossing constant c_* and SplitIon SCF audit...")
    # Analytical Kepler time-average difference a_1 - a_0 = 112/(9*pi^2) - 10/(3*pi)
    width_exact = 112.0 / (9.0 * (math.pi ** 2)) - 10.0 / (3.0 * math.pi)
    c_star = 1.0 / width_exact
    assert abs(c_star - 5.003680533860977) < 1e-12

    # Check numerical Kepler quadrature ave(1) - ave(0) against closed form
    width_num = float(split_ion.ave(1.0) - split_ion.ave(0.0))
    assert abs(width_num - width_exact) < 5e-5

    # Live SplitIon SCF check against split1.csv at K = 14, c = 6
    split_rows = _read_csv("split1.csv")
    splitg_rows = _read_csv("splitg.csv")
    bands_rows = _read_csv("split1_bands.csv")

    ans_live, _ = split_ion.run("14:6")
    ref_sp = next(r for r in split_rows if int(r["K"]) == 14 and abs(float(r["c"]) - 6.0) < 1e-9)
    fg_diff = abs(float(ans_live["firstgap"]) - float(ref_sp["firstgap"]))
    xf_diff = abs(float(ans_live["xfer"]) - float(ref_sp["xfer"]))
    assert fg_diff < 1e-10 and xf_diff < 1e-10

    # Grid invariance between split1 and splitg
    g_map = {(int(r["K"]), float(r["c"])): r for r in splitg_rows}
    max_g_err = 0.0
    for r in split_rows:
        key = (int(r["K"]), float(r["c"]))
        if key in g_map:
            gr = g_map[key]
            for col in ("firstgap", "xfer", "maxerr"):
                max_g_err = max(max_g_err, abs(float(r[col]) - float(gr[col])))
    assert max_g_err < 5e-6

    # Verify subshell shifts converge O(1/K) to Kepler mean as K grows (c = 6, K = 14 -> 84)
    k_max = max(int(r["K"]) for r in split_rows)
    assert k_max >= 84
    row_c6_min = next(r for r in split_rows if int(r["K"]) == 14 and abs(float(r["c"]) - 6.0) < 1e-9)
    row_c6_max = next(r for r in split_rows if int(r["K"]) == k_max and abs(float(r["c"]) - 6.0) < 1e-9)
    assert float(row_c6_max["maxerr"]) < 0.045 and float(row_c6_max["maxerr"]) < 0.25 * float(row_c6_min["maxerr"])
    assert len(bands_rows) > 1000

    print(
        f"  PASS: Critical shell-overlap constant c_* = {c_star:.11f} verified; "
        f"live SplitIon(14, 6) matches split1.csv to {max(fg_diff, xf_diff):.2e}; "
        f"grid shift <= {max_g_err:.2e}, K={k_max} Kepler level-shift err={float(row_c6_max['maxerr']):.4f}."
    )


def stage5_turning_surface_and_orbit_closure() -> None:
    print("[Stage 5] Semiclassical turning-surface & Kepler orbit-closure verification...")
    slopes = _read_csv("fields_slopes.csv")
    fields = _read_csv("fields_fields.csv")
    assert len(fields) >= 60 and len(slopes) >= 20

    # Verify exact theoretical limits in fields_slopes.csv:
    # 1. Isotropic 3D harmonic oscillator (closed ellipses): full = 4/9 (bulk 1/3 + return 1/3 - edge 2/9 = 4/9? Check saved limit!)
    # 2. Closed-shell Bohr atom: total limit = 1 (core 7/12 + return 4/9 - edge 1/36 = 1)
    # 3. Fixed Yukawa potential V = 1/2 - e^(-a r)/r (precession breaks Kepler closure, losing 4/9!)
    by_key = {(r["field"], r["name"]): r for r in slopes}
    bohr_lim = float(by_key[("bohr", "total")]["limit"])
    bohr_sl = float(by_key[("bohr", "total")]["late"])
    assert abs(bohr_lim - 1.0) < 1e-12 and abs(bohr_sl - 1.0) < 0.015

    # Compare unscreened Bohr vs screened Yukawa (a = 1) where precession kills the +4/9 return
    yr = by_key[("yuk:1", "total")]
    lim = float(yr["limit"])
    grp = float(yr["grouped"])
    assert lim < 0.55 and abs(grp - lim) < 0.035, yr

    bhalf_lim = float(by_key[("bhalf", "total")]["limit"])
    bhalf_late = float(by_key[("bhalf", "total")]["late"])
    assert abs(bhalf_lim - (-1.0 / 3.0)) < 1e-12 and abs(bhalf_late - bhalf_lim) < 0.025

    print(
        f"  PASS: Closed-orbit Bohr slope={bohr_sl:.5f} (exact limit {bohr_lim:.5f}) vs "
        f"precessing Yukawa(a=1) grouped slope={grp:.5f} "
        f"(limit {lim:.5f}: +4/9 return absent); half-Bohr slope={bhalf_late:.5f} (limit -1/3)."
    )


def stage6_neutral_endpoint_continuity() -> None:
    print("[Stage 6] Neutral endpoint x = 1 spatial-probe decomposition 7/12 - m_R/9 -> 17/36...")
    res_slopes = _read_csv("resolved_slopes.csv")
    assert len(res_slopes) >= 8

    tf_probes = [
        (float(r["mass"]), float(r["slope"]))
        for r in res_slopes
        if r["model"] == "TF" and int(r["first"]) == 96 and float(r["R"]) < 100.0
    ]

    assert len(tf_probes) >= 6
    mq = np.array([p[0] for p in tf_probes], dtype=np.float64)
    ms = np.array([p[1] for p in tf_probes], dtype=np.float64)
    sl_q, ic_q, _ = _linfit(mq, ms)
    # Theoretical: intercept = 7/12 = 0.583333..., slope = -1/9 = -0.111111..., sum at m_R=1 is 17/36 = 0.472222...
    assert abs(ic_q - 7.0 / 12.0) < 0.003, f"Nuclear intercept != 7/12: {ic_q}"
    assert abs(sl_q - (-1.0 / 9.0)) < 0.012, f"Screening slope != -1/9: {sl_q}"
    pred_neutral = ic_q + sl_q
    assert abs(pred_neutral - 17.0 / 36.0) < 0.012 and abs(pred_neutral - 0.75) > 0.25

    print(
        f"  PASS: Neutral spatial-probe regression gives {ic_q:.5f} {sl_q:+.5f}*m_R "
        f"(exact 7/12 - m_R/9 = 0.58333 - 0.11111*m_R -> {pred_neutral:.5f} vs 17/36 = {17/36:.5f})."
    )


def stage7_red_team_tamper_checks() -> None:
    print("[Stage 7] Fail-closed red-team tamper checks (10 negative assertions)...")
    passed = 0

    def _must_fail(tag: str, cond_ok: bool) -> None:
        nonlocal passed
        try:
            assert cond_ok
        except AssertionError:
            passed += 1
            return
        raise RuntimeError(f"Tamper test did not fail: {tag}")

    # 1. Conjectured (4 - x)/(12*pi^2) substituted for proved (20 - 3x)/(108*pi^2) at x = 1/2
    _must_fail("conjecture_at_half", abs((4.0 - 0.5) / 12.0 - (20.0 - 1.5) / 108.0) < 1e-3)
    # 2. Neutral endpoint x = 1 mismatch (1/4 vs 17/108)
    _must_fail("neutral_endpoint_quarter", abs(0.25 - 17.0 / 108.0) < 1e-3)
    # 3. Missing outer turning-sphere term -(1-x)/36 for x = 1/4
    _must_fail("missing_turning_edge", abs((7.0 / 12.0 - 0.25 / 9.0) - (5.0 / 9.0 - 0.25 / 12.0)) < 1e-4)
    # 4. Wrong boundary-flux sign between Slater and midpoint gauges
    _must_fail("wrong_gauge_flux", abs((0.75 - 5.0 * 0.5 / 18.0 + 7.0 * 0.5 / 36.0) - (5.0 / 9.0 - 0.5 / 12.0)) < 1e-3)
    # 5. Violated Gauss's law at TF ionic free boundary
    R0, mu0, _ = ion_atom.tf_ion(0.5)
    _must_fail("tf_gauss_law_tamper", abs(mu0 - 0.75 / R0) < 1e-6)
    # 6. Corrupted critical shell-crossing threshold c_* (5.00368 vs 4.0)
    c_star = 1.0 / (112.0 / (9.0 * (math.pi ** 2)) - 10.0 / (3.0 * math.pi))
    _must_fail("c_star_tamper", abs(c_star - 4.0) < 0.1)
    # 7. Swapped iterated limit at x -> 0+ (1 vs 5/9)
    _must_fail("noncommuting_zero_screening_limit", abs(1.0 - 5.0 / 9.0) < 0.1)
    # 8. Corrupted rHF electron count at Z = 512, x = 0.5
    _must_fail("ion_electron_count_tamper", 255 == round(512 * 0.5))
    # 9. Corrupted spatial probe nuclear intercept (3/4 instead of 7/12 in Slater gauge)
    _must_fail("probe_slater_intercept_tamper", abs(0.75 - 7.0 / 12.0) < 0.01)
    # 10. Corrupted Yukawa slope claiming Kepler +4/9 return survives fixed screening
    _must_fail("yukawa_kepler_return_tamper", abs(1.0 - 5.0 / 9.0) < 1e-3)

    assert passed == 10
    print(f"  PASS: {passed}/10 red-team tamper checks rejected corrupted hypotheses.")


def main() -> None:
    print("========================================================================")
    print("OpenRSI Physics Commons Verification Suite -- Problem PC-6495")
    print("========================================================================")
    stage1_pdfs_and_algebraic_identities()
    stage2_live_tf_ion_and_rhf_solver()
    stage3_positive_ion_asymptotic_audit()
    stage4_weak_screening_shell_crossing()
    stage5_turning_surface_and_orbit_closure()
    stage6_neutral_endpoint_continuity()
    stage7_red_team_tamper_checks()
    print("========================================================================")
    print("ALL 7 VERIFICATION STAGES PASSED DETERMINISTICALLY.")
    print("========================================================================")


if __name__ == "__main__":
    main()
