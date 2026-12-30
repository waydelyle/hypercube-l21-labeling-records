#!/usr/bin/env python3
"""
Generate publication-grade PNG figures for hypercube L(2, 1)-labeling bounds
and explicit witness structural verification.

Outputs (kept <= 150 KB each via clean vector-raster balance and PNG compression):
  1. figures/lambda_qn_bounds_landscape.png
  2. figures/parity_product_structure.png
"""
from __future__ import annotations

import argparse
import importlib.util
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import ModuleType
from typing import Any

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from PIL import Image


MAX_PNG_BYTES = 150 * 1024
PNG_SIGNATURE = b"\x89PNG\r\n\x1a\n"


def _load_independent_verify() -> ModuleType:
    """Load shared strict validator module from verification/independent_verify.py."""
    mod_path = Path(__file__).resolve().parent.parent / "verification" / "independent_verify.py"
    spec = importlib.util.spec_from_file_location("_shared_independent_verify", mod_path)
    if spec is None or spec.loader is None:
        raise ValueError(f"Unable to load shared validator module at {mod_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


iv = _load_independent_verify()
_require = iv._require


def save_compact_png(fig: Any, out: Path, dpi: int = 150) -> None:
    """Save figure as a crisp 256-color indexed PNG (<= 150 KB, zero visual degradation)."""
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    with Image.open(out) as opened:
        img = opened.convert("RGB")
    q = img.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
    q.save(out, format="PNG", optimize=True)


def extract_plot_records(
    records: list[dict[str, Any]],
    max_n: int = 34,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[str]]:
    """Extract validated records for 5 <= n <= max_n into numpy arrays."""
    ns, lbs, priors, news, statuses = [], [], [], [], []
    for row in records:
        n = row["n"]
        if 5 <= n <= max_n:
            ns.append(n)
            lbs.append(row["lower_bound"])
            priors.append(row["prior_published_ub"])
            news.append(row["new_ub"])
            statuses.append(row["status"])
    _require(len(ns) == max_n - 4, f"Expected {max_n - 4} plot records, got {len(ns)}")
    return (
        np.array(ns, dtype=np.int64),
        np.array(lbs, dtype=np.int64),
        np.array(priors, dtype=np.int64),
        np.array(news, dtype=np.int64),
        statuses,
    )


def compute_edge_gaps(n: int, labels: np.ndarray) -> np.ndarray:
    """Compute exact histogram of |f(u) - f(v)| across all n * 2^(n-1) edges of Q_n."""
    _require(labels.ndim == 1 and labels.size == (1 << n), f"Invalid label array shape for Q_{n}")
    max_lbl = int(labels.max())
    min_lbl = int(labels.min())
    _require(min_lbl == 0 and max_lbl >= 2, f"Invalid label range [{min_lbl}, {max_lbl}]")
    hist = np.zeros(max_lbl + 1, dtype=np.int64)
    idx = np.arange(labels.size, dtype=np.int32)
    for bit in range(n):
        mask = 1 << bit
        u = idx[(idx & mask) == 0]
        v = u | mask
        gaps = np.abs(labels[u] - labels[v])
        hist += np.bincount(gaps, minlength=max_lbl + 1)
    _require(
        int(hist.sum()) == (labels.size * n) // 2,
        f"Edge histogram sum {int(hist.sum())} != {(labels.size * n) // 2}",
    )
    _require(
        int(hist[0]) == 0 and int(hist[1]) == 0,
        f"Forbidden edge gap < 2 detected: hist[0]={int(hist[0])}, hist[1]={int(hist[1])}",
    )
    return hist


def validate_all_inputs(repo_root: Path) -> dict[str, Any]:
    """Strictly validate .zenodo.json, all witnesses, and CSVs BEFORE rendering any figure."""
    witness_dir = repo_root / "witnesses"
    data_dir = repo_root / "data"

    zenodo = iv.validate_zenodo_json(repo_root / ".zenodo.json")

    q15_info, f15_list = iv.verify_l21_ball_with_labels(
        witness_dir / "witness_Q15_S25.txt", 15, 25, verbose=False
    )
    q16_info, f16_list = iv.verify_l21_ball_with_labels(
        witness_dir / "witness_Q16_S27.txt", 16, 27, verbose=False
    )
    q15_sup_info, f15_sup_list = iv.verify_l21_ball_with_labels(
        witness_dir / "witness_Q15_S27.txt", 15, 27, verbose=False
    )
    q8_13_info, c8_13_list = iv.verify_q2_ball_with_colors(
        witness_dir / "witness_Q8_sq_13col.txt", 8, 13, verbose=False
    )
    q8_14_info, c8_14_list = iv.verify_q2_ball_with_colors(
        witness_dir / "witness_Q8_sq_14col.txt", 8, 14, verbose=False
    )
    q9_14_info, c9_14_list = iv.verify_q2_ball_with_colors(
        witness_dir / "witness_Q9_sq_14col.txt", 9, 14, verbose=False
    )

    iv.verify_parity_product_witness(
        c8_13_list, 3, 26, f15_list, "Q8_sq_13col x Q7 -> Q15_S25"
    )
    iv.verify_parity_product_witness(
        c9_14_list, 3, 28, f16_list, "Q9_sq_14col x Q7 -> Q16_S27"
    )
    iv.verify_parity_product_witness(
        c8_14_list, 3, 28, f15_sup_list, "Q8_sq_14col x Q7 -> Q15_S27"
    )

    verified = {
        "Q15_S25": q15_info,
        "Q16_S27": q16_info,
        "Q15_S27": q15_sup_info,
        "Q8_sq_13col": q8_13_info,
        "Q8_sq_14col": q8_14_info,
        "Q9_sq_14col": q9_14_info,
    }

    records = iv.validate_records_csv(data_dir / "records.csv", verified_witnesses=verified)
    iv.validate_dead_end_ledger_csv(data_dir / "dead_end_ledger.csv", verified_witnesses=verified)

    f15 = np.array(f15_list, dtype=np.int32)
    f16 = np.array(f16_list, dtype=np.int32)
    gaps15 = compute_edge_gaps(15, f15)
    gaps16 = compute_edge_gaps(16, f16)

    return {
        "zenodo": zenodo,
        "records": records,
        "n15": 15,
        "s15": 25,
        "f15": f15,
        "gaps15": gaps15,
        "n16": 16,
        "s16": 27,
        "f16": f16,
        "gaps16": gaps16,
    }


def make_bounds_landscape(records: list[dict[str, Any]], out: Path) -> Path:
    ns, lbs, priors, news, statuses = extract_plot_records(records, 34)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
            "xtick.color": "#1e293b",
            "ytick.color": "#1e293b",
        }
    )

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.9), dpi=140)
    fig.patch.set_facecolor("white")

    # Colorblind-safe palette
    c_prior = "#64748b"
    c_lb = "#1d4ed8"
    c_exp = "#dc2626"
    c_dbl = "#0f766e"
    c_fill = "#e2e8f0"

    # --- Panel A: Bounds landscape (n = 5..34) ---
    ax1.fill_between(ns, lbs, news, color=c_fill, alpha=0.55, zorder=1, label="Open feasible gap")
    ax1.plot(
        ns,
        priors,
        linestyle="--",
        color=c_prior,
        linewidth=1.5,
        marker="o",
        markersize=3.6,
        markerfacecolor="white",
        markeredgewidth=1.1,
        zorder=2,
        label="Prior UB (WGM 1995 / SH 2023)",
    )
    ax1.plot(
        ns,
        news,
        color="#0f172a",
        linewidth=1.6,
        zorder=3,
        label="Updated best UB",
    )
    ax1.plot(
        ns,
        lbs,
        linestyle=":",
        color=c_lb,
        linewidth=1.6,
        zorder=3,
        label="Known LB (SH 2023; n+3)",
    )

    # Vertical improvement drops
    imp_mask = news < priors
    for n_val, p_val, u_val, st in zip(
        ns[imp_mask], priors[imp_mask], news[imp_mask], np.array(statuses)[imp_mask]
    ):
        col = c_exp if "EXPLICIT" in st else c_dbl
        ax1.vlines(n_val, u_val, p_val, color=col, linewidth=2.0, alpha=0.85, zorder=4)

    exp_mask = np.array([s == "IMPROVED_EXPLICIT_WITNESS" for s in statuses])
    dbl_mask = np.array([s == "IMPROVED_CONSTRUCTIVE_UB" for s in statuses])

    ax1.scatter(
        ns[exp_mask],
        news[exp_mask],
        color=c_exp,
        s=58,
        marker="D",
        edgecolor="white",
        linewidth=0.7,
        zorder=5,
        label="New explicit witness (Q15, Q16)",
    )
    ax1.scatter(
        ns[dbl_mask],
        news[dbl_mask],
        color=c_dbl,
        s=52,
        marker="s",
        edgecolor="white",
        linewidth=0.7,
        zorder=5,
        label="New doubled UB (Q31 to Q34)",
    )

    # Non-overlapping callout annotations
    ax1.annotate(
        "Q15 <= 25 (-5)\nQ16 <= 27 (-4)",
        xy=(15.0, 25.0),
        xytext=(5.6, 33.5),
        fontsize=8.4,
        fontweight="bold",
        color=c_exp,
        bbox=dict(boxstyle="round,pad=0.3", fc="#fef2f2", ec=c_exp, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=c_exp, lw=1.1, connectionstyle="arc3,rad=-0.12"),
        zorder=6,
    )
    ax1.annotate(
        "Q31, Q32 <= 51 (-11, -12)",
        xy=(31.0, 51.0),
        xytext=(18.2, 57.5),
        fontsize=8.4,
        fontweight="bold",
        color=c_dbl,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f0fdfa", ec=c_dbl, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=c_dbl, lw=1.1, connectionstyle="arc3,rad=-0.10"),
        zorder=6,
    )
    ax1.annotate(
        "Q33, Q34 <= 55 (-8)",
        xy=(33.0, 55.0),
        xytext=(18.2, 43.5),
        fontsize=8.4,
        fontweight="bold",
        color=c_dbl,
        bbox=dict(boxstyle="round,pad=0.3", fc="#f0fdfa", ec=c_dbl, lw=0.8),
        arrowprops=dict(arrowstyle="->", color=c_dbl, lw=1.1, connectionstyle="arc3,rad=0.14"),
        zorder=6,
    )

    ax1.set_title("(a) Hypercube L(2, 1)-Labeling Bounds (n = 5 to 34)", fontweight="bold", pad=8)
    ax1.set_xlabel("Hypercube dimension n")
    ax1.set_ylabel("L(2, 1)-labeling span lambda(Q_n)")
    ax1.set_xlim(4.4, 35.2)
    ax1.set_ylim(5, 68)
    ax1.set_xticks([5, 10, 15, 20, 25, 30, 34])
    ax1.grid(True, linestyle="-", alpha=0.22, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.5)

    # --- Panel B: Normalized ratio lambda(Q_n) / n ---
    r_prior = priors / ns
    r_new = news / ns
    r_lb = lbs / ns

    ax2.axhline(2.0, color="#94a3b8", linestyle="-.", linewidth=1.0, zorder=1)
    ax2.axhline(26.0 / 17.0, color=c_dbl, linestyle="--", linewidth=1.0, alpha=0.75, zorder=1)
    ax2.axhline(1.0, color=c_lb, linestyle=":", linewidth=1.1, alpha=0.8, zorder=1)

    ax2.text(5.0, 2.028, "WGM upper envelope near 2^k - 1 (ratio = 2.00)", fontsize=7.6, color="#475569")
    ax2.text(
        24.6,
        26.0 / 17.0,
        "Doubled Q8^2 limit (26/17 = 1.53)",
        fontsize=7.4,
        color=c_dbl,
        ha="center",
        va="center",
        bbox=dict(fc="white", ec="none", alpha=0.92, pad=1.4),
        zorder=4,
    )
    ax2.text(34.6, 1.018, "WGM proved lim inf = 1.00", fontsize=7.6, color=c_lb, ha="right")

    ax2.plot(
        ns,
        r_prior,
        linestyle="--",
        color=c_prior,
        linewidth=1.4,
        marker="o",
        markersize=3.4,
        markerfacecolor="white",
        markeredgewidth=1.0,
        zorder=2,
        label="Prior UB / n",
    )
    ax2.plot(ns, r_new, color="#0f172a", linewidth=1.5, zorder=3, label="Updated UB / n")
    ax2.plot(ns, r_lb, linestyle=":", color=c_lb, linewidth=1.4, zorder=2, label="LB / n")

    for n_val, rp, rn, st in zip(
        ns[imp_mask], r_prior[imp_mask], r_new[imp_mask], np.array(statuses)[imp_mask]
    ):
        col = c_exp if "EXPLICIT" in st else c_dbl
        ax2.vlines(n_val, rn, rp, color=col, linewidth=1.9, alpha=0.85, zorder=4)

    ax2.scatter(ns[exp_mask], r_new[exp_mask], color=c_exp, s=54, marker="D", edgecolor="white", linewidth=0.7, zorder=5)
    ax2.scatter(ns[dbl_mask], r_new[dbl_mask], color=c_dbl, s=48, marker="s", edgecolor="white", linewidth=0.7, zorder=5)

    ax2.annotate(
        "Q15: 2.00 -> 1.67\nQ16: 1.94 -> 1.69",
        xy=(16.0, 27.0 / 16.0),
        xytext=(19.8, 1.82),
        fontsize=8.0,
        fontweight="bold",
        color=c_exp,
        bbox=dict(boxstyle="round,pad=0.28", fc="#fef2f2", ec=c_exp, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=c_exp, lw=1.0, connectionstyle="arc3,rad=0.10"),
        zorder=6,
    )
    ax2.annotate(
        "Q32: 1.97 -> 1.59",
        xy=(31.9, 51.0 / 32.0),
        xytext=(21.3, 1.65),
        fontsize=8.0,
        fontweight="bold",
        color=c_dbl,
        bbox=dict(boxstyle="round,pad=0.28", fc="#f0fdfa", ec=c_dbl, lw=0.75),
        arrowprops=dict(arrowstyle="->", color=c_dbl, lw=1.0, connectionstyle="arc3,rad=-0.06"),
        zorder=6,
    )

    ax2.set_title("(b) Normalized Span Ratio lambda(Q_n) / n", fontweight="bold", pad=8)
    ax2.set_xlabel("Hypercube dimension n")
    ax2.set_ylabel("Ratio lambda(Q_n) / n")
    ax2.set_xlim(4.4, 35.2)
    ax2.set_ylim(0.95, 2.13)
    ax2.set_xticks([5, 10, 15, 20, 25, 30, 34])
    ax2.grid(True, linestyle="-", alpha=0.22, color="#94a3b8")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="lower left", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=7.8)

    fig.tight_layout(pad=1.2, w_pad=1.8)
    save_compact_png(fig, out, dpi=150)
    return out


def make_parity_product_structure(validated: dict[str, Any], out: Path) -> Path:
    s15 = validated["s15"]
    f15 = validated["f15"]
    gaps15 = validated["gaps15"]
    s16 = validated["s16"]
    f16 = validated["f16"]
    gaps16 = validated["gaps16"]

    cnt15 = np.bincount(f15, minlength=s15 + 1)
    cnt16 = np.bincount(f16, minlength=s16 + 1)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.3,
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.2,
            "axes.edgecolor": "#334155",
            "axes.linewidth": 0.9,
        }
    )

    fig = plt.figure(figsize=(11.6, 4.9), dpi=140)
    fig.patch.set_facecolor("white")
    gs = GridSpec(2, 2, width_ratios=[1.12, 1.0], height_ratios=[1, 1], hspace=0.42, wspace=0.25)

    ax_q15 = fig.add_subplot(gs[0, 0])
    ax_q16 = fig.add_subplot(gs[1, 0])
    ax_gap = fig.add_subplot(gs[:, 1])

    c_even = "#1e3a8a"
    c_odd = "#d97706"

    # --- Panel A1: Q15 (S=25) label occupancy ---
    x15 = np.arange(s15 + 1)
    cols15 = [c_even if (i % 2 == 0) else c_odd for i in x15]
    ax_q15.bar(x15, cnt15, color=cols15, width=0.76, edgecolor="white", linewidth=0.4, zorder=3)
    ax_q15.axhline(f15.size / (s15 + 1), color="#475569", linestyle="--", linewidth=1.0, zorder=4)
    ax_q15.text(25.3, max(cnt15) * 1.13, f"Mean = {f15.size / (s15 + 1):.1f}", fontsize=7.8, color="#334155", ha="right")
    ax_q15.set_title("(a) Label Occupancy: Q_15 (span 25, 32,768 vertices)", fontweight="bold", pad=5)
    ax_q15.set_ylabel("Vertices")
    ax_q15.set_xlim(-0.8, 25.8)
    ax_q15.set_ylim(0, max(cnt15) * 1.42)
    ax_q15.set_xticks(range(0, 26, 2))
    ax_q15.grid(True, axis="y", alpha=0.22, color="#94a3b8")
    ax_q15.spines["top"].set_visible(False)
    ax_q15.spines["right"].set_visible(False)
    ax_q15.legend(
        handles=[
            Patch(facecolor=c_even, label="Even label (wt(y) even)"),
            Patch(facecolor=c_odd, label="Odd label (wt(y) odd)"),
        ],
        loc="upper left",
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        fontsize=7.3,
        ncol=2,
    )

    # --- Panel A2: Q16 (S=27) label occupancy ---
    x16 = np.arange(s16 + 1)
    cols16 = [c_even if (i % 2 == 0) else c_odd for i in x16]
    ax_q16.bar(x16, cnt16, color=cols16, width=0.76, edgecolor="white", linewidth=0.4, zorder=3)
    ax_q16.axhline(f16.size / (s16 + 1), color="#475569", linestyle="--", linewidth=1.0, zorder=4)
    ax_q16.text(27.3, max(cnt16) * 1.12, f"Mean = {f16.size / (s16 + 1):.1f} vertices/label", fontsize=7.8, color="#334155", ha="right")
    ax_q16.set_title("(b) Label Occupancy: Q_16 (span 27, 65,536 vertices)", fontweight="bold", pad=5)
    ax_q16.set_xlabel("Assigned label value f(u)")
    ax_q16.set_ylabel("Vertices")
    ax_q16.set_xlim(-0.8, 27.8)
    ax_q16.set_ylim(0, max(cnt16) * 1.32)
    ax_q16.set_xticks(range(0, 28, 2))
    ax_q16.grid(True, axis="y", alpha=0.22, color="#94a3b8")
    ax_q16.spines["top"].set_visible(False)
    ax_q16.spines["right"].set_visible(False)

    # --- Panel B: Distance-1 edge label-gap distribution ---
    gx = np.arange(s16 + 1)
    p15 = np.zeros(s16 + 1, dtype=np.float64)
    p15[: s15 + 1] = 100.0 * gaps15 / gaps15.sum()
    p16 = 100.0 * gaps16 / gaps16.sum()

    # Shaded forbidden region |f(u) - f(v)| < 2
    ax_gap.axvspan(-0.5, 1.5, color="#fee2e2", alpha=0.85, zorder=1)
    ax_gap.axvline(1.5, color="#dc2626", linestyle="--", linewidth=1.2, zorder=2)

    width = 0.39
    ax_gap.bar(
        gx - width / 2,
        p15,
        width=width,
        color="#dc2626",
        alpha=0.85,
        label="Q_15 (S=25): 245,760 edges",
        zorder=3,
    )
    ax_gap.bar(
        gx + width / 2,
        p16,
        width=width,
        color="#0f766e",
        alpha=0.85,
        label="Q_16 (S=27): 524,288 edges",
        zorder=3,
    )

    ymax_gap = max(p15.max(), p16.max())
    ax_gap.annotate(
        "Forbidden gap < 2\n(0 violations)",
        xy=(1.2, ymax_gap * 0.93),
        xytext=(5.2, ymax_gap * 0.89),
        fontsize=8.1,
        fontweight="bold",
        color="#b91c1c",
        bbox=dict(boxstyle="round,pad=0.3", fc="#fef2f2", ec="#dc2626", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.15),
        zorder=6,
    )
    ax_gap.text(
        13.2,
        ymax_gap * 0.68,
        "Even gaps: Q_a factor edges\nOdd gaps: Q_7 factor edges\nMin observed edge gap = 2",
        fontsize=8.0,
        color="#1e293b",
        bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec="#cbd5e1", lw=0.8),
    )

    ax_gap.set_title("(c) Distance-1 Edge Label Gap |f(u) - f(v)| Distribution", fontweight="bold", pad=6)
    ax_gap.set_xlabel("Absolute edge label difference |f(u) - f(v)|")
    ax_gap.set_ylabel("Share of all hypercube edges (%)")
    ax_gap.set_xlim(-0.6, 27.6)
    ax_gap.set_ylim(0, ymax_gap * 1.25)
    ax_gap.set_xticks(range(0, 28, 2))
    ax_gap.grid(True, axis="y", alpha=0.22, color="#94a3b8")
    ax_gap.spines["top"].set_visible(False)
    ax_gap.spines["right"].set_visible(False)
    ax_gap.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#cbd5e1", fontsize=8.0)

    save_compact_png(fig, out, dpi=150)
    return out


def generate_all_figures(repo_root: Path, output_dir: Path, *, verbose: bool = True) -> list[Path]:
    """Validate all inputs strictly first, stage both PNGs, check sizes, then publish atomically."""
    validated = validate_all_inputs(repo_root)

    with tempfile.TemporaryDirectory(prefix="l21_fig_stage_") as stage_str:
        stage = Path(stage_str)
        staged_p1 = make_bounds_landscape(validated["records"], stage / "lambda_qn_bounds_landscape.png")
        staged_p2 = make_parity_product_structure(validated, stage / "parity_product_structure.png")

        for sp in (staged_p1, staged_p2):
            data = sp.read_bytes()
            sz = len(data)
            _require(sz > 0 and data.startswith(PNG_SIGNATURE), f"{sp.name}: invalid PNG output")
            _require(sz <= MAX_PNG_BYTES, f"{sp.name} exceeds 150 KB ({sz} bytes)")

        output_dir.mkdir(parents=True, exist_ok=True)
        published: list[Path] = []
        for sp in (staged_p1, staged_p2):
            tmp_dst = output_dir / f".{sp.name}.tmp.{os.getpid()}"
            final_dst = output_dir / sp.name
            shutil.copyfile(sp, tmp_dst)
            os.replace(tmp_dst, final_dst)
            sz = final_dst.stat().st_size
            if verbose:
                print(f"[FIGURE] {final_dst.name}: {sz} bytes ({sz / 1024:.1f} KB)")
            published.append(final_dst)
        return published


def _expect_raises(label: str, fn: Any) -> None:
    try:
        fn()
    except ValueError:
        return
    raise ValueError(f"Selftest failed: {label} unexpectedly succeeded")


def run_selftest(repo_root: Path) -> None:
    """Pre-validate all shipped inputs, stage-render cleanly, and verify corrupted inputs write nothing."""
    print("[SELFTEST] Pre-validating clean shipped baseline...")
    validate_all_inputs(repo_root)

    with tempfile.TemporaryDirectory(prefix="l21_fig_selftest_") as tmp_str:
        tmp = Path(tmp_str)
        clean_out = tmp / "clean_out"
        outs = generate_all_figures(repo_root, clean_out, verbose=True)
        _require(len(outs) == 2, f"Expected 2 generated PNGs, got {len(outs)}")

        # Prepare temp repo copy for corruption probes
        tmp_repo = tmp / "repo"
        (tmp_repo / "data").mkdir(parents=True)
        (tmp_repo / "witnesses").mkdir(parents=True)
        shutil.copy2(repo_root / ".zenodo.json", tmp_repo / ".zenodo.json")
        shutil.copy2(repo_root / "data" / "records.csv", tmp_repo / "data" / "records.csv")
        shutil.copy2(repo_root / "data" / "dead_end_ledger.csv", tmp_repo / "data" / "dead_end_ledger.csv")
        for fname in (
            "witness_Q8_sq_13col.txt",
            "witness_Q8_sq_14col.txt",
            "witness_Q9_sq_14col.txt",
            "witness_Q15_S25.txt",
            "witness_Q15_S27.txt",
            "witness_Q16_S27.txt",
        ):
            shutil.copy2(repo_root / "witnesses" / fname, tmp_repo / "witnesses" / fname)

        def assert_fails_without_writing(label: str, out_subdir: str) -> None:
            bad_out = tmp / out_subdir
            _expect_raises(label, lambda: generate_all_figures(tmp_repo, bad_out, verbose=False))
            _require(
                not bad_out.exists() or not any(bad_out.iterdir()),
                f"{label}: corrupted run wrote output files to {bad_out}",
            )

        # 1. Corrupted .zenodo.json writes zero PNGs
        orig_z = (tmp_repo / ".zenodo.json").read_bytes()
        (tmp_repo / ".zenodo.json").write_bytes(
            orig_z.decode("utf-8").replace('"v1.0.1"', '"v1.0.0"').encode("utf-8")
        )
        assert_fails_without_writing("Corrupted .zenodo.json", "out_bad_zenodo")
        (tmp_repo / ".zenodo.json").write_bytes(orig_z)

        # 2. Corrupted records.csv writes zero PNGs
        orig_r = (tmp_repo / "data" / "records.csv").read_bytes()
        (tmp_repo / "data" / "records.csv").write_bytes(
            orig_r.decode("utf-8").replace("15,18,30,25,-5,", "15,18,30,24,-6,", 1).encode("utf-8")
        )
        assert_fails_without_writing("Corrupted records.csv", "out_bad_records")
        (tmp_repo / "data" / "records.csv").write_bytes(orig_r)

        # 3. Q15 d=2 violation writes zero PNGs (even before bounds landscape!)
        q15_path = tmp_repo / "witnesses" / "witness_Q15_S25.txt"
        orig_q15 = q15_path.read_bytes()
        q15_hdr, q15_body = iv.split_lf_lines(orig_q15.decode("utf-8"), "q15")
        q15_vals = [int(t) for t in q15_body.split(" ")]
        q15_vals[2] = q15_vals[1]
        iv.write_utf8_lf_text(q15_path, q15_hdr + "\n" + " ".join(str(v) for v in q15_vals) + "\n")
        assert_fails_without_writing("Q15 d=2 violation", "out_bad_q15_d2")
        q15_path.write_bytes(orig_q15)

        # 4. Subprocess CLI test propagating -B and -O/-OO flags
        sub_out = tmp / "sub_out"
        cmd = [
            sys.executable,
            *iv.python_flag_args(),
            str(Path(__file__).resolve()),
            "--repo-root",
            str(tmp_repo),
            "--output-dir",
            str(sub_out),
        ]
        ok = subprocess.run(cmd, capture_output=True, text=True, check=False)
        _require(ok.returncode == 0, f"Subprocess figure generation failed: {ok.stderr}")
        _require((sub_out / "lambda_qn_bounds_landscape.png").is_file(), "Missing landscape PNG")
        _require((sub_out / "parity_product_structure.png").is_file(), "Missing structure PNG")

        # Mutate Q16 witness and verify CLI exits nonzero and writes nothing to new dir
        q16_path = tmp_repo / "witnesses" / "witness_Q16_S27.txt"
        q16_path.write_bytes(q16_path.read_bytes().replace(b"\n", b"\r\n"))
        sub_bad_out = tmp / "sub_bad_out"
        bad_cmd = [
            sys.executable,
            *iv.python_flag_args(),
            str(Path(__file__).resolve()),
            "--repo-root",
            str(tmp_repo),
            "--output-dir",
            str(sub_bad_out),
        ]
        bad_proc = subprocess.run(bad_cmd, capture_output=True, text=True, check=False)
        _require(bad_proc.returncode != 0, "Subprocess succeeded on CRLF Q16 witness")
        _require(not sub_bad_out.exists(), "Subprocess created output dir on corrupted Q16 witness")

    print("[PASS] ALL FIGURE GENERATOR SELFTESTS PASSED.")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate verified hypercube L(2,1) figures.")
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=None,
        help="Path to repository root (defaults to parent of figures/).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Directory to write PNG figures (defaults to <repo-root>/figures).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Pre-validate all shipped inputs, stage-render cleanly, and verify failure safety.",
    )
    args = parser.parse_args(argv)
    repo_root = (
        args.repo_root.resolve()
        if args.repo_root is not None
        else Path(__file__).resolve().parent.parent
    )
    output_dir = (
        args.output_dir.resolve()
        if args.output_dir is not None
        else (repo_root / "figures")
    )

    if args.selftest:
        run_selftest(repo_root)
        return 0

    generate_all_figures(repo_root, output_dir, verbose=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
