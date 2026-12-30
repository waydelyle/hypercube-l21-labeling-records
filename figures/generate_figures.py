#!/usr/bin/env python3
"""
Generate publication-grade PNG figures for hypercube L(2, 1)-labeling bounds
and explicit witness structural verification.

Outputs (kept <= 150 KB each via clean vector-raster balance and PNG compression):
  1. figures/lambda_qn_bounds_landscape.png
  2. figures/parity_product_structure.png
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from PIL import Image


def save_compact_png(fig, out: Path, dpi: int = 150) -> None:
    """Save figure as a crisp 256-color indexed PNG (<= 150 KB, zero visual degradation)."""
    fig.savefig(out, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    img = Image.open(out).convert("RGB")
    q = img.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE)
    q.save(out, format="PNG", optimize=True)


REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
WITNESS_DIR = REPO_ROOT / "witnesses"
FIG_DIR = REPO_ROOT / "figures"


def load_records(max_n: int = 34):
    ns, lbs, priors, news, statuses = [], [], [], [], []
    with (DATA_DIR / "records.csv").open() as f:
        for row in csv.DictReader(f):
            n = int(row["n"])
            if 5 <= n <= max_n:
                ns.append(n)
                lbs.append(int(row["lower_bound"]))
                priors.append(int(row["prior_published_ub"]))
                news.append(int(row["new_ub"]))
                statuses.append(row["status"])
    return (
        np.array(ns),
        np.array(lbs),
        np.array(priors),
        np.array(news),
        statuses,
    )


def load_witness(path: Path) -> tuple[int, int, np.ndarray]:
    tokens = path.read_text().split()
    assert tokens[0] == "EXPLICIT"
    n = int(tokens[1])
    span = int(tokens[2])
    arr = np.array([int(t) for t in tokens[3:]], dtype=np.int32)
    assert arr.size == (1 << n)
    return n, span, arr


def compute_edge_gaps(n: int, labels: np.ndarray) -> np.ndarray:
    """Compute exact histogram of |f(u) - f(v)| across all n * 2^(n-1) edges of Q_n."""
    max_lbl = int(labels.max())
    hist = np.zeros(max_lbl + 1, dtype=np.int64)
    idx = np.arange(labels.size, dtype=np.int32)
    for bit in range(n):
        mask = 1 << bit
        u = idx[(idx & mask) == 0]
        v = u | mask
        gaps = np.abs(labels[u] - labels[v])
        hist += np.bincount(gaps, minlength=max_lbl + 1)
    assert int(hist.sum()) == (labels.size * n) // 2
    assert hist[0] == 0 and hist[1] == 0
    return hist


def make_bounds_landscape() -> Path:
    ns, lbs, priors, news, statuses = load_records(34)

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
    for n_val, p_val, u_val, st in zip(ns[imp_mask], priors[imp_mask], news[imp_mask], np.array(statuses)[imp_mask]):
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

    for n_val, rp, rn, st in zip(ns[imp_mask], r_prior[imp_mask], r_new[imp_mask], np.array(statuses)[imp_mask]):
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
    out = FIG_DIR / "lambda_qn_bounds_landscape.png"
    save_compact_png(fig, out, dpi=150)
    return out


def make_parity_product_structure() -> Path:
    n15, s15, f15 = load_witness(WITNESS_DIR / "witness_Q15_S25.txt")
    n16, s16, f16 = load_witness(WITNESS_DIR / "witness_Q16_S27.txt")

    cnt15 = np.bincount(f15, minlength=s15 + 1)
    cnt16 = np.bincount(f16, minlength=s16 + 1)
    gaps15 = compute_edge_gaps(n15, f15)
    gaps16 = compute_edge_gaps(n16, f16)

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

    out = FIG_DIR / "parity_product_structure.png"
    save_compact_png(fig, out, dpi=150)
    return out


def main() -> None:
    p1 = make_bounds_landscape()
    p2 = make_parity_product_structure()
    for p in (p1, p2):
        sz = p.stat().st_size
        print(f"[FIGURE] {p.name}: {sz} bytes ({sz / 1024:.1f} KB)")
        assert sz <= 150 * 1024, f"{p.name} exceeds 150 KB ({sz} bytes)"


if __name__ == "__main__":
    main()
