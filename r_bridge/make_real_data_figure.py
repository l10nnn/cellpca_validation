"""Visual summary of Step 2 real-dataset validation:
Panel A: Subspace angle vs R reference (cellPCA or MacroPCA) across TopGear, Glass, Golub.
Panel B: Wall-clock runtime (log scale) and failure/timeout markers across p = 11 .. 7129.

Reads results/real_datasets_summary.csv and saves results/fig_real_datasets.png.
"""
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
IN_CSV = ROOT / "results" / "real_datasets_summary.csv"
OUT_PNG = ROOT / "results" / "fig_real_datasets.png"

METHOD_ORDER = [
    ("CellPCA (robustcov 0.2.1)", "CellPCA (robustcov)", "#D55E00"),
    ("DDC(OneStepWrapping)->ROBPCA (RobPy)", "DDC(wrap)→ROBPCA", "#009E73"),
    ("DDC->ROBPCA (RobPy default)", "DDC(def)→ROBPCA", "#E69F00"),
    ("PCP (dfm/pcp)", "PCP (dfm)", "#0072B2"),
    ("ROBPCA (RobPy)", "ROBPCA", "#56B4E9"),
    ("Spherical PCA (RobPy)", "Spherical PCA", "#CC79A7"),
    ("PCA (scikit-learn)", "PCA", "#888888"),
]

DS_ORDER = [
    ("topgear_cc_scaled", "TopGear\n(245×11, q=2)", "angle_vs_R_cellPCA"),
    ("glass_clean", "Glass\n(180×737, q=4)", "angle_vs_R_cellPCA"),
    ("golub_top500", "Golub-500\n(72×500, q=2)", "angle_vs_R_cellPCA"),
    ("golub_full", "Golub-Full\n(72×7129, q=2)", "angle_vs_R_cellPCA"),
]


def main():
    df = pd.read_csv(IN_CSV)
    plt.rcParams.update({"font.size": 12, "axes.titlesize": 14, "axes.labelsize": 13,
                         "legend.fontsize": 10.5, "xtick.labelsize": 11, "ytick.labelsize": 11})
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 5.8))

    x = np.arange(len(DS_ORDER))
    width = 0.11

    # Panel A: Subspace angle vs R reference
    for idx, (m_full, m_short, col) in enumerate(METHOD_ORDER):
        offset = (idx - (len(METHOD_ORDER) - 1) / 2) * width
        vals = []
        statuses = []
        for ds_id, _, ref_col in DS_ORDER:
            sub = df[(df.dataset == ds_id) & (df.method == m_full)]
            if sub.empty:
                vals.append(np.nan)
                statuses.append("missing")
            else:
                r = sub.iloc[0]
                v = r[ref_col]
                if pd.isna(v):
                    v = r["angle_vs_R_MacroPCA"]
                vals.append(v if r["status"] == "ok" else np.nan)
                statuses.append(r["status"])
        ax1.bar(x + offset, [0 if pd.isna(v) else v for v in vals], width=width * 0.9,
                color=col, label=m_short, zorder=3)
        for xi, v, st in zip(x + offset, vals, statuses):
            if st != "ok":
                tag = "T" if "timeout" in str(st) else "E"
                ax1.text(xi, 2.0, tag, ha="center", va="bottom", fontsize=8.5, fontweight="bold",
                         color="#b00020", zorder=4)

    ax1.set_xticks(x)
    ax1.set_xticklabels([lbl for _, lbl, _ in DS_ORDER])
    ax1.set_ylabel("largest principal angle vs R reference (°)")
    ax1.set_title("Subspace disagreement vs R cellPCA (authors' reference)\n(T = timeout >60s, E = error)")
    ax1.set_ylim(0, 92)
    ax1.grid(axis="y", color="#e5e5e5", lw=0.8)
    for sp in ("top", "right"):
        ax1.spines[sp].set_visible(False)

    # Panel B: Runtime vs dimension p (log-log style over ordered datasets)
    rt_ds = [
        ("topgear_cc_scaled", "TopGear\np=11"),
        ("golub_top500", "Golub-500\np=500"),
        ("glass_clean", "Glass\np=737"),
        ("golub_full", "Golub-Full\np=7129"),
    ]
    xr = np.arange(len(rt_ds))
    rt_methods = METHOD_ORDER + [
        ("R cellWise::MacroPCA (reference)", "R MacroPCA (ref.)", "#333333"),
        ("R cellPCA, authors' code (reference)", "R cellPCA (ref.)", "#000000"),
    ]
    for m_full, m_short, col in rt_methods:
        ys = []
        for ds_id, _ in rt_ds:
            sub = df[(df.dataset == ds_id) & (df.method == m_full)]
            if sub.empty or sub.iloc[0]["status"] != "ok":
                ys.append(np.nan)
            else:
                ys.append(max(float(sub.iloc[0]["seconds"]), 1e-3))
        ls = "--" if "ref." in m_short else "-"
        mk = "X" if "cellPCA (ref" in m_short else ("P" if "MacroPCA" in m_short else "o")
        ax2.plot(xr, ys, marker=mk, ls=ls, lw=2.2, ms=7, color=col, label=m_short)

    ax2.set_yscale("log")
    ax2.set_xticks(xr)
    ax2.set_xticklabels([lbl for _, lbl in rt_ds])
    ax2.set_ylabel("wall-clock runtime (seconds, log scale)")
    ax2.set_title("Scalability across real-dataset dimensions (p = 11 .. 7129)")
    ax2.grid(axis="y", which="both", color="#e5e5e5", lw=0.7)
    for sp in ("top", "right"):
        ax2.spines[sp].set_visible(False)

    handles, labels = ax2.get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=5, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.14, 1, 1))
    fig.savefig(OUT_PNG, dpi=300)
    print("saved", OUT_PNG)


if __name__ == "__main__":
    main()
