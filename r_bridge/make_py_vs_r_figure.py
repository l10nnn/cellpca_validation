"""Plot direct pairwise largest principal angle angle(V_Python, V_R cellPCA) vs gamma for p=20 and p=200.

Reads results/py_vs_r_summary.csv and saves results/fig_py_vs_r.png.
"""
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
IN_CSV = ROOT / "results" / "py_vs_r_summary.csv"
OUT_PNG = ROOT / "results" / "fig_py_vs_r.png"
REF = "R cellPCA, authors' code (reference)"

STYLE = {
    "PCA (scikit-learn)": ("PCA", "#0072B2", "o", "-", 2.0),
    "ROBPCA (RobPy)": ("ROBPCA", "#56B4E9", "s", "-", 2.0),
    "Spherical PCA (RobPy)": ("Spherical PCA", "#CC79A7", "p", "-", 2.0),
    "DDC->ROBPCA (RobPy)": ("DDC→ROBPCA (default)", "#E69F00", "D", "-", 2.2),
    "PCP (dfm/pcp)": ("PCP", "#009E73", "^", "-", 2.2),
    "CellPCA (robustcov)": ("CellPCA (robustcov 0.2.1)", "#D55E00", "v", "-", 2.6),
    "R cellWise::MacroPCA (reference)": ("R MacroPCA (inter-ref.)", "#444444", "P", "--", 2.6),
}


def main():
    s = pd.read_csv(IN_CSV)
    s = s[s.r_method == REF]
    plt.rcParams.update({"font.size": 14, "axes.titlesize": 16, "axes.labelsize": 15,
                         "legend.fontsize": 12, "xtick.labelsize": 13, "ytick.labelsize": 13})
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.6), sharey=True)
    handles = {}
    for ax, p in zip(axes, (20, 200)):
        for m, (lab, col, mk, ls, lw) in STYLE.items():
            d = s[(s.python_method == m) & (s.p == p)].sort_values("gamma")
            if d.empty:
                continue
            (h,) = ax.plot(d.gamma, d.med_py_vs_r, color=col, marker=mk, ls=ls, lw=lw, ms=8, zorder=3)
            ax.fill_between(d.gamma, d.q25_py_vs_r, d.q75_py_vs_r, color=col, alpha=0.14, lw=0, zorder=1)
            handles[m] = (h, lab)
        ax.axhline(5.0, color="#999999", ls=":", lw=1.2, zorder=0)
        ax.axhline(10.0, color="#bbbbbb", ls=":", lw=1.2, zorder=0)
        ax.set_title(f"p = {p}  (pairwise vs R cellPCA, n = 25 seeds)")
        ax.set_xlabel(r"cell shift $\gamma$ (in units of $\sigma_j$)")
        ax.set_xticks([0, 2, 4, 6])
        ax.grid(axis="y", color="#e5e5e5", lw=0.8)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel(r"direct angle $\angle(\hat{V}_{\mathrm{Py}}, \hat{V}_{\mathrm{R}})$ (°)" + "\nmedian, band = IQR")
    axes[0].set_ylim(bottom=0)
    hs = [handles[m] for m in STYLE if m in handles]
    fig.legend([h for h, _ in hs], [l for _, l in hs], loc="lower center", ncol=4, frameon=False,
               bbox_to_anchor=(0.5, 0.0), handlelength=2.8)
    fig.tight_layout(rect=(0, 0.16, 1, 1))
    fig.savefig(OUT_PNG, dpi=300)
    print("saved", OUT_PNG)


if __name__ == "__main__":
    main()
