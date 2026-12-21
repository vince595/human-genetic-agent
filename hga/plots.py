from threading import Lock

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure

# Matplotlib has process-wide font and drawing state.
plot_lock = Lock()


def draw(gwas, qtl, out, synthetic):
    with plot_lock:
        if gwas is not None:
            fig = Figure(figsize=(11, 4.4), layout="constrained")
            ax, qq = fig.subplots(1, 2, width_ratios=[2.7, 1])
            offset = 0
            ticks, labels = [], []
            for i, (chrom, group) in enumerate(gwas.groupby("CHR")):
                pos = group.POS + offset
                ax.scatter(
                    pos,
                    -np.log10(group.P),
                    color=["#116766", "#4b80ae"][i % 2],
                    s=9,
                    alpha=0.8,
                    linewidths=0,
                    rasterized=True,
                )
                ticks.append((pos.min() + pos.max()) / 2)
                labels.append(str(chrom))
                offset = pos.max()
            ax.set_xticks(ticks, labels)
            ax.axhline(-np.log10(5e-8), color="#bd583e", lw=1, ls="--")
            ax.set(title="GWAS associations", xlabel="Chromosome", ylabel="Observed −log₁₀(P)")
            observed = -np.log10(np.sort(gwas.P))
            expected = -np.log10((np.arange(len(gwas)) + 0.5) / len(gwas))
            qq.plot([0, expected.max()], [0, expected.max()], "--", lw=1, color="#bd583e")
            qq.scatter(expected, observed, s=10, color="#116766", rasterized=True)
            qq.set(
                title="Quantile–quantile", xlabel="Expected −log₁₀(P)", ylabel="Observed −log₁₀(P)"
            )
            save(fig, out, "gwas", synthetic)
        if qtl is not None:
            fig = Figure(figsize=(8.2, 4.6), layout="constrained")
            ax = fig.subplots()
            top = qtl.iloc[0]
            region = qtl[qtl.FEATURE == top.FEATURE]
            ax.axvline(0, color="#768890", lw=1, ls="--")
            y = -np.log10(region.P.clip(lower=np.finfo(float).tiny))
            ax.scatter(region.DIST / 1000, y, color="#116766", s=30)
            ax.scatter(top.DIST / 1000, y.iloc[0], color="#bd583e", s=50)
            ax.set(xlabel="Position relative to TSS (kb)", ylabel="Nominal −log₁₀(P)")
            ax.set_title(
                f"cis-QTL  |  {top.FEATURE}  ·  chr{top.CHR}  ·  {top.SNP}", parse_math=False
            )
            save(fig, out, "cis", synthetic)


def save(fig, out, filename, synthetic):
    if synthetic:
        fig.suptitle("HGA   /   Synthetic example", color="#52626a", fontsize=11)
    for axis in fig.axes:
        axis.spines[["right", "top"]].set_visible(False)
        axis.grid(axis="y", alpha=0.12)
        axis.set_axisbelow(True)
    save_formats(fig, out, filename)


FORMATS = ("png", "pdf", "svg")


def save_formats(fig, out, filename):
    """Use common format and font settings; caller holds plot_lock."""
    with mpl.rc_context({"svg.fonttype": "none", "pdf.fonttype": 42}):
        for kind in FORMATS:
            fig.savefig(out / f"{filename}.{kind}", dpi=180 if kind == "png" else 300)
