"""Regional evidence from the harmonized variants of a completed HGA run."""
import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from .plots import plot_lock, save_formats


def _p_label(value):
    return f"{value:.3g}" if pd.notna(value) and 0 <= value <= 1 else "not available"


def draw_regional(out, synthetic=False, feature=None, destination=None):
    """Save the selected region; return None if neither backend was run."""
    smr_path, coloc_path = out / "smr.smr", out / "coloc.tsv"
    if not smr_path.is_file() and not coloc_path.is_file():
        return None
    aligned = pd.read_csv(
        out / "alignment.tsv", sep="\t",
        dtype={"FEATURE": str, "SNP": str, "CHR_QTL": str}, keep_default_na=False,
    )
    aligned = aligned.loc[aligned.STATUS.isin(["same", "swap"])].copy()
    smr = pd.read_csv(
        smr_path, sep=r"\s+", dtype={"probeID": str, "topSNP": str}, keep_default_na=False,
    ) if smr_path.is_file() else None
    coloc = pd.read_csv(
        coloc_path, sep="\t", dtype={"FEATURE": str}, keep_default_na=False,
    ) if coloc_path.is_file() else None
    if feature is None:
        if coloc is not None and not coloc.empty:
            shared = coloc.loc[coloc.FEATURE.isin(smr.probeID)] if smr is not None else coloc.iloc[0:0]
            candidates = shared if not shared.empty else coloc
            selection = candidates.sort_values(["PP.H4.abf", "FEATURE"], ascending=[False, True])
            feature = selection.iloc[0].FEATURE
            selected_by = (
                "highest coloc PP.H4 among features tested by both; ties by feature ID"
                if not shared.empty else "highest available coloc PP.H4; ties by feature ID"
            )
        elif smr is not None and not smr.empty:
            feature = smr.sort_values(["p_SMR", "probeID"]).iloc[0].probeID
            selected_by = "smallest available SMR p; ties by feature ID"
        else:
            raise ValueError("No SMR or coloc results to plot")
    else:
        selected_by = "explicit feature"
    points = aligned.loc[aligned.FEATURE == feature].sort_values(["POS_QTL", "SNP"])
    if points.empty or points.CHR_QTL.nunique() != 1 or points.SNP.duplicated().any():
        raise ValueError("Regional plotting requires unique harmonized SNPs on one chromosome")
    chromosome = points.CHR_QTL.iloc[0]
    mb = points.POS_QTL.to_numpy(float) / 1e6
    if not np.isfinite(mb).all() or (mb <= 0).any():
        raise ValueError("Invalid regional genomic coordinates")
    tests = points[["P_QTL", "P_GWAS"]].to_numpy(float)
    if not np.isfinite(tests).all() or (tests <= 0).any() or (tests > 1).any():
        raise ValueError("Regional plotting requires P values in (0, 1]")
    smr_row = None if smr is None else smr.loc[smr.probeID == feature]
    coloc_row = None if coloc is None else coloc.loc[coloc.FEATURE == feature]
    smr_row = None if smr_row is None or smr_row.empty else smr_row.iloc[0]
    coloc_row = None if coloc_row is None or coloc_row.empty else coloc_row.iloc[0]
    if smr_row is None and coloc_row is None:
        raise ValueError("No SMR or coloc result for the selected feature")
    if coloc_row is not None and int(coloc_row["nsnps"]) != len(points):
        raise ValueError("Coloc SNP count differs from harmonized regional SNP count")
    is_lead = points.SNP.eq(smr_row.topSNP).to_numpy() if smr_row is not None else None

    with plot_lock:
        fig = Figure(figsize=(11.4, 6.1), layout="constrained")
        grid = fig.add_gridspec(2, 2, width_ratios=(3.0, 1.35))
        upper = fig.add_subplot(grid[0, 0])
        lower = fig.add_subplot(grid[1, 0], sharex=upper)
        extra = fig.add_subplot(grid[0, 1])
        text_panel = fig.add_subplot(grid[1, 1])
        text_panel.axis("off")
        for i, (ax, group, color) in enumerate(
            [(upper, "cis-QTL", "#116766"), (lower, "GWAS", "#4b80ae")]
        ):
            y = -np.log10(tests[:, i])
            ax.scatter(mb, y, color=color, s=18, linewidths=0, alpha=0.82)
            if is_lead is not None and is_lead.any():
                ax.scatter(mb[is_lead], y[is_lead], color="#bd583e", marker="D", s=46,
                           label="SMR instrument", zorder=3)
                if i == 0:
                    ax.legend(loc="upper right", frameon=False, fontsize=8)
            ax.set_title(group, loc="left")
            ax.set_ylabel("−log₁₀(P)")
            ax.grid(axis="y", alpha=.16)
        upper.tick_params(labelbottom=False)
        lower.set_xlabel(f"Chromosome {chromosome} position (Mb)", parse_math=False)
        if coloc_row is None:
            extra.axis("off")
            extra.text(0, .65, "coloc not available for this feature", transform=extra.transAxes)
        else:
            post = np.array([coloc_row[f"PP.H{i}.abf"] for i in range(5)], dtype=float)
            if not np.isfinite(post).all() or (post < 0).any() or (post > 1).any():
                raise ValueError("Invalid coloc posterior probabilities")
            extra.barh(["H0", "H1", "H2", "H3", "H4"], post,
                       color=["#aabcc3"] * 4 + ["#116766"])
            extra.invert_yaxis()
            extra.set(xlim=(0, 1), xlabel="Posterior probability", title="coloc.abf")
        detail = [f"{len(points):,} harmonized SNPs"]
        if smr_row is None:
            detail += ["SMR not available for this feature"]
        else:
            detail += [
                f"SMR instrument: {smr_row.topSNP}",
                f"SMR P: {_p_label(pd.to_numeric(smr_row.p_SMR, errors='coerce'))}",
                f"HEIDI P: {_p_label(pd.to_numeric(smr_row.p_HEIDI, errors='coerce'))}",
            ]
        detail += ["No LD coloring.", "Association is not proof of mediation."]
        text_panel.text(0, .9, "\n".join(detail), va="top", fontsize=9,
                        transform=text_panel.transAxes, parse_math=False, linespacing=1.6)
        fig.suptitle(("Synthetic example · " if synthetic else "") + f"Regional evidence · {feature}",
                     fontsize=15, parse_math=False)
        destination = out if destination is None else destination
        destination.mkdir(parents=True, exist_ok=True)
        save_formats(fig, destination, "regional")
    return {"feature": feature, "selected_by": selected_by, "aligned_snps": len(points),
            "smr": smr_row is not None, "coloc": coloc_row is not None}
