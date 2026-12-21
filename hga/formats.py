"""Data contracts shared by PLINK, HGA, tensorQTL, SMR and coloc."""

import json

import numpy as np
import pandas as pd

from .analysis import qtl_inputs, read_table, validate_coordinates, validate_variants


def plink_dosage(prefix, traw, output):
    fam = pd.read_csv(
        str(prefix) + ".fam", sep=r"\s+", header=None, dtype=str, keep_default_na=False
    )
    table = read_table(traw)
    labels = (fam[0] + "_" + fam[1]).tolist()
    if table.columns[6:].tolist() != labels or fam[1].duplicated().any():
        raise ValueError("PLINK .traw and FAM sample order differs or IID is ambiguous")
    if set(fam[1]) & {"SNP", "CHR", "POS", "EA", "NEA"}:
        raise ValueError("An IID conflicts with a required column")
    table = table.rename(
        columns={"COUNTED": "EA", "ALT": "NEA", **dict(zip(labels, fam[1], strict=True))}
    )
    table = table[["SNP", "CHR", "POS", "EA", "NEA", *fam[1]]].copy()
    validate_coordinates(table, "SNP", "POS")
    validate_variants(table)
    values = table.iloc[:, 5:].to_numpy(float)
    if not np.isfinite(values).all() or np.any((values < 0) | (values > 2)):
        raise ValueError("Missing or invalid PLINK calls. Complete genotype QC first.")
    table.to_csv(output, sep="\t", index=False)
    return {"variants": len(table), "samples": len(fam), "effect": "PLINK COUNTED"}


def exchange(paths, out):
    _, features, samples, design, _, _ = qtl_inputs(paths)
    bed = features.rename(columns={"CHR": "#chr", "TSS": "end", "FEATURE": "phenotype_id"})
    bed["start"] = bed.end - 1
    bed.sort_values(["#chr", "start"])[["#chr", "start", "end", "phenotype_id", *samples]].to_csv(
        out / "phenotypes.bed", sep="\t", index=False
    )
    if design.shape[1] > 1:
        cov = read_table(paths["covariates"]).set_index("IID")
        cov.loc[samples].T.to_csv(out / "covariates.tensor.tsv", sep="\t", index_label="id")
    table = pd.read_csv(
        out / "alignment.tsv", sep="\t", keep_default_na=False, dtype={"SNP": str, "FEATURE": str}
    )
    use = table.STATUS.isin(["same", "swap"])
    selected = table.loc[use].copy()
    if selected.empty:
        raise ValueError("No unambiguous shared variants for downstream analysis")
    selected["ALIGNED_EAF"] = np.where(selected.STATUS == "swap", 1 - selected.EAF, selected.EAF)
    selected["TSS"] = selected.POS_QTL - selected.DIST
    # Fixed numeric fields only. Preserve IDs literally, including leading zeros.
    cols = [
        "SNP",
        "CHR_QTL",
        "POS_QTL",
        "EA_GWAS",
        "NEA_GWAS",
        "ALIGNED_EAF",
        "FEATURE",
        "CHR_QTL",
        "TSS",
        "FEATURE",
        "Orientation",
        "QTL_BETA_ON_GWAS_EA",
        "SE",
        "P_QTL",
    ]
    selected["Orientation"] = "NA"
    selected[cols].to_csv(
        out / "qtl.query.tsv",
        sep="\t",
        index=False,
        header=[
            "SNP",
            "Chr",
            "BP",
            "A1",
            "A2",
            "Freq",
            "Probe",
            "Probe_Chr",
            "Probe_bp",
            "Gene",
            "Orientation",
            "b",
            "se",
            "p",
        ],
    )
    gwas = pd.read_csv(out / "gwas.tsv", sep="\t", dtype={"SNP": str}, keep_default_na=False)
    coloc = selected[["FEATURE", "SNP", "QTL_BETA_ON_GWAS_EA", "SE", "SD_Y", "BETA_GWAS"]].merge(
        gwas[["SNP", "SE"]], on="SNP", suffixes=("_QTL", "_GWAS"), validate="many_to_one"
    )
    coloc.to_csv(out / "coloc.input.tsv", sep="\t", index=False)
    audit = {
        "input_pairs": len(table),
        "exported_pairs": len(selected),
        "excluded_pairs": int((~use).sum()),
        "allele_swaps": int((table.STATUS == "swap").sum()),
        "features": int(selected.FEATURE.nunique()),
    }
    (out / "conversion.json").write_text(
        json.dumps(
            {
                **audit,
                "excluded_by_reason": table.loc[~use, "STATUS"].value_counts().to_dict(),
                "bed": "0-based [TSS-1, TSS); input TSS and SMR BP 1-based",
                "effect": "GWAS EA. On swap, QTL beta changes sign and QTL EAF becomes 1-EAF.",
                "gene": "FEATURE copied as probe label. Strand unknown.",
                "sample_order": "dosage IID order, exact set required",
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    return audit
