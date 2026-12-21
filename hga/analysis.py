"""Small-cohort reference analyses. No imputation, strand inference or implicit joins."""

import csv
import gzip
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def read_table(path: Path) -> pd.DataFrame:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        first = stream.readline()
        sep = "\t" if "\t" in first else ","
        header = next(csv.reader([first], delimiter=sep))
    if len(set(header)) != len(header) or any(not h or h.strip() != h for h in header):
        raise ValueError("Duplicate, empty or untrimmed column names")
    with warnings.catch_warnings():
        warnings.simplefilter("error", pd.errors.ParserWarning)
        table = pd.read_csv(
            path, sep=sep, dtype=str, keep_default_na=False, encoding="utf-8-sig", index_col=False
        )
    if table.empty:
        raise ValueError("Empty input table")
    return table


def validate_variants(df):
    for col in ("EA", "NEA"):
        df[col] = df[col].str.upper()
        if not df[col].isin(list("ACGT")).all():
            raise ValueError("Only biallelic SNVs are supported. Check EA and NEA.")
    if (df.EA == df.NEA).any():
        raise ValueError("Identical effect and other alleles")


def validate_coordinates(df, key, pos):
    if df[key].duplicated().any() or not df[key].str.fullmatch(r"\S+").all():
        raise ValueError(f"Duplicate or empty/invalid {key}")
    df["CHR"] = df["CHR"].str.replace(r"(?i)^chr", "", regex=True)
    for col, maximum in [("CHR", 22), (pos, 2**31 - 1)]:
        value = pd.to_numeric(df[col], errors="coerce")
        if not (value.between(1, maximum) & (value % 1 == 0)).all():
            raise ValueError(f"Invalid {col}. Use autosomes 1-22 and 1-based integer coordinates.")
        df[col] = value.astype("int64")


def gwas(path, out):
    df = read_table(path)
    aliases = {
        "A1": "EA",
        "A2": "NEA",
        "BP": "POS",
        "B": "BETA",
        "FREQ": "EAF",
        "PVAL": "P",
        "P_VALUE": "P",
        "RSID": "SNP",
        "#CHROM": "CHR",
        "CHROM": "CHR",
    }
    df.columns = [aliases.get(c.upper(), c.upper()) for c in df.columns]
    if df.columns.duplicated().any():
        raise ValueError("Ambiguous columns after GWAS alias mapping")
    required = ["SNP", "CHR", "POS", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"]
    if missing := set(required) - set(df):
        raise ValueError(
            f"Missing GWAS columns {sorted(missing)}. Supply BETA or log(OR) explicitly."
        )
    df = df[required].copy()
    validate_coordinates(df, "SNP", "POS")
    validate_variants(df)
    for col in ("BETA", "SE", "P", "N", "EAF"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
        if not np.isfinite(df[col]).all():
            raise ValueError(f"Missing or nonfinite {col}")
    if not (
        df.SE.gt(0)
        & df.P.gt(0)
        & df.P.le(1)
        & df.N.gt(2)
        & df.EAF.between(0, 1, inclusive="neither")
    ).all():
        raise ValueError("Require SE>0, 0<P<=1, N>2 and 0<EAF<1. Resolve rounded P=0 upstream.")
    df = df.sort_values(["CHR", "POS", "SNP"]).reset_index(drop=True)
    df.to_csv(out / "gwas.tsv", sep="\t", index=False)
    ma = df[["SNP", "EA", "NEA", "EAF", "BETA", "SE", "P", "N"]]
    ma.to_csv(
        out / "gwas.ma",
        sep="\t",
        index=False,
        header=["SNP", "A1", "A2", "freq", "b", "se", "p", "N"],
    )
    # A diagnostic only. Score, mixed-model and rounded statistics can differ from Wald tests.
    log_wald = np.log(2) + stats.norm.logsf(abs(df.BETA / df.SE))
    drift = np.abs(log_wald - np.log(df.P)) > np.log(10)
    pal = (df.EA + df.NEA).isin(["AT", "TA", "CG", "GC"])
    qc = {
        "variants": len(df),
        "palindromic": int(pal.sum()),
        "wald_p_diff_gt_10x": int(drift.sum()),
        "p_lt_5e_8": int((df.P < 5e-8).sum()),
        "min_p": float(df.P.min()),
    }
    df.loc[drift | pal, ["SNP"]].assign(palindromic=pal, wald_p_diff_gt_10x=drift).to_csv(
        out / "flags.tsv", sep="\t", index=False
    )
    return df, qc


def matrix(path, columns):
    df = read_table(path)
    if df.columns[: len(columns)].tolist() != columns or len(df.columns) == len(columns):
        raise ValueError(f"Expected {columns} followed by sample IDs")
    validate_coordinates(df, columns[0], columns[2])
    return df


def numeric(df):
    values = df.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Missing or nonfinite matrix entries")
    return values


def qtl_inputs(paths):
    g = matrix(paths["dosage"], ["SNP", "CHR", "POS", "EA", "NEA"])
    y = matrix(paths["traits"], ["FEATURE", "CHR", "TSS"])
    validate_variants(g)
    samples = g.columns[5:].tolist()
    if set(samples) != set(y.columns[3:]):
        raise ValueError("Dosage and trait sample IDs differ")
    n = len(samples)
    design = np.ones((n, 1))
    if "covariates" in paths:
        cov = read_table(paths["covariates"])
        if cov.columns[0] != "IID" or cov.IID.duplicated().any() or set(cov.IID) != set(samples):
            raise ValueError("Covariate sample IDs must match uniquely")
        design = np.column_stack((design, numeric(cov.set_index("IID").loc[samples])))
    df = n - design.shape[1] - 1
    if df < 1 or np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("Insufficient residual degrees of freedom or collinear covariates")
    dosage = numeric(g[samples])
    if np.any((dosage < 0) | (dosage > 2)):
        raise ValueError("Effect allele dosage must be in [0,2]")
    traits = numeric(y[samples])
    return g, y, samples, design, dosage, traits


def cis_qtl(paths, window, out):
    g, y, samples, design, dosage, traits = qtl_inputs(paths)
    n = len(samples)
    df = n - design.shape[1] - 1
    # Frisch-Waugh-Lovell: project BOTH y and x off intercept and covariates.
    q, _ = np.linalg.qr(design, mode="reduced")
    xres = dosage - (dosage @ q) @ q.T
    yres = traits - (traits @ q) @ q.T
    ss = np.sum(xres**2, axis=1)
    usable = ss > 1e-24 * n
    pairs = []
    skipped = 0
    for i, (feature, chrom, tss) in enumerate(y.iloc[:, :3].itertuples(index=False, name=None)):
        cis = ((g.CHR == chrom) & ((g.POS - tss).abs() <= window)).to_numpy()
        skipped += int((cis & ~usable).sum())
        indices = np.flatnonzero(cis & usable)
        if not len(indices):
            continue
        response = yres[i]
        if np.linalg.norm(response) <= 1e-12 * np.linalg.norm(traits[i]):
            raise ValueError("Trait is constant or explained entirely by covariates")
        x = xres[indices]
        beta = (x @ response) / ss[indices]
        rss = np.sum((response - beta[:, None] * x) ** 2, axis=1)
        if np.any(rss <= 1e-24 * (response @ response)):
            raise ValueError("Perfect fit in cis-QTL scan. Verify phenotype and dosage inputs.")
        se = np.sqrt(rss / df / ss[indices])
        p = 2 * stats.t.sf(abs(beta / se), df)
        block = g.iloc[indices, :5].copy()
        pairs.append(
            block.assign(
                FEATURE=feature,
                DIST=block.POS - tss,
                BETA=beta,
                SE=se,
                P=p,
                N=n,
                EAF=dosage[indices].mean(axis=1) / 2,
                SD_Y=np.std(traits[i], ddof=1),
            )
        )
    if not pairs:
        raise ValueError("No estimable cis pairs. Check window, builds and dosage variance.")
    result = pd.concat(pairs, ignore_index=True)
    result["Q_PAIR_BH"] = stats.false_discovery_control(result.P.to_numpy(), method="bh")
    result = result.sort_values(["P", "FEATURE", "SNP"]).reset_index(drop=True)
    result.to_csv(out / "cis.tsv", sep="\t", index=False)
    summary = {
        "samples": n,
        "residual_df": df,
        "covariates": design.shape[1] - 1,
        "tested_pairs": len(result),
        "tested_features": int(result.FEATURE.nunique()),
        "untested_features": len(y) - result.FEATURE.nunique(),
        "skipped_zero_variance_pairs": skipped,
        "pair_bh_lt_05": int((result.Q_PAIR_BH < 0.05).sum()),
        "min_p": float(result.P.min()),
    }
    return result, summary


def align(gwas_df, qtl_df, out):
    fields = ["SNP", "CHR", "POS", "EA", "NEA", "BETA", "P"]
    merged = qtl_df.merge(
        gwas_df[fields], how="left", on="SNP", validate="many_to_one", suffixes=("_QTL", "_GWAS")
    )
    match = (merged.CHR_QTL == merged.CHR_GWAS) & (merged.POS_QTL == merged.POS_GWAS)
    pal = (merged.EA_QTL + merged.NEA_QTL).isin(["AT", "TA", "CG", "GC"])
    same = (merged.EA_QTL == merged.EA_GWAS) & (merged.NEA_QTL == merged.NEA_GWAS)
    swap = (merged.EA_QTL == merged.NEA_GWAS) & (merged.NEA_QTL == merged.EA_GWAS)
    conditions = [
        condition.to_numpy(dtype=bool, na_value=False)
        for condition in [merged.POS_GWAS.isna(), ~match, pal, same, swap]
    ]
    merged["STATUS"] = np.select(
        conditions,
        ["absent", "position_conflict", "palindromic", "same", "swap"],
        default="allele_conflict",
    )
    merged["QTL_BETA_ON_GWAS_EA"] = merged.BETA_QTL * merged.STATUS.map({"same": 1, "swap": -1})
    merged.to_csv(out / "alignment.tsv", index=False, sep="\t")
    counts = merged.STATUS.value_counts().to_dict()
    counts["aligned_pairs"] = int(merged.QTL_BETA_ON_GWAS_EA.notna().sum())
    return counts
