"""Set tests for independent samples. Only the declared effect allele is counted."""

import numpy as np
import pandas as pd
from scipy import stats

from .analysis import matrix, numeric, read_table


def _sample_table(path, samples, phenotype=False):
    data = read_table(path)
    if phenotype and list(data) != ["IID", "Y"]:
        raise ValueError("Expected burden phenotype columns IID, Y")
    if len(data.columns) < 2 or data.columns[0] != "IID":
        raise ValueError("Expected IID followed by numeric values")
    if data.IID.duplicated().any() or set(data.IID) != set(samples):
        raise ValueError("Sample IDs must match dosage uniquely")
    return numeric(data.set_index("IID").loc[samples])


def _membership(path, variants, eaf, threshold):
    groups = read_table(path)
    if list(groups) != ["SET", "SNP", "EA", "NEA"]:
        raise ValueError("Expected variant_sets columns SET, SNP, EA, NEA")
    if not groups.SET.str.fullmatch(r"\S+").all() or groups.duplicated(["SET", "SNP"]).any():
        raise ValueError("Invalid SET or duplicate SET/SNP membership")
    indices = pd.Index(variants.SNP).get_indexer(groups.SNP)
    if (indices < 0).any():
        raise ValueError("Unknown SNP in variant_sets")
    for allele in ("EA", "NEA"):
        source = variants[allele].str.upper()
        if not source.str.fullmatch("[ACGT]+").all():
            raise ValueError("Expected explicit biallelic DNA alleles")
        variants[allele] = source
        groups[allele] = groups[allele].str.upper()
        if not np.array_equal(source.to_numpy()[indices], groups[allele].to_numpy()):
            raise ValueError("Allele mismatch in variant_sets. Check EA and NEA orientation.")
    if (variants.EA == variants.NEA).any():
        raise ValueError("Identical EA and NEA")
    # An alias or an allele swap must never double count the same locus.
    if variants.duplicated(["CHR", "POS"]).any():
        raise ValueError("Require one biallelic variant per position")
    groups["EAF"] = eaf[indices]
    groups["STATUS"] = np.select(
        [groups.EAF.isin([0, 1]), groups.EAF > threshold],
        ["monomorphic", "above_max_eaf"], default="included",
    )
    return groups, indices


def _linear_test(y, covariates):
    design = np.column_stack((np.ones(len(y)), covariates))
    df = len(y) - design.shape[1] - 1
    if df < 1 or np.linalg.matrix_rank(design) < design.shape[1]:
        raise ValueError("Insufficient residual degrees of freedom or collinear covariates")
    q, _ = np.linalg.qr(design, mode="reduced")
    response = y - q @ (q.T @ y)
    if np.linalg.norm(response) <= 1e-12 * np.linalg.norm(y):
        raise ValueError("Constant phenotype or explained by covariates")

    def test(score):
        x = score - q @ (q.T @ score)
        ss = x @ x
        if ss <= 1e-24 * (score @ score):
            return {"STATUS": "collinear"}
        beta = (x @ response) / ss
        residual = response - beta * x
        rss = residual @ residual
        if rss <= 1e-24 * (response @ response):
            return {"STATUS": "perfect_fit"}
        se = np.sqrt(rss / (df * ss))
        return {"BETA": beta, "SE": se, "DF": df, "P": 2 * stats.t.sf(abs(beta / se), df)}

    return test


def _fisher_test(y):
    if set(y) != {0, 1}:
        raise ValueError("Fisher requires both 0 (controls) and 1 (cases)")
    cases = y == 1

    def test(score):
        carrier = score > 0
        a = int(np.sum(cases & carrier))
        b = int(np.sum(cases)) - a
        c = int(np.sum(~cases & carrier))
        d = len(y) - a - b - c
        result = {"CASE_CARRIERS": a, "CASE_NONCARRIERS": b,
                  "CTRL_CARRIERS": c, "CTRL_NONCARRIERS": d}
        if a + c in (0, len(y)):
            return dict(result, STATUS="constant_carrier")
        odds, p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return dict(result, OR=odds, P=p)

    return test


def burden(paths, study, out):
    variants = matrix(paths["dosage"], ["SNP", "CHR", "POS", "EA", "NEA"])
    if "mask_members" in paths:
        annotated = read_table(paths["mask_members"])
        lookup = variants.set_index("SNP")
        matched = lookup.reindex(annotated.SNP)
        if (not np.array_equal(matched.CHR.values, annotated.CHR.astype(int).values)
                or not np.array_equal(matched.POS.values, annotated.POS.astype(int).values)):
            raise ValueError("VEP variant IDs or coordinates disagree with dosage")
    samples = variants.columns[5:].tolist()
    dosage = numeric(variants.iloc[:, 5:])
    if np.any((dosage < 0) | (dosage > 2)):
        raise ValueError("EA dosage must be in [0,2]")
    y = _sample_table(paths["burden_pheno"], samples, phenotype=True).ravel()
    cov = np.empty((len(y), 0))
    if study.burden_model == "linear":
        if "covariates" in paths:
            cov = _sample_table(paths["covariates"], samples)
        test = _linear_test(y, cov)
    elif study.burden_model == "fisher":
        if "covariates" in paths or not np.isin(dosage, [0, 1, 2]).all():
            raise ValueError("Fisher requires hard calls and no covariates")
        test = _fisher_test(y)
    else:
        raise ValueError("Choose a burden_model")

    groups, indices = _membership(
        paths["variant_sets"], variants, dosage.mean(axis=1) / 2, study.burden_max_eaf
    )
    groups.to_csv(out / "burden_variants.tsv", sep="\t", index=False)
    rows = []
    for name, block in groups.groupby("SET", sort=True):
        keep = indices[block.index[block.STATUS == "included"]]
        row = {"SET": name, "N": len(y), "N_INPUT": len(block), "N_VARIANTS": len(keep)}
        if len(keep) < study.burden_min_variants:
            row["STATUS"] = "too_few_variants"
        else:
            row.update(test(dosage[keep].sum(axis=0)))
            row.setdefault("STATUS", "tested")
        rows.append(row)

    result = pd.DataFrame(rows)
    tested = result.STATUS == "tested"
    if not tested.any():
        result.to_csv(out / "burden.tsv", sep="\t", index=False)
        raise ValueError("No testable sets. Inspect burden.tsv and burden_variants.tsv")
    p = result.loc[tested, "P"].to_numpy()
    if not np.isfinite(p).all():
        raise ValueError("Nonfinite burden statistics. Check input scaling.")
    result.loc[tested, "Q_BH"] = stats.false_discovery_control(p, method="bh")
    result.sort_values(["P", "SET"]).to_csv(out / "burden.tsv", sep="\t", index=False)
    return {
        "model": study.burden_model,
        "samples": len(y),
        "covariates": cov.shape[1],
        "max_eaf": study.burden_max_eaf,
        "min_variants": study.burden_min_variants,
        "tested_sets": int(tested.sum()),
        "skipped_sets": int((~tested).sum()),
        "bh_lt_05": int((result.Q_BH < 0.05).sum()),
        "min_p": float(p.min()),
    }
