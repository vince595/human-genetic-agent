"""Independent replay of quantitative coloc and SMR summary statistics."""
import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import chi2

def quantitative_coloc_posteriors(df, outcome_sd, p1=1e-4, p2=1e-4, p12=1e-5):
    """Analytical Wakefield ABFs using scales and priors declared by the R adapter."""
    def labf(beta, se, sd):
        v = np.square(se)
        w = float(sd * .15) ** 2
        z2 = np.square(beta / se)
        return .5 * (-np.log1p(w / v) + w / (v + w) * z2)
    l1 = labf(df.QTL_BETA_ON_GWAS_EA, df.SE_QTL, df.SD_Y.iloc[0]).to_numpy()
    l2 = labf(df.BETA_GWAS, df.SE_GWAS, outcome_sd).to_numpy()
    if len(l1) < 2:
        raise ValueError("Independent H3 reference needs at least two SNPs")
    # Compute H3 directly rather than subtracting two almost identical likelihoods.
    others = l1[:, None] + l2[None, :]
    np.fill_diagonal(others, -np.inf)
    terms = np.array([0., np.log(p1) + logsumexp(l1), np.log(p2) + logsumexp(l2),
        np.log(p1 * p2) + logsumexp(others), np.log(p12) + logsumexp(l1 + l2)])
    return np.exp(terms - logsumexp(terms))

def smr_delta(b_gwas, se_gwas, b_qtl, se_qtl):
    """Single-instrument ratio and independent-trait delta-method variance."""
    if b_qtl == 0 or min(se_qtl, se_gwas) <= 0:
        raise ValueError("Nonzero instrument and positive uncertainty required")
    beta = b_gwas / b_qtl
    se = np.hypot(se_gwas / b_qtl, b_gwas * se_qtl / b_qtl**2)
    return float(beta), float(se), float(chi2.sf((beta / se) ** 2, df=1))

def replay_molecular(directory, outcome_sd):
    data = pd.read_csv(directory / "coloc.input.tsv", sep="\t", dtype={"FEATURE": str})
    reported = pd.read_csv(directory / "coloc.tsv", sep="\t", dtype={"FEATURE": str})
    by_feature = reported.set_index("FEATURE")
    delta = []
    for feature, rows in data.groupby("FEATURE"):
        expected = quantitative_coloc_posteriors(rows, outcome_sd)
        observed = by_feature.loc[feature, [f"PP.H{i}.abf" for i in range(5)]].to_numpy(float)
        delta.append(float(np.max(abs(expected - observed))))
    s = pd.read_csv(directory / "smr.smr", sep=r"\s+")
    p_relative = []
    for row in s.itertuples():
        b, se, p = smr_delta(row.b_GWAS, row.se_GWAS, row.b_eQTL, row.se_eQTL)
        if not np.isclose(b, row.b_SMR, rtol=5e-5) or not np.isclose(se, row.se_SMR, rtol=5e-5):
            raise ValueError("SMR output disagrees with the independent delta-method estimates")
        p_relative.append(abs(p / row.p_SMR - 1))
    return max(delta), max(p_relative)
