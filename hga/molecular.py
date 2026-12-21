"""Analysis adapters for independent cross-checks and donor-aware count aggregation."""

import contextlib
import sys

import numpy as np
import pandas as pd
from scipy import sparse, stats

from .analysis import qtl_inputs


def compare_tensor(paths, nominal, out):
    import torch

    with contextlib.redirect_stdout(sys.stderr):
        from tensorqtl import cis

    variants, features, samples, design, dosage, traits = qtl_inputs(paths)
    residualizer = (
        cis.Residualizer(torch.from_numpy(design[:, 1:].copy())) if design.shape[1] > 1 else None
    )
    df = len(samples) - design.shape[1] - 1
    groups = []
    for feature, pairs in nominal.groupby("FEATURE"):
        indices = variants.index.to_series().set_axis(variants.SNP).loc[pairs.SNP].to_numpy()
        i = features.index[features.FEATURE == feature][0]
        t, b, se = cis.calculate_cis_nominal(
            torch.from_numpy(dosage[indices]),
            torch.from_numpy(traits[i]),
            residualizer=residualizer,
            return_af=False,
        )
        check = pairs[["FEATURE", "SNP", "BETA", "SE", "P"]].copy()
        check["tensor_beta"] = b.numpy().reshape(-1)
        check["tensor_se"] = se.numpy().reshape(-1)
        check["tensor_p"] = 2 * stats.t.sf(np.abs(t.numpy().reshape(-1)), df)
        groups.append(check)
    result = pd.concat(groups, ignore_index=True)
    a = result[["BETA", "SE", "P"]].to_numpy()
    b = result[["tensor_beta", "tensor_se", "tensor_p"]].to_numpy()
    # Tiny P values must agree on the log scale as well as on the absolute scale.
    if (a[:, 2] <= 0).any() or (b[:, 2] <= 0).any():
        raise ValueError("P-value underflow in tensorQTL comparison")
    delta_p = np.abs(np.log10(a[:, 2]) - np.log10(b[:, 2]))
    result["abs_log10_p"] = delta_p
    result["concordant"] = np.isclose(a, b, rtol=1e-5, atol=1e-12).all(axis=1) & (delta_p <= 1e-4)
    result.to_csv(out / "tensorqtl.tsv", sep="\t", index=False)
    if not np.isfinite(b).all():
        raise ValueError("Nonfinite tensorQTL estimate. Inspect tensorqtl.tsv.")
    if not result.concordant.all():
        n = int((~result.concordant).sum())
        raise ValueError(f"{n} tensorQTL estimates outside tolerance; inspect tensorqtl.tsv.")
    return {
        "pairs": len(result),
        "concordant": int(result.concordant.sum()),
        "max_abs_log10_p_diff": float(delta_p.max()),
        "max_abs_beta_diff": float(np.max(abs(a[:, 0] - b[:, 0]))),
        "max_abs_se_diff": float(np.max(abs(a[:, 1] - b[:, 1]))),
    }


def single_cell(path, study, out):
    import scanpy as sc

    adata = sc.read_h5ad(path)
    if not adata.obs_names.is_unique or not adata.var_names.is_unique:
        raise ValueError("Unique cell and feature identifiers required")
    layer = study.counts_layer
    counts = adata.layers[layer] if layer else adata.X
    if counts is None or not adata.n_obs or not adata.n_vars:
        raise ValueError("No cell count matrix")
    values = counts.data if sparse.issparse(counts) else counts
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError("Use a raw, nonnegative integer counts layer")
    qc, _ = sc.pp.calculate_qc_metrics(adata, layer=layer, percent_top=None, log1p=False)
    qc.to_csv(out / "cells.tsv", sep="\t", index_label="cell")
    summary = {
        "cells": adata.n_obs,
        "features": adata.n_vars,
        "counts": int(qc.total_counts.sum()),
        "median_genes": float(qc.n_genes_by_counts.median()),
    }
    if study.donor_key:
        keys = [study.donor_key]
        if study.cell_type_key:
            keys.append(study.cell_type_key)
        meta = adata.obs[keys]
        if meta.isna().any().any() or len(set(keys)) != len(keys):
            raise ValueError("Missing or duplicate grouping keys")
        groups = meta.groupby(keys, observed=True, sort=True).indices
        valid = [(key, idx) for key, idx in groups.items() if len(idx) >= study.min_cells]
        if not valid:
            raise ValueError("No pseudobulk group meets min_cells")
        rows = np.concatenate([np.full(len(ids), i) for i, (_, ids) in enumerate(valid)])
        cols = np.concatenate([ids for _, ids in valid])
        membership = sparse.csr_matrix(
            (np.ones(len(cols), dtype=np.int64), (rows, cols)), shape=(len(valid), adata.n_obs)
        )
        bulk = membership @ sparse.csr_matrix(counts, dtype=np.int64)
        sparse.save_npz(out / "pseudobulk.npz", bulk)
        pd.DataFrame({"gene": adata.var_names}).to_csv(out / "genes.tsv", index=False, sep="\t")
        groups_meta = meta.iloc[[ids[0] for _, ids in valid]].copy()
        groups_meta["n_cells"] = [len(ids) for _, ids in valid]
        groups_meta.to_csv(out / "groups.tsv", sep="\t", index=False)
        summary.update(
            donors=int(groups_meta[study.donor_key].nunique()),
            groups=len(valid),
            excluded_cells=int(adata.n_obs - len(cols)),
        )
    return summary
