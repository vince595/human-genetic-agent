"""Wrappers for isolated LDSC and scDRS installations."""
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control

from .backends import execute


def command(binaries, name):
    prefix = binaries.get(name + "_python")
    return ([prefix] if prefix else []) + [binaries[name]]


def _ld_estimate(log, label):
    match = re.search(r"^" + label + r":\s+([-+0-9.eE]+)\s+\(([-+0-9.eE]+)\)", log, re.M)
    if not match:
        raise ValueError("Missing LDSC estimate. Inspect ldsc.log")
    estimate, se = map(float, match.groups())
    if not math.isfinite(estimate) or not math.isfinite(se) or se <= 0:
        raise ValueError("Invalid LDSC estimate or SE")
    return estimate, se


def ldsc(paths, study, binaries, out, commands):
    names = ["ldsc_sumstats"] + (["ldsc_other"] if study.ldsc_other else [])
    for key in names:
        if "," in str(paths[key]):
            raise ValueError("LDSC paths cannot contain commas")
        seen = set()
        for frame in pd.read_csv(paths[key], sep=r"\s+", dtype=str, chunksize=100000):
            if not {"SNP", "A1", "A2", "N", "Z"} <= set(frame):
                raise ValueError("Supply munged LDSC SNP A1 A2 N Z statistics")
            values = frame[["N", "Z"]].to_numpy(float)
            if (not np.isfinite(values).all() or (values[:, 0] <= 0).any()
                    or frame.SNP.isna().any() or frame.SNP.duplicated().any()
                    or seen.intersection(frame.SNP) or (frame.A1 == frame.A2).any()
                    or not frame[["A1", "A2"]].isin(list("ACGT")).all().all()):
                raise ValueError("Invalid munged statistics or duplicate SNPs")
            seen.update(frame.SNP)
        if not seen:
            raise ValueError("No variants in munged input")
    suffix = ".l2.ldscore.gz"
    prefixes = [str(paths[k + suffix]).removesuffix(suffix) for k in ("ldsc_ref", "ldsc_weights")]
    if any("," in p for p in prefixes):
        raise ValueError("LDSC reference prefixes cannot contain commas")
    args = command(binaries, "ldsc") + [
        "--rg" if study.ldsc_other else "--h2", ",".join(str(paths[k]) for k in names),
        "--ref-ld", prefixes[0], "--w-ld", prefixes[1], "--out", "ldsc",
    ]
    execute(args, out, "ldsc_process", commands)
    log = (out / "ldsc.log").read_text(encoding="utf8")
    if "Traceback" in log or "Analysis finished" not in log:
        raise ValueError("Incomplete LDSC analysis")
    result = {"analysis": "rg" if study.ldsc_other else "h2",
              "warnings": len(re.findall("WARNING", log, re.I))}
    if study.ldsc_other:
        result["rg"], result["rg_se"] = _ld_estimate(log, "Genetic Correlation")
        p = re.search(r"^P:\s+(\S+)", log, re.M)
        if not p or not 0 <= float(p[1]) <= 1:
            raise ValueError("Missing genetic correlation P")
        result["p"] = float(p[1])
    else:
        result["observed_h2"], result["h2_se"] = _ld_estimate(log, "Total Observed scale h2")
        result["intercept"], result["intercept_se"] = _ld_estimate(log, "Intercept")
    pd.DataFrame([result]).to_csv(out / "ldsc.tsv", sep="\t", index=False)
    return result


def _gene_set(paths, study, binary, out, commands):
    """Create a human gene set using explicit identifiers and the upstream weight rule."""
    from .analysis import read_table

    source = study.scdrs_source
    if source == "gs":
        return paths["scdrs_gs"], {}
    metrics = {}
    if source == "magma":
        genes = read_table(out / "magma.tsv")[["GENE", "ZSTAT"]]
        mapping = read_table(paths["scdrs_map"])
        if (list(mapping) != ["GENE", "SYMBOL"] or mapping.GENE.duplicated().any()
                or mapping.SYMBOL.duplicated().any() or mapping.GENE.eq("").any()):
            raise ValueError("Use a one-to-one GENE and SYMBOL mapping")
        both = genes.merge(mapping, on="GENE", validate="one_to_one")
        metrics = {"mapped_genes": len(both), "unmapped_genes": len(genes) - len(both)}
        table = both[["SYMBOL", "ZSTAT"]].copy()
        table.columns = ["GENE", study.scdrs_trait]
        source = "zscore"
    else:
        table = read_table(paths["scdrs_stats"])
    if (len(table) < 10 or len(table.columns) < 2 or table.columns[0] != "GENE"
            or not table.columns.is_unique or table.GENE.duplicated().any()
            or not table.GENE.str.fullmatch(r"[\w.-]+").all()
            or not all(re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,79}", c) for c in table.columns[1:])):
        raise ValueError("Expected at least ten unique genes and named traits")
    values = table.iloc[:, 1:].to_numpy(float)
    if not np.isfinite(values).all() or (source == "pval" and ((values <= 0) | (values > 1)).any()):
        raise ValueError("Invalid scDRS gene statistics")
    table.to_csv(out / "gene_stats.tsv", sep="\t", index=False)
    execute(binary + ["munge-gs", f"--{source}-file", "gene_stats.tsv",
                      "--weight", study.scdrs_weight, "--n-max", str(study.scdrs_top),
                      "--out-file", "derived.gs"], out, "scdrs_munge", commands)
    path = out / "derived.gs"
    if set(read_table(path).TRAIT) != set(table.columns[1:]):
        raise ValueError("scDRS traits differ after gene selection")
    return path, metrics


def scdrs(paths, study, binaries, out: Path, commands):
    binary = command(binaries, "scdrs")
    gs_path, detail = _gene_set(paths, study, binary, out, commands)
    # scDRS uses trait names as filenames. Validate the same two-column TSV before invoking it.
    gs = pd.read_csv(gs_path, sep="\t", dtype=str, keep_default_na=False)
    if (list(gs) != ["TRAIT", "GENESET"] or gs.empty or gs.TRAIT.str.lower().duplicated().any()
            or not gs.TRAIT.str.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,79}").all()):
        raise ValueError("Expected unique, filename-safe TRAIT and GENESET columns")
    for value in gs.GENESET:
        genes = value.split(",")
        if (len(genes) < 10 or len({g.split(":")[0] for g in genes}) != len(genes)
                or any(not re.fullmatch(r"[\w.-]+(?::[-+0-9.eE]+)?", g) for g in genes)
                or any(not math.isfinite(float(g.split(":")[1])) for g in genes if ":" in g)):
            raise ValueError("Invalid scDRS gene set. Use at least ten unique genes per trait")
    dest = out / "scores"
    dest.mkdir()
    common = ["--h5ad-file", str(paths["h5ad"]), "--out-folder", str(dest),
              "--flag-filter-data", "False", "--flag-raw-count", str(study.scdrs_raw)]
    downstream = bool(study.scdrs_group or study.scdrs_corr or study.scdrs_gene)
    if downstream and "@" in str(dest):
        raise ValueError("An scDRS output directory cannot contain @")
    args = binary + ["compute-score", *common, "--h5ad-species", "human", "--gs-species", "human",
                     "--gs-file", str(gs_path), "--n-ctrl", str(study.scdrs_controls),
                     "--flag-return-ctrl-norm-score", str(downstream)]
    if "scdrs_cov" in paths:
        args += ["--cov-file", str(paths["scdrs_cov"])]
    execute(args, out, "scdrs_score", commands)
    cells = None
    summary = []
    for trait in gs.TRAIT:
        frame = pd.read_csv(dest / f"{trait}.score.gz", sep="\t", index_col=0, dtype=str)
        values = frame[["norm_score", "pval"]].to_numpy(float)
        if (frame.empty or not frame.index.is_unique or frame.index.hasnans
                or not np.isfinite(values).all() or np.any((values[:, 1] < 0) | (values[:, 1] > 1))
                or (cells is not None and not frame.index.equals(cells))):
            raise ValueError("Invalid scDRS cells, scores or probabilities")
        cells = frame.index
        q = false_discovery_control(values[:, 1])
        summary.append({"TRAIT": trait, "N_CELLS": len(cells), "MIN_P": values[:, 1].min(),
                        "N_BH_05": int((q < .05).sum())})
    if downstream:
        args = binary + ["perform-downstream", *common, "--score-file", str(dest / "@.full_score.gz")]
        if study.scdrs_group:
            args.extend(["--group-analysis", study.scdrs_group])
        if study.scdrs_corr:
            args.extend(["--corr-analysis", study.scdrs_corr])
        if study.scdrs_gene:
            args.append("--gene-analysis")
        execute(args, out, "scdrs_downstream", commands)
        for row in summary:
            if study.scdrs_corr:
                corr = pd.read_csv(dest / f"{row['TRAIT']}.scdrs_cell_corr", sep="\t", index_col=0)
                if list(corr.index) != [study.scdrs_corr] or not corr.corr_mcp.between(0, 1).all():
                    raise ValueError("Invalid scDRS variable correlation")
                row["CORR_MCP"] = float(corr.corr_mcp.iloc[0])
            if study.scdrs_gene:
                gene = pd.read_csv(dest / f"{row['TRAIT']}.scdrs_gene", sep="\t", index_col=0)
                valid = gene.CORR.dropna()
                if valid.empty or not gene.index.is_unique or not valid.between(-1.00001, 1.00001).all():
                    raise ValueError("Invalid scDRS gene correlation")
                row["N_CORR_GENES"] = len(valid)
    if study.scdrs_group:
        for row in summary:
            groups = pd.read_csv(dest / f"{row['TRAIT']}.scdrs_group.{study.scdrs_group}", sep="\t")
            if (groups.empty or not groups.assoc_mcp.between(0, 1).all()
                    or not groups.n_cell.gt(0).all()):
                raise ValueError("Invalid scDRS group analysis")
            row["N_GROUPS"] = len(groups)
    pd.DataFrame(summary).to_csv(out / "scdrs.tsv", sep="\t", index=False)
    return {**detail, "gene_set_source": study.scdrs_source, "traits": len(summary),
            "cells": len(cells), "controls": study.scdrs_controls,
            "gene_analysis": study.scdrs_gene, "cell_correlation": bool(study.scdrs_corr),
            "group_analysis": bool(study.scdrs_group), "raw_counts": study.scdrs_raw,
            "cell_trait_bh_lt_05": sum(row["N_BH_05"] for row in summary)}
