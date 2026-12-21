"""Real executables only. Enable explicitly in an isolated Linux test environment."""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from hga.demo import generate
from hga.engine import run, verify

pytestmark = pytest.mark.skipif(os.environ.get("HGA_NATIVE_TESTS") != "1", reason="Opt-in external stack")


def analyze(root, task, **fields):
    studies = root / "studies"
    studies.mkdir(exist_ok=True)
    config = dict(tasks=[task], build="GRCh38", synthetic=True, **fields)
    (studies / "native.json").write_text(json.dumps(config))
    info = run(root, "native")
    assert verify(root, info["run_id"])["verified"]
    return info["metrics"][task]


def test_regenie(tmp_path):
    generate(tmp_path)
    data = tmp_path / "demo-data"
    pheno = pd.read_csv(data / "phenotype.txt", sep="\t", header=None, names=["FID", "IID", "Y"])
    pheno.to_csv(tmp_path / "phenotypes.tsv", sep="\t", index=False)
    result = analyze(tmp_path, "regenie", bfile="demo-data/cohort", association_pheno="phenotypes.tsv",
                     outcome_type="quant", regenie_block=100)
    assert result["tested"] == 1000
    (tmp_path / "sets.list").write_text("TEST1 1 10000 sim0,sim1,sim2\n")
    (tmp_path / "annotations.txt").write_text("".join(f"sim{i} TEST1 missense\n" for i in range(3)))
    (tmp_path / "masks.txt").write_text("M1 missense\n")
    result = analyze(tmp_path, "regenie", bfile="demo-data/cohort", association_pheno="phenotypes.tsv",
                     outcome_type="quant", regenie_block=100, regenie_sets="sets.list",
                     regenie_annotations="annotations.txt", regenie_masks="masks.txt", set_max_maf=0.5)
    assert result["mode"] == "set" and result["tested"] == 1


def test_vep():
    root = Path(os.environ["HGA_VEP_CACHE"])
    (root / "query.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "21\t25585733\trs142513484\tC\tT\t.\tPASS\t.\n"
    )
    result = analyze(root, "vep", input_vcf="query.vcf", vep_cache_version=84)
    assert result["annotated_records"] == 1


def test_ldsc(tmp_path):
    rng = np.random.default_rng(143)
    n = 10000
    ld = rng.uniform(1, 20, n)
    ref = pd.DataFrame(dict(CHR=1, SNP=[f"rs{i}" for i in range(n)], BP=np.arange(n) + 1, L2=ld))
    ref.to_csv(tmp_path / "ld.l2.ldscore.gz", sep="\t", index=False)
    (tmp_path / "ld.l2.M_5_50").write_text("100000\n")
    z = rng.normal(size=n)
    for name in ("a", "b"):
        y = np.sqrt(1 + ld * .15) * (z + rng.normal(size=n)) / np.sqrt(2)
        pd.DataFrame(dict(SNP=ref.SNP, A1="A", A2="C", Z=y, N=50000)).to_csv(
            tmp_path / f"{name}.sumstats.gz", sep="\t", index=False
        )
    common = dict(ancestry="SIM", ld_ancestry="SIM", ld_build="GRCh38",
                  ldsc_ref="ld", ldsc_weights="ld", ldsc_sumstats="a.sumstats.gz")
    h2 = analyze(tmp_path, "ldsc", **common)
    rg = analyze(tmp_path, "ldsc", ldsc_other="b.sumstats.gz", **common)
    assert h2["observed_h2"] == pytest.approx(.2739, abs=.001)
    assert rg["rg"] == pytest.approx(.5113, abs=.001)
    assert 0 < rg["p"] < 1e-50


def test_scdrs(tmp_path):
    import anndata as ad
    from scipy.sparse import csr_matrix

    rng = np.random.default_rng(98)
    x = csr_matrix(rng.poisson(rng.uniform(.05, 3, 2000), (320, 2000)).astype("float32"))
    data = ad.AnnData(x, obs=pd.DataFrame({"celltype": ["A", "B"] * 160},
                      index=[f"c{i}" for i in range(320)]),
                      var=pd.DataFrame(index=[f"G{i}" for i in range(2000)]))
    data.write_h5ad(tmp_path / "cells.h5ad")
    (tmp_path / "score.gs").write_text("TRAIT\tGENESET\nTraitA\t" + ",".join(data.var_names[:80]) + "\n")
    result = analyze(tmp_path, "scdrs", h5ad="cells.h5ad", scdrs_gs="score.gs",
                     scdrs_controls=100, scdrs_group="celltype")
    assert result["group_analysis"] and result["cells"] == 320


def test_saige():
    # Public SAIGE example from the revision pinned in the native workflow.
    root = Path(os.environ["HGA_SAIGE_EXAMPLE"]).resolve()
    frame = pd.read_csv(root / "pheno_1000samples.txt_withdosages_withBothTraitTypes.txt", sep=r"\s+")
    frame["FID"] = frame.IID
    for name, cols in [("traits", ["y_binary"]), ("cov", ["x1", "x2"])]:
        frame[["FID", "IID", *cols]].to_csv(root / (name + ".tsv"), sep="\t", index=False)
    grm = "sparseGRM_relatednessCutoff_0.125_1000_randomMarkersUsed.sparseGRM.mtx"
    result = analyze(root, "saige_gene",
                     bfile="nfam_100_nindep_0_step1_includeMoreRareVariants_poly_22chr.forCate_vr",
                     association_pheno="traits.tsv", phenotype_column="y_binary",
                     association_covariates="cov.tsv", outcome_type="cc", sparse_grm=grm,
                     sparse_ids=grm + ".sampleIDs.txt", saige_vcf="genotype_100markers.vcf.gz",
                     saige_chrom=1, saige_groups="group_new_chrposa1a2.txt",
                     saige_annotations="lof,missense:lof,missense:lof:synonymous")
    assert result["regions"] >= 1 and result["skato_reported"] >= 1
