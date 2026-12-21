"""Shared actions for CLI, API and MCP. Only local study manifests select inputs."""

import re
from pathlib import Path

from .engine import run
from .plan import TASKS, Task, get_study, plan, resolve_tasks


def catalog(root: Path):
    studies = {}
    for path in sorted((root / "studies").glob("*.json")):
        try:
            study = get_study(root, path.stem)
            studies[path.stem] = {"tasks": resolve_tasks(study.tasks), "synthetic": study.synthetic}
        except (ValueError, OSError):
            studies[path.stem] = {"error": "Invalid study configuration"}
    return {"studies": studies, "actions": {key: spec[0] for key, spec in TASKS.items()}}


# Offline conversational shortcut. Complex requests can be planned by a host model via MCP.
INTENTS = {
    "plink": r"plink(?!2)",
    "convert": r"格式转换|convert",
    "tensorqtl": r"tensorqtl",
    "smr": r"smr|heidi",
    "coloc": r"coloc|共定位",
    "single_cell": r"单细胞|single.cell|scanpy|pseudobulk",
    "align": r"对齐|统一效应|等位基因方向|\balign(?:ment)?\b",
    "cis_qtl": r"qtl|表达数量性状",
    "gwaslab": r"gwaslab",
    "gwas": r"gwas(?!lab)|曼哈顿|manhattan|qq|汇总统计",
    "grm": r"\bgrm\b|亲缘矩阵|遗传关系矩阵",
    "greml": r"greml|遗传力|heritability",
    "cojo": r"cojo|条件联合",
    "sbayesr": r"sbayesr|sbayes r",
    "clawbio": r"clawbio",
    "spatial_plot": r"空间富集图|spatial.enrichment|plot.spatial",
    "gene_set_enrichment": r"基因集富集|gene.set.enrichment",
    "annotation_qc": r"nirvana|annotation.qc|注释质控",
    "human_align": r"align.human|human.sequence|人类序列比对",
    "clinvar_annotate": r"clinvar|vcf.ann|vcf.注释",
}


def propose(root: Path, name: str, question: str):
    question = question.casefold()
    if re.search(
        r"trans[-_ ]?qtl|因果|孟德尔|置换|permutation|finemapp|fine[- ]map|精细定位|ldsc|sbayesrc|不要|排除|without|exclude",
        question,
    ):
        raise ValueError(
            "This request requires further planning. Use the host agent and the action catalog."
        )
    tasks = [k for k, pattern in INTENTS.items() if re.search(pattern, question)]
    if not tasks:
        raise ValueError(
            "No supported action recognized. Use 'hga list' to inspect available actions."
        )
    return plan(root, name, tasks)[0]


def act(root: Path, name: str, tasks: list[Task] | None, execute: bool):
    if execute:
        return run(root, name, tasks)
    return plan(root, name, tasks)[0]
