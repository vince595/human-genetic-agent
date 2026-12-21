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
    "rvtests": r"rvtests?|exactcmc|zeggini|(?<![a-z])cmc(?![a-z])",
    "burden": r"burden|(?:基因|变异)?负荷(?:分析|检验|测试)?|罕见变异聚合",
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


def match_tasks(question: str) -> list[str]:
    """Use the same intent boundaries for resource planning and execution proposals."""
    if re.search(r"不做|不运行|不进行|不需要|不要|排除|without|exclude|don['’]t|\b(no|not|skip|avoid)\b", question):
        raise ValueError("Use positive task names or an explicit task list")
    if (re.search(INTENTS["burden"], question) or re.search(INTENTS["rvtests"], question)) and re.search(
        r"skat|firth|logistic|逻辑回归|混合模型|mixed.model|(?<!un)weighted|加权", question
    ):
        raise ValueError("Requested burden method is unsupported")
    # Keep human sequence alignment distinct from GWAS/QTL allele alignment.
    allele_query = re.sub(r"align.human", "", question)
    matched = [
        k for k, pattern in INTENTS.items()
        if re.search(pattern, allele_query if k == "align" else question)
    ]
    if "rvtests" in matched and "burden" in matched:
        matched.remove("burden")
    return matched


def propose(root: Path, name: str, question: str):
    question = question.casefold()
    if re.search(
        r"trans[-_ ]?qtl|因果|孟德尔|置换|permutation|finemapp|fine[- ]map|精细定位|ldsc|sbayesrc",
        question,
    ):
        raise ValueError(
            "This request requires further planning. Use the host agent and the action catalog."
        )
    tasks = match_tasks(question)
    if not tasks:
        raise ValueError(
            "No supported action recognized. Use 'hga list' to inspect available actions."
        )
    proposal = plan(root, name, tasks)[0]
    if "rvtests" in tasks:
        settings = proposal["rvtests_settings"]
        methods = re.findall(r"exactcmc|zeggini|(?<![a-z])cmc(?![a-z])", question)
        if any(m != (settings["test"] or "").casefold() for m in methods):
            raise ValueError("Requested RVTESTS method conflicts with registered study")
        if (re.search(r"定量|quantitative", question) and settings["outcome_type"] != "quant"
                or re.search(r"病例|二分类|binary|case.control", question) and settings["outcome_type"] != "cc"):
            raise ValueError("Requested RVTESTS outcome conflicts with registered study")
    if "burden" in tasks:
        model = proposal["burden_settings"]["model"]
        for pattern, expected in [(r"fisher|case.control|病例|二分类|binary", "fisher"),
                                  (r"linear|quantitative|定量|线性", "linear")]:
            if re.search(pattern, question) and model != expected:
                raise ValueError("Requested burden model conflicts with registered study")
    return proposal


def act(root: Path, name: str, tasks: list[Task] | None, execute: bool):
    if execute:
        return run(root, name, tasks)
    return plan(root, name, tasks)[0]
