"""Shared actions for CLI, API and MCP. Only local study manifests select inputs."""

import re
from pathlib import Path

from .engine import run
from .pipeline_config import EXTENSIONS
from .plan import TASKS, Task, get_study, plan, resolve_tasks
from .upstream import INDEX, describe


def catalog(root: Path):
    studies = {}
    for path in sorted((root / "studies").glob("*.json")):
        try:
            study = get_study(root, path.stem)
            entry = {"tasks": resolve_tasks(study.tasks), "synthetic": study.synthetic}
            if "upstream" in study.tasks:
                entry["upstream_tools"] = [s.tool for s in study.native_steps]
            studies[path.stem] = entry
        except (ValueError, OSError):
            studies[path.stem] = {"error": "Invalid study configuration"}
    return {"studies": studies, "actions": {key: spec[0] for key, spec in TASKS.items()},
            "upstream": {key: describe(key) for key in INDEX}}


# Offline conversational shortcut. Complex requests can be planned by a host model via MCP.
INTENTS = {
    **{k: pattern for ext in EXTENSIONS for k, pattern in ext.INTENTS.items()},
    "regenie": r"regenie",
    "saige_gene": r"saige(?:[ _-]?gene\+?)?",
    "vep": r"(?<![a-z])vep(?![a-z])|loftee",
    "functional_masks": r"functional[ _-]?masks?|功能掩码|功能掩膜",
    "ldsc": r"ldsc|ld[ -]?score regression|遗传相关",
    "scdrs": r"scdrs|单细胞疾病相关",
    "rvtests": r"rvtests?|skat(?:[-_ ]?o)?|exactcmc|zeggini|(?<![a-z])cmc(?![a-z])",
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
    "sbayesr": r"sbayes[ _-]?r(?![a-z])",
    "clawbio": r"clawbio",
    "spatial_plot": r"空间富集图|spatial.enrichment|plot.spatial",
    "gene_set_enrichment": r"基因集富集|gene.set.enrichment",
    "annotation_qc": r"nirvana|annotation.qc|注释质控",
    "human_align": r"align.human|human.sequence|人类序列比对",
    "clinvar_annotate": r"clinvar|vcf.ann|vcf.注释",
}


def match_tasks(question: str, registered=()) -> list[str]:
    """Use the same intent boundaries for resource planning and execution proposals."""
    question = question.casefold()
    if re.search(r"不做|不运行|不进行|不需要|不要|排除|without|exclude|don['’]t|\b(no|not|skip|avoid)\b", question):
        raise ValueError("Use positive task names or an explicit task list")
    if question.strip() in TASKS and not (
        question.strip() == "sbayesr" and "sbayes" in registered and "sbayesr" not in registered
    ):
        return [question.strip()]
    cohort = re.search(INTENTS["saige_gene"], question) or re.search(INTENTS["regenie"], question)
    if not cohort and (re.search(INTENTS["burden"], question) or re.search(INTENTS["rvtests"], question)) and re.search(
        r"firth|logistic|逻辑回归|混合模型|mixed.model|(?<!un)weighted|加权", question
    ):
        raise ValueError("Requested burden method is unsupported")
    # Keep human sequence alignment distinct from GWAS/QTL allele alignment.
    allele_query = re.sub(r"align.human", "", question)
    matched = [
        k for k, pattern in INTENTS.items()
        if re.search(pattern, allele_query if k == "align" else question)
    ]
    def discard(*items):
        matched[:] = [t for t in matched if t not in items]

    if "upstream" in matched:
        return ["upstream"]
    if {"gwama", "metasoft"} & set(matched):
        discard("meta_ivw", "meta_random")
    if "plink_meta" in matched:
        discard("plink", "meta_random")
    if "meta_random" in matched and not re.search("meta|荟萃|队列合并|paule.mandel|dersimonian", question):
        raise ValueError("Specify the random-effects meta-analysis or the intended mixed model")
    if "meta_random" in matched:
        if "metal" in matched:
            raise ValueError("Choose meta_random, plink_meta, gwama or metasoft for random effects")
        if not re.search("固定效应|fixed[ -]?effect", question):
            discard("meta_ivw")
    if re.search(r"(固定效应|fixed[ -]?effects?).*(?:meta|荟萃)|(?:meta|荟萃).*(固定效应|fixed[ -]?effects?)", question):
        if not set(matched) & {"gwama", "metasoft", "metal", "plink_meta", "meta_ivw"}:
            matched.append("meta_ivw")
    if {"prs_cs", "prs_sbayesrc", "prs_sbayesr"} & set(matched):
        discard("prs_score", "sbayesr")
    if "prs_sbayesrc" in matched:
        discard("prs_sbayesr", "sbayesrc")
    if "prs_score" in matched and "snpres" in question:
        discard("sbayesr", "sbayes", "bayes")
    if ({"bayes", "sbayes"} & set(matched)) and "prs_score" in matched:
        raise ValueError("Fit the selected GCTB model and register its .snpRes as prs_weights")
    if "sbayesr" in matched and "sbayes" in registered and "sbayesr" not in registered:
        matched[matched.index("sbayesr")] = "sbayes"
    if set(matched) & {"magma_sets", "magma_property"}:
        discard("magma", "gene_set_enrichment")
    if "magma" in matched and "gene_set_enrichment" in matched:
        discard("magma", "gene_set_enrichment")
        matched.append("magma_sets")
    if re.search(r"twas|转录组(?:全基因组)?关联", question):
        choices = {"fusion", "spredixcan", "smultixcan"}
        if not choices.intersection(matched):
            supported = choices.intersection(registered)
            if len(supported) != 1:
                raise ValueError("Specify FUSION, S-PrediXcan or S-MultiXcan for TWAS")
            matched.extend(supported)
    if {"gwama", "metasoft", "metal", "plink_meta", "meta_ivw", "meta_random", "prs_score"} & set(matched) and not re.search(
        r"质控|qc|manhattan", question
    ):
        discard("gwas")
    if "ldsc" in matched and re.search(r"gsmap|空间|spatial", question):
        matched.remove("ldsc")
    if "gwas" in matched and {"ldsc", "regenie", "saige_gene", "fastgwa"}.intersection(matched) and not re.search(r"质控|qc|manhattan", question):
        matched.remove("gwas")
    if "ldsc" in matched and "greml" in matched and "greml" not in question:
        matched.remove("greml")
    if "scdrs" in matched and "single_cell" in matched and not re.search("scanpy|pseudobulk|质控", question):
        matched.remove("single_cell")
    if "functional_masks" in matched and "vep" in matched and re.search("已注释|pre.annotated|existing", question):
        matched.remove("vep")
    if {"regenie", "saige_gene"}.intersection(matched) and "rvtests" in matched and "rvtest" not in question:
        matched.remove("rvtests")
    if {"rvtests", "regenie", "saige_gene"}.intersection(matched) and "burden" in matched:
        matched.remove("burden")
    return matched


def native_matches(study, question):
    question = re.sub(r"(?<![a-z])mr[ -]mega(?![a-z])", "mrmega", question)
    names = {step.tool for step in study.native_steps}
    if re.search(r"不要|排除|不做|without|\b(no|not|skip|avoid)\b", question):
        return False
    if question.strip() in ("upstream", "原生流程"):
        return True
    requested = {tool for tool in INDEX if re.search(
        r"(?<![a-z0-9-])" + re.escape(tool) + r"(?![a-z0-9-])", question
    )}
    flags = set(re.findall(r"--[a-z0-9_-]+", question))
    available = {arg.split("=")[0].lower() for s in study.native_steps for arg in s.args}
    if not requested or requested != names or not flags <= available:
        return False
    # Do not infer a different model from the executable name alone.
    argv = " ".join(arg.lower() for s in study.native_steps for arg in s.args)
    for flag, value in re.findall(r"(--[a-z0-9_-]+)[ =]+([a-z0-9_.-]+)", question):
        if not value.startswith("--") and not re.search(
            re.escape(flag) + r"[ =]+" + re.escape(value) + r"(?:\s|$)", argv
        ):
            return False
    for method in re.findall(
        r"(?<![a-z])(fastgwa|mlma|mtcojo|cojo|grm|greml|gsmr|gwfm|pca|mbat|fastbat|acat)(?![a-z])",
        question,
    ):
        if ("reml" if method == "greml" else method) not in argv:
            return False
    for model, kind in re.findall(r"(?<![a-z])(s?bayes)[ _-]?(rc|ns|[bcsnr])(?![a-z])", question):
        if not re.search(r"--" + model + r"[ =]+" + kind + r"(?:\s|$)", argv):
            return False
    return True


def propose(root: Path, name: str, question: str):
    question = question.casefold()
    study = get_study(root, name)
    if study.tasks == ["upstream"]:
        # Only suggest this study when all requested tools agree with the registered job.
        if native_matches(study, question):
            return plan(root, name, ["upstream"])[0]
        raise ValueError("Specify the registered upstream workflow and check its local settings")
    if re.search(
        r"trans[-_ ]?qtl|因果|孟德尔|置换|permutation|finemapp|fine[- ]map|精细定位|prs[ _-]?csx|prsice|ldpred|mtcojo|gwfm",
        question,
    ):
        raise ValueError(
            "This request requires further planning. Use the host agent and the action catalog."
        )
    tasks = match_tasks(question, resolve_tasks(study.tasks))
    if {"bayes", "sbayes"} & set(tasks):
        models = re.findall(r"(?<![a-z])s?bayes[ _-]?(?:ns|[bcsnr])(?![a-z])", question)
        if any(re.sub("[ _-]", "", model) != (study.gctb_model or "").lower() for model in models):
            raise ValueError("GCTB model conflicts with the registered study")
    if "metal" in tasks:
        size = re.search(r"sample[ _-]?size|样本量加权|加权\s*z", question)
        ivw = re.search(r"stderr|inverse[ -]?variance|逆方差|反方差", question)
        overlap = re.search(r"overlap|样本重叠|共享对照|共用对照", question)
        if ((size and study.meta_scheme != "samplesize") or (ivw and study.meta_scheme != "stderr")
                or (overlap and study.meta_overlap != "estimate")):
            raise ValueError("Requested METAL scheme or overlap adjustment conflicts with the study")
    if "meta_random" in tasks:
        if (re.search(r"paule.mandel|\bpm\b", question) and study.meta_tau != "pm"
                or re.search(r"dersimonian|\bdl\b", question) and study.meta_tau != "dl"):
            raise ValueError("Requested tau estimator differs from meta_tau")
    if "fastgwa" in tasks:
        if (re.search("glmm|mlm-binary|病例|二分类", question) and study.outcome_type != "cc"
                or re.search(r"mlm(?!-binary)|quantitative|定量", question) and study.outcome_type != "quant"):
            raise ValueError("fastGWA model conflicts with the registered study")
    if "cojo" in tasks:
        for pattern, mode in [(r"--cojo-cond|conditional only|条件分析", "conditional"),
                              (r"--cojo-joint|joint only|仅联合", "joint"),
                              (r"--cojo-slct|stepwise|逐步", "select")]:
            if re.search(pattern, question) and study.cojo_mode != mode:
                raise ValueError("COJO mode conflicts with the registered study")
    if not tasks:
        raise ValueError(
            "No supported action recognized. Use 'hga list' to inspect available actions."
        )
    proposal = plan(root, name, tasks)[0]
    if "regenie" in tasks and "skat" in question:
        raise ValueError("Use registered SAIGE-GENE+ or RVTESTS for kernel tests")
    if "regenie" in tasks and re.search(INTENTS["burden"], question) and not get_study(root, name).regenie_sets:
        raise ValueError("REGENIE burden requires the registered set, annotation and mask files")
    if "ldsc" in tasks and re.search("遗传相关|genetic correlation|--rg", question):
        if not get_study(root, name).ldsc_other:
            raise ValueError("Genetic correlation needs ldsc_other")
    if "rvtests" in tasks:
        settings = proposal["rvtests_settings"]
        methods = re.findall(r"skato|skat|exactcmc|zeggini|(?<![a-z])cmc(?![a-z])",
                             re.sub(r"skat[-_ ]o", "skato", question))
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
