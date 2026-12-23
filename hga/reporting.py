"""Local Markdown and printable HTML. Use only measured statistics and registered settings."""
from html import escape

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from .plan import TASKS
from .plots import plot_lock


def figures(out):
    for name in ("burden", "rvtests", "saige", "scdrs", "ldsc"):
        path = out / (name + ".tsv")
        if not path.is_file():
            continue
        data = pd.read_csv(path, sep=r"\s+" if name == "saige" else "\t")
        with plot_lock:
            fig = Figure(figsize=(7.6, 3.6), layout="constrained")
            ax = fig.subplots()
            if name == "ldsc":
                key, se = ("rg", "rg_se") if "rg" in data else ("observed_h2", "h2_se")
                ax.errorbar(data.at[0, key], 0, xerr=1.96 * data.at[0, se],
                            fmt="o", color="#006b67", capsize=6)
                ax.axvline(0, color="#718898", lw=1)
                ax.set(yticks=[], xlabel=f"{key}  (estimate and approximate 95% interval)")
            elif name == "scdrs":
                ax.bar(np.arange(1, len(data) + 1), data.N_BH_05, color="#006b67")
                ax.set(xlabel="Trait row in scdrs.tsv", ylabel="Cells with BH q < 0.05")
            else:
                p = data["Pvalue" if name == "saige" else "P"].dropna().to_numpy(float)
                ordered = np.sort(p)[::-1]
                ax.scatter(np.arange(1, len(p) + 1), -np.log10(np.maximum(ordered, 1e-300)),
                           color="#006b67", s=22)
                ax.set(xlabel="Tests ranked from largest to smallest P", ylabel="−log10(P), capped at 300")
            ax.spines[["top", "right"]].set_visible(False)
            ax.set_title(path.name, loc="left", fontweight="bold")
            for ext in ("png", "svg", "pdf"):
                fig.savefig(out / f"{name}_summary.{ext}", dpi=170)


CN = dict(
    metasoft="METASOFT 固定效应、随机效应与 Han–Eskin RE2 检验",
    gwama="GWAMA 固定与随机效应荟萃分析",
    fastgwa="GCTA fastGWA 稀疏混合模型", sbayesrc="GCTB SBayesRC 汇总统计插补与权重估计",
    magma="MAGMA 基因检验", magma_sets="MAGMA 竞争性基因集检验", magma_property="MAGMA 基因属性回归",
    bayes="GCTB 个体水平贝叶斯回归", sbayes="GCTB 汇总统计贝叶斯回归",
    upstream="已登记的上游软件流程及输出文件检查",
    meta_random="跨队列随机效应荟萃分析与固定效应对照", meta_ivw="跨队列逆方差固定效应合并及异质性检验", metal="METAL 荟萃分析",
    plink_meta="PLINK 固定与随机效应荟萃分析", prs_score="PLINK 2 外部权重评分",
    prs_sbayesr="GCTB SBayesR 权重与个体评分", prs_sbayesrc="GCTB SBayesRC 功能注释模型与个体评分",
    prs_cs="PRS-CS 连续收缩与个体评分", fusion="FUSION 染色体分区 TWAS",
    spredixcan="S-PrediXcan 单组织 TWAS", smultixcan="S-MultiXcan 跨组织 TWAS",
    gwas="GWAS 汇总统计质控与边际关联图", cis_qtl="顺式 QTL 加性线性回归，双侧 t 检验",
    align="按坐标和等位基因对齐效应", convert="转换已对齐的下游分析输入", plink="导出效应等位基因剂量",
    tensorqtl="tensorQTL 数值复核", smr="SMR 和 HEIDI 检验", coloc="区域 coloc.abf 共定位分析",
    single_cell="Scanpy 计数矩阵质控", gwaslab="GWASLab 质控", grm="GCTA 遗传关系矩阵",
    greml="单性状 GREML", cojo="GCTA 条件联合分析", sbayesr="GCTB 贝叶斯回归",
    clawbio="公开变异查询", spatial_plot="空间 LDSC 富集图", gene_set_enrichment="基因集富集与 BH 校正",
    annotation_qc="注释汇总质控", human_align="局部序列比对", clinvar_annotate="ClinVar 匹配",
    regenie="REGENIE 岭回归预测及留一染色体关联检验", saige_gene="SAIGE-GENE+ 稀疏 GRM 零模型与分类方差比",
    vep="离线 Ensembl VEP 注释", functional_masks="转录本筛选与等位基因特异性掩码",
    ldsc="LD Score 回归", scdrs="人类单细胞疾病相关评分", burden="效应等位基因聚合", rvtests="VCF 区间检验",
)


def _methods(study, steps, zh):
    def tr(en, cn):
        return cn if zh else en

    for step in steps:
        description = CN[step] if zh else TASKS[step][0]
        if step == "burden":
            model = (tr("OLS on summed EA dosage, two-sided t test", "EA 剂量和的线性回归，双侧 t 检验")
                     if study.burden_model == "linear" else tr("Two-sided carrier Fisher test", "携带者双侧 Fisher 检验"))
            description = f"{model} · 0 < EAF ≤ {study.burden_max_eaf:g}"
        elif step == "rvtests":
            description = f"RVTESTS {study.rvtests_test} · MAF ≤ {study.rvtests_max_maf:g}"
        elif step == "cis_qtl":
            description += f" · TSS ±{study.window_bp:,} bp"
        elif step == "functional_masks":
            description += " · " + ", ".join(study.mask_types)
        elif step in ("regenie", "saige_gene"):
            description += f" · {study.outcome_type} · {study.threads} CPU"
            if step == "saige_gene" or study.regenie_sets:
                description += f" · {tr('frequency ceiling', '频率上限')} {study.set_max_maf:g}"
        elif step == "cojo":
            description += f" · {study.cojo_mode} · R² {study.cojo_collinear:g}"
            if study.cojo_mode == "select":
                description += f" · P {study.cojo_p:g}"
        elif step in ("bayes", "sbayes"):
            description += f" · {study.gctb_model}"
        elif step == "fastgwa":
            description += " · " + ("GLMM" if study.outcome_type == "cc" else "MLM")
        elif step == "meta_random":
            description += " · " + ("Paule–Mandel" if study.meta_tau == "pm" else "DerSimonian–Laird")
        elif step == "metal":
            description += f" · {study.meta_scheme} · {study.meta_overlap}"
        elif step == "ldsc":
            description += " · " + ("rg" if study.ldsc_other else "h²")
        elif step == "scdrs":
            description += f" · {study.scdrs_controls} " + tr("control gene sets", "组对照基因集")
        yield f"{step} · {description}"


def _text(value):
    if isinstance(value, float):
        return f"{value:.6g}"
    return str(value if value is not None else "NA").replace("\n", " ").replace("|", " / ")


NOTES_ZH = {
    "Numerical disagreement": "tensorQTL 数值不一致，请查看 tensorqtl.tsv。",
    "The reported lead": "先导 eQTL 标准误差异超过 0.01%，请核查 SMR 版本和输入检验分布。",
    "SMR association": "SMR 关联不能单独证明中介机制。检查 HEIDI 和 LD 假设。BESD 导入可能根据原始 P 值和正态分位数调整标准误。",
    "coloc.abf": "coloc.abf 假设每个区域内每种性状至多有一个因果变异。",
    "Partial database": "数据库覆盖不全。请查看 lookup/raw_results.json，缺失计数不能按零解释。",
    "Some reported": "部分 P 值与正态 Wald 检验相差超过 10 倍。请检查 flags.tsv 和模型。",
    "RVTESTS uses": "RVTESTS 使用队列 MAF 和区间定义。请在 rvtests.tsv、原始关联结果及 rv.log 中核查遗漏集合、警告和表型编码。",
    "Inspect burden": "检查 burden.tsv 及 burden_variants.tsv 中的跳过原因、EA 频率、样本独立性及效应方向。",
    "Unadjusted carrier": "携带者 Fisher 检验未调整协变量。请核查祖源、批次和零格。",
    "BH covers": "BH 校正覆盖所有已检验的配对。特征层面的置换推断需要单独分析。",
    "Allele alignment": "等位基因对齐本身不能证明共享因果变异或中介机制。",
    "No interpretable": "没有可解释的配对，请检查标识符、等位基因和坐标。",
    "Review LD": "解释前请核查 LD 参考人群与等位基因频率是否匹配。",
    "Check independent": "解释后验估计前，请检查独立链和收敛情况。",
}


def _finding(task, result, zh):
    if task in {"burden", "rvtests"}:
        n, skipped, hits = (result[k] for k in ("tested_sets", "skipped_sets", "bh_lt_05"))
        p = _text(result["min_p"])
        if zh:
            return f"共检验 {n} 个集合，跳过 {skipped} 个。最小名义 P 值为 {p}，其中 {hits} 个集合的 BH 校正值低于 0.05。"
        return f"{n} sets were tested and {skipped} skipped. The smallest nominal P was {p}. {hits} sets had BH q below 0.05."
    if task == "ldsc":
        label, key, se = (("rg", "rg", "rg_se") if "rg" in result else ("h²", "observed_h2", "h2_se"))
        return f"{label} = {result[key]:.5g} (SE {result[se]:.5g})"
    if task == "scdrs":
        cells, traits = result["cells"], result["traits"]
        return (f"本次分析覆盖 {cells} 个细胞和 {traits} 项性状。" if zh
                else f"The analysis scored {cells} cells across {traits} traits.")
    return ""


STYLE = """body{max-width:850px;margin:4% auto;padding:0 22px;font:16px/1.5 system-ui;color:#183349}
h2{color:#076a66;border-top:2px solid #c2ddd9;padding-top:12px}img,table{width:100%}
th{text-align:left}td{text-align:right}td,th{border-bottom:1px solid #dce6ef;padding:6px}
pre{background:#eff6f6;padding:14px;white-space:pre-wrap}a{color:#00665d;display:inline-block;
margin:0 14px 8px 0}body,pre{overflow-wrap:anywhere}img,tr{break-inside:avoid}"""


def report(info, study, out, audit):
    figures(out)
    plots = sorted(p.name for p in out.glob("*.png"))
    files = sorted(p.name for p in out.iterdir())
    for zh in (False, True):
        def tr(en, cn):
            return cn if zh else en

        title = f"HGA · {info['study']}"
        kind = tr("Synthetic data", "合成数据") if study.synthetic else tr("Registered study", "登记研究")
        subtitle = f"{kind} · {study.build or '—'} · {info['run_id']}"
        md = [f"# {title}", "", subtitle, ""]
        html = [f"<h1>{escape(title)}</h1><p>{escape(subtitle)}</p>"]

        def section(label):
            md.extend(["", f"## {label}", ""])
            html.append(f"<h2>{escape(label)}</h2>")

        def para(value):
            md.extend([escape(value, quote=False), ""])
            html.append(f"<p>{escape(value)}</p>")

        section(tr("Methods", "研究方法"))
        for method in _methods(study, info["steps"], zh):
            para(method)
        section(tr("Results", "结果"))
        for task, result in info["metrics"].items():
            if finding := _finding(task, result, zh):
                para(finding)
            md.extend([f"### {task}", "", tr("| Metric | Value |", "| 指标 | 数值 |"), "|---|---:|"])
            html.append(f"<h3>{escape(task)}</h3><table>")
            for key, value in result.items():
                label = _text(value)
                md.append(f"| {escape(_text(key))} | {escape(label)} |")
                html.append(f"<tr><th>{escape(str(key))}</th><td>{escape(label)}</td></tr>")
            md.append("")
            html.append("</table>")
        if plots:
            section(tr("Figures", "图表"))
            for name in plots:
                md.extend([f"![{name}]({name})", ""])
                html.append(f'<img src="{escape(name)}" alt="{escape(name)}">')
        section(tr("Interpretation and limitations", "解释与局限"))
        if study.synthetic:
            para(tr("Synthetic checks establish software behavior only.", "合成数据仅用于验证程序行为。"))
        if set(info["steps"]) & {"rvtests", "burden"}:
            para(tr("BH is per action over estimable sets. Check missed sets and ancestry.",
                    "每个动作仅对本次可估计的集合进行 BH 校正。请核查遗漏集合及祖源。"))
        if "ldsc" in info["steps"]:
            para(tr("Check the intercept, reference ancestry and warnings in ldsc.log.",
                    "核查截距、参考人群及 ldsc.log 中的全部警告。"))
        if "magma" in info["steps"]:
            para(tr("BH correction is separate for genes, sets and properties. Check gene windows, background, LD and mapping coverage.",
                    "基因、基因集和基因属性分别进行 BH 校正。请核查基因窗口、背景、LD 和映射覆盖率。"))
        if "scdrs" in info["steps"]:
            para(tr("Cell BH is per trait. Cells from the same donor are correlated.",
                    "按性状分别对细胞进行 BH 校正。来自同一供体的细胞并不独立。"))
        if "upstream" in info["steps"]:
            para(tr("Native jobs validate exit status and declared files only. Inspect each tool log and the statistical output.",
                    "原生流程只核验退出状态与声明的输出文件。请复核各软件的日志与统计结果。"))
        if set(info["steps"]) & {"metal", "meta_ivw", "meta_random", "plink_meta", "gwama", "metasoft"}:
            para(tr("Review sample overlap, heterogeneity, trait units and allele coding across cohorts.",
                    "请核查各队列的样本重叠、异质性、表型单位及效应等位基因编码。"))
        if "meta_random" in info["steps"]:
            para(tr("Normal intervals treat estimated heterogeneity as known. With few cohorts the uncertainty in tau² can be substantial. Random effects do not correct shared samples.",
                    "正态近似区间未纳入研究间方差的估计误差。队列较少时 τ² 估计可能不稳定。随机效应不能校正样本重叠。"))
        if any(step.startswith("prs_") for step in info["steps"]):
            para(tr("These are weighted sums. Validate discrimination and calibration independently in the target population.",
                    "评分为加权和。需要独立数据评估目标人群中的区分度和校准度。"))
        if set(info["steps"]) & {"fusion", "spredixcan", "smultixcan"}:
            para(tr("TWAS tests associations with genetically predicted expression. Check model coverage, LD and multiple testing before interpreting a tissue or gene.",
                    "TWAS 检验遗传预测表达与性状的关联。请核查模型覆盖、LD 和多重检验，避免直接推断因果关系。"))
        for note in info["notes"]:
            para(next((v for k, v in NOTES_ZH.items() if note.startswith(k)), note) if zh else note)
        section(tr("Reproducibility", "复现与校验"))
        versions = audit["versions"]
        para(f"HGA {versions['human-genetic-agent']} · Python {versions['python']} · {audit['started']}")
        para(tr("Replace WORKSPACE with the original workspace. See the manifest for hashes, settings and commands.",
                "将 WORKSPACE 换成原工作区路径。运行清单记录了文件哈希、参数和外部命令。"))
        commands = (f"hga --root WORKSPACE verify {info['run_id']}\n"
                    f"hga --root WORKSPACE run {info['study']} --tasks {' '.join(info['steps'])}")
        md.extend(["~~~sh", commands, "~~~"])
        html.append(f"<pre>{escape(commands)}</pre>")
        section(tr("Files", "文件"))
        for filename in ["manifest.json", *files]:
            md.append(f"- [{filename}]({filename})")
            html.append(f'<a href="{escape(filename)}">{escape(filename)}</a> ')
        stem = "report.zh-CN" if zh else "report"
        (out / f"{stem}.md").write_text("\n".join(md) + "\n", encoding="utf8")
        page = (f'<!doctype html><html lang="{tr("en","zh-CN")}"><meta charset="utf-8">'
                f'<meta name="viewport" content="width=device-width,initial-scale=1">'
                f"<title>{escape(title)}</title><style>{STYLE}</style><body>" + "".join(html) + "</body></html>")
        (out / f"{stem}.html").write_text(page, encoding="utf8")
