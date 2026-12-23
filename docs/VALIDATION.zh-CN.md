# 验证范围与复核方法

[English](VALIDATION.md) · [首页](README.zh-CN.md)

[核心与 RVTESTS 验证](https://github.com/vince595/human-genetic-agent/actions/workflows/test.yml) · [原生软件验证](https://github.com/vince595/human-genetic-agent/actions/workflows/native.yml)

## 发布检查

| 环节 | 检查内容 | 结论边界 |
| --- | --- | --- |
| 核心 | Windows、macOS、Ubuntu，Python 3.12，CLI、HTTP、MCP、打包及 ZIP 启动 | 原生软件单独验收。 |
| 负荷检验 | 完整设计矩阵 OLS、Fisher 组合数枚举、BH、跳过原因、等位基因异常、文件变更 | 400 个模拟样本，按独立个体建模。 |
| RVTESTS 2.1.0 | 九种性状与方法组合，exactCMC 和携带者 Fisher 对照 | CMC、Zeggini、SKAT 和 SKAT-O 验证程序执行及结果格式，未独立校准。 |
| REGENIE 4.1.3 | 两步流程，240 人、1,000 个标记和一个集合掩码 | 模拟定量性状，未做大型二分类队列性能验证。 |
| SAIGE-GENE+ | 官方镜像、上游模拟队列、稀疏零模型、方差比、VCF 集合检验 | 单条常染色体、二分类性状，GRM 预先准备。 |
| VEP / LOFTEE | 真实离线 VEP 与 Ensembl 小型测试缓存。用构造数据检查 LOFTEE 参数、HC 排除与掩码传递 | 尚未使用完整 GRCh38 插件数据库完成验收。 |
| LDSC | 一万个模拟标记，观测尺度 h² 约 0.2739，rg 约 0.5113 | 位点少会触发上游警告。数值仅用于回归测试。 |
| scDRS 1.0.2 | 320 个细胞、2,000 个特征、100 组对照、两个细胞群 | 检查评分与分组输出，不能据此进行人群推断。 |
| gsMap | 安装、版本、命令和带方向 Z 值转换 | 组织全流程和完整 Compose 基准尚未验收。 |

## 复跑检查

~~~sh
python -m pip install ".[server,test,spatial,alignment,pgxindex]"
python -m pytest -q -rs tests
python release.py
~~~

使用新建的虚拟环境及空 dist 目录。上方工作流列出环境版本和准确命令。`HGA_RVTESTS_INTEGRATION=1` 开启有 pysam 依赖的真实 VCF 对照，`HGA_NATIVE_TESTS=1` 开启对应原生测试。只在已配置的环境执行相应测试项。合成测试不读取私有研究数据。

## 公开数据基准

GEUVADIS 开发基准把 445 名供体拆为 223 和 222 两组，两组分析相同的分子性状。该设计用于核对方向与数值一致性，不能独立验证疾病关联。PBMC3k 使用一名供体检查计数完整性。[开发基准的详细测量](BENCHMARK.zh-CN.md) 与发布检查分开记录。

## 主分支 1.0.0 补充验证

GCTA 1.95.4 的 COJO 三种模式和 fastGWA 两种模型、PLINK 1.9 的定量与病例对照 Meta 分析、PLINK 2 评分、GCTB 2.5.5、PRS-CS 和 MAGMA 1.10 做过小规模原生软件测试。部分程序通过隔离的 Linux 环境运行，宿主与客体之间转换了路径。SBayesR 和 SBayesRC 在 60 名模拟受试者上的个体评分与剂量矩阵直接计算一致。两种随机效应估计均按不同队列覆盖情况，与逐位点参考算法进行了比较。

BayesNS 在两组小样本中输出非有限估计，程序按预期拦截。改变初始设置后获得有限结果，短链测试无法确认模型收敛。Linux 持续集成使用模拟队列运行 METAL 两种加权方案、GWAMA 和 METASOFT。GWAMA 原始 P 值与正态分布计算值分别保留，详见[数值核对](GWAMA.md)。样本重叠校正及 RE2 的统计校准需另行验证。TWAS 和 MAGMA 到 scDRS 的完整衔接以接口和结果文件测试为主，仍需在配套数据与实际软件环境中验证。原生命令入口只检查执行和文件，不能据此认为每种模型均经过统计校准。详见[分项验证记录](VALIDATION.md)。
