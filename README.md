# BioMOA — 从组学数据到作用机制 (Mechanism of Action)

BioMOA 是一个完整的 **转录组 → 机制发现** 分析流程 R 包。输入 RNA-seq 表达矩阵和样本分组信息，自动完成差异分析、多数据库富集分析、核心基因排序、AI 辅助机制探索、机制图绘制及单页 PDF 报告生成。

适用于药物耐药机制研究、靶点发现、SCI 论文结果一键出图等场景。

## 分析流程

```
输入数据 (csv)
  │
  ├─ [1] 数据加载与QC
  │     ├─ PCA 样本聚类
  │     └─ 样本相关性热图
  │
  ├─ [2] 差异表达分析 (DESeq2 / limma)
  │     ├─ 火山图
  │     └─ Top50 DEG 热图
  │
  ├─ [3] 多数据库富集分析
  │     ├─ GO BP / CC / MF (over-representation)
  │     ├─ KEGG (over-representation)
  │     └─ Hallmark GSEA (preranked, fgsea)
  │
  ├─ [4] 核心基因排序
  │     ├─ 多因子评分 (显著性 + 倍数 + 通路计数)
  │     └─ 核心基因热图
  │
  ├─ [5] AI 辅助机制探索 (DeepSeek / OpenAI / Claude)
  │     ├─ 自动构建结构化提示词
  │     └─ 解析 JSON 结构化输出
  │
  ├─ [6] 机制图生成 (DiagrammeR)
  │     └─ 交互式 HTML + 静态 PNG
  │
  └─ [7] 单页 PDF 报告渲染 (rmarkdown)
```

## 系统要求

- **R >= 4.0.0**
- **内存 >= 4 GiB** (安装 Bioconductor 依赖需要编译 C/C++ 包，见下方注意事项)
- Linux / macOS / Windows

## 安装

### 第一步：安装依赖

```r
# 安装 BiocManager（如未安装）
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# CRAN 依赖
cran_pkgs <- c("tidyverse", "yaml", "pheatmap", "RColorBrewer", "ggrepel",
               "DiagrammeR", "htmlwidgets", "rmarkdown", "httr", "jsonlite",
               "data.table", "roxygen2")
install.packages(setdiff(cran_pkgs, installed.packages()[,"Package"]),
                 repos = "https://cloud.r-project.org")

# Bioconductor 依赖
bioc_pkgs <- c("DESeq2", "limma", "clusterProfiler", "org.Hs.eg.db",
               "msigdbr", "fgsea")
BiocManager::install(bioc_pkgs, update = FALSE, ask = FALSE)
```

### 第二步：安装 BioMOA

```bash
# 从源码安装
R CMD INSTALL BioMOA/
```

或在 R 中：

```r
# 先构建
install.packages("roxygen2", repos = "https://cloud.r-project.org")
roxygen2::roxygenize(package.dir = "BioMOA/", roclets = c("collate", "namespace", "rd"))

# 再安装
install.packages("BioMOA/", repos = NULL, type = "source")
```

### 内存不足注意事项

BioMOA 的 Bioconductor 依赖（`DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `RSQLite` 等）在安装时需要从源码编译 C/C++ 扩展，单个编译进程 (`cc1`) 就可能占用 400MB+ 内存。

如果系统内存 **< 4 GiB**，建议：

```r
# 设置单线程编译以降低峰值内存
Sys.setenv(MAKEFLAGS = "-j1")

# 逐个安装大包（装一个重启一次 R，释放内存）
BiocManager::install("RSQLite", Ncpus = 1, update = FALSE, ask = FALSE)
# 重启 R session
BiocManager::install("AnnotationDbi", Ncpus = 1, update = FALSE, ask = FALSE)
# 重启 R session
BiocManager::install("DESeq2", Ncpus = 1, update = FALSE, ask = FALSE)
# ... 以此类推
```

## 快速开始

### 1. 准备输入数据

项目目录下需要两个 CSV 文件：

**`data/raw/expression_matrix.csv`** — 表达矩阵（基因 × 样本）

| gene | Sample_1 | Sample_2 | Sample_3 | Sample_4 |
|------|----------|----------|----------|----------|
| TP53 | 1234 | 1102 | 980 | 1056 |
| EGFR | 5678 | 4320 | 5120 | 4890 |
| ... | ... | ... | ... | ... |

**`data/raw/sample_info.csv`** — 样本分组信息

| Sample | Group | Batch |
|--------|-------|-------|
| Sample_1 | Parental | 1 |
| Sample_2 | Parental | 1 |
| Sample_3 | Resistant | 1 |
| Sample_4 | Resistant | 1 |

### 2. 编写配置文件

复制示例配置到你项目的 `config/` 目录：

```r
file.copy(
  system.file("extdata", "example_data", "project_config.yml", package = "BioMOA"),
  "config/project_config.yml"
)
```

根据实际数据修改配置中的路径、分组名和参数。

### 3. 一键运行完整流程

```r
library(BioMOA)

# 运行全流程
results <- run_bioMOA_pipeline("config/project_config.yml")
```

### 4. AI 机制解读（可选）

```r
# 设置 API Key
Sys.setenv(DEEPSEEK_API_KEY = "sk-xxxxxxxxxx")

# 提交给 AI 模型进行机制探索
run_ai_interpretation(provider = "deepseek")
```

支持的 AI 提供商：`deepseek` / `openai` / `claude`

### 5. 生成机制图和报告

```r
config <- load_config("config/project_config.yml")

# 生成机制示意图
generate_mechanism_diagram(config)

# 渲染最终 PDF 报告
render_moa_report(config)
```

## 配置文件说明

```yaml
project:
  project_id: "EGFR_TKI_resistance_MOA"  # 项目标识
  title: "EGFR-TKI 获得性耐药机制"         # 项目标题
  disease: "EGFR-mutant NSCLC"            # 疾病/背景
  phenotype: "EGFR-TKI resistance"        # 表型
  species: "Homo sapiens"                 # 物种

input:
  expression_file: "data/raw/expression_matrix.csv"
  sample_info_file: "data/raw/sample_info.csv"
  expression_type: "count"      # count / tpm / fpkm / protein_intensity
  gene_id_type: "SYMBOL"        # SYMBOL / ENSEMBL / ENTREZID

design:
  group_col: "Group"
  control_group: "Parental"     # 对照组名称
  case_group: "Resistant"       # 实验组名称
  batch_cols: [""]              # 批次校正列（可选）

deg:
  padj_cutoff: 0.05             # 显著性阈值
  logfc_cutoff: 1               # 倍数变化阈值

enrichment:
  min_gene_set_size: 10
  max_gene_set_size: 500

core_gene:
  top_n: 30                     # 核心基因数量

report:
  output_format: "pdf"          # 报告输出格式
```

## 输出文件结构

```
results/
├── qc/
│   ├── PCA_samples.pdf                   # PCA 样本聚类图
│   └── sample_correlation_heatmap.pdf    # 样本相关性热图
├── DEG/
│   └── DEG_results.csv                   # 差异表达结果
├── enrichment/
│   ├── go_kegg_up_results.csv            # 上调通路
│   ├── go_kegg_down_results.csv          # 下调通路
│   ├── gsea_c2_c5_hall_kegg_results.csv  # GSEA 结果
│   ├── Hallmark_GSEA_all.csv             # Hallmark GSEA
│   └── enrichment_summary_for_AI.csv     # AI 输入摘要
├── core_genes/
│   ├── core_gene_prioritization_all.csv  # 全部基因评分
│   └── top_core_genes.csv                # 核心基因
├── ai_interpretation/
│   ├── AI_mechanism_exploration_prompt.txt   # AI 提示词
│   ├── AI_mechanism_response.txt             # AI 原始回复
│   ├── AI_mechanism_response.json            # AI 结构化输出
│   └── AI_call_metadata.txt                  # API 调用元数据
├── figures/
│   ├── volcano_DEG.pdf                   # 火山图
│   ├── top50_DEG_heatmap.pdf             # DEG 热图
│   ├── GO_BP_up_dotplot.pdf              # GO 气泡图
│   ├── Hallmark_GSEA_top_barplot.pdf     # GSEA 柱状图
│   ├── core_gene_heatmap.pdf             # 核心基因热图
│   ├── mechanism_diagram.html            # 机制图 (交互式)
│   └── mechanism_diagram.png             # 机制图 (静态)
└── report/
    └── <project_id>_MOA_report.pdf       # 最终报告
```

## 分步运行

如果不想运行全流程，也可以单独调用每个模块：

```r
config <- load_config("config/project_config.yml")

# 步骤 1: 数据加载
data <- load_and_validate_data(config)

# 步骤 2: QC
run_qc(data$expr, data$sample_info, config$design$group_col, config$input$expression_type)

# 步骤 3: 差异分析
deg <- run_deg_analysis(data$expr, data$sample_info, config)

# 步骤 4: 富集分析
enrich <- run_enrichment_analysis(deg$res_df, config)

# 步骤 5: 核心基因
core <- run_core_gene_prioritization(deg$res_df, enrich$enrich_summary,
                                      deg$norm_expr, data$sample_info, config)

# 步骤 6: AI 提示词生成
prompt <- generate_ai_prompt(config, deg$res_df, enrich$enrich_summary, core$top_core)

# 步骤 7: 提交 AI + 生成报告
run_ai_interpretation(provider = "deepseek")
generate_mechanism_diagram(config)
render_moa_report(config)
```

## 常见问题

### 安装时编译报错 (OOM / killed)

安装 Bioconductor 依赖时 C 编译器 (`cc1`) 被系统杀掉，通常是内存不足。见上方 [内存不足注意事项](#内存不足注意事项)。

### "Offline pathway databases not found"

运行 `run_bioMOA_pipeline()` 时如果出现此错误，说明包未正确安装（`inst/extdata/` 中的 `.rds` 文件未随包载入）。解决：重新安装 BioMOA 包。

### API 调用失败

- 确认环境变量已设置：`Sys.getenv("DEEPSEEK_API_KEY")`
- 确认 API key 有效且有余额
- DeepSeek API 的 base URL 为 `https://api.deepseek.com`，如果是代理请通过 `DEEPSEEK_BASE_URL` 指定

### 样品名不匹配

确保 `expression_matrix.csv` 的列名和 `sample_info.csv` 的 `Sample` 列完全一致（区分大小写）。

## 依赖

| 功能 | R 包 |
|------|------|
| 差异分析 | DESeq2, limma |
| 富集分析 | clusterProfiler, org.Hs.eg.db, msigdbr, fgsea |
| 可视化 | ggplot2, pheatmap, RColorBrewer, ggrepel, DiagrammeR |
| 数据处理 | tidyverse, data.table |
| 报告 | rmarkdown, knitr |
| AI 接口 | httr, jsonlite |
| 配置 | yaml |

## 许可证

MIT
