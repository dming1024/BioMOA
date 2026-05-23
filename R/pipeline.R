# ============================================================
# BioMOA | R/pipeline.R
# Main pipeline orchestration and QC functions
# ============================================================

#' Run PCA on expression data
#'
#' Performs PCA on variance-filtered expression data and generates a PCA
#' scatter plot colored by group.
#'
#' @param expr Expression matrix (genes x samples).
#' @param sample_info Sample metadata data frame.
#' @param group_col Name of the group column for coloring.
#' @param expr_type Expression data type ("count" triggers log2(x+1) transform).
#' @param output_dir Directory for saving the PCA plot. Default "results/qc".
#' @return Invisibly returns a list with the prcomp object, PCA data frame,
#'   and the ggplot object.
#' @export
#' @importFrom stats prcomp quantile var
#' @importFrom ggplot2 ggplot aes geom_point stat_ellipse theme_classic labs ggsave
#' @importFrom dplyr left_join
#' @examples
#' \dontrun{
#' run_pca(expr, sample_info, "Group", "count")
#' }
run_pca <- function(expr, sample_info, group_col,
                    expr_type = "count", output_dir = "results/qc") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  if (expr_type == "count") {
    expr_qc <- log2(expr + 1)
    cat("PCA: applied log2(x+1) transformation for count data.\n")
  } else {
    expr_qc <- as.matrix(expr)
  }

  gene_var <- apply(expr_qc, 1, stats::var, na.rm = TRUE)
  var_cutoff <- stats::quantile(gene_var, 0.25, na.rm = TRUE)
  expr_qc <- expr_qc[gene_var > var_cutoff, ]

  cat(sprintf("Genes retained after variance filter: %d / %d\n",
              nrow(expr_qc), length(gene_var)))

  pca <- stats::prcomp(t(expr_qc), scale. = TRUE)

  pca_df <- as.data.frame(pca$x[, 1:2])
  pca_df$Sample <- rownames(pca_df)
  pca_df <- dplyr::left_join(pca_df, sample_info, by = "Sample")

  percent_var <- round(100 * summary(pca)$importance[2, 1:2], 1)

  p_pca <- ggplot2::ggplot(
    pca_df,
    ggplot2::aes(x = PC1, y = PC2, color = .data[[group_col]])
  ) +
    ggplot2::geom_point(size = 4, alpha = 0.9) +
    ggplot2::stat_ellipse(ggplot2::aes(group = .data[[group_col]]), level = 0.95,
                 linetype = "dashed", linewidth = 0.5) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::labs(
      title  = "PCA of samples",
      x      = paste0("PC1: ", percent_var[1], "%"),
      y      = paste0("PC2: ", percent_var[2], "%"),
      color  = group_col
    )

  pdf_file <- file.path(output_dir, "PCA_samples.pdf")
  ggplot2::ggsave(pdf_file, p_pca, width = 6, height = 5)
  cat("Saved:", pdf_file, "\n")

  return(invisible(list(
    pca     = pca,
    pca_df  = pca_df,
    plot    = p_pca,
    expr_qc = expr_qc
  )))
}

#' Generate sample correlation heatmap
#'
#' Creates a Pearson correlation heatmap of samples annotated by group.
#'
#' @param expr_qc Variance-filtered expression matrix (genes x samples).
#' @param sample_info Sample metadata data frame.
#' @param group_col Name of the group column for annotation.
#' @param output_dir Directory for saving the heatmap. Default "results/qc".
#' @return Invisibly returns the correlation matrix.
#' @export
#' @importFrom stats cor
#' @importFrom pheatmap pheatmap
#' @examples
#' \dontrun{
#' run_sample_correlation(expr_qc, sample_info, "Group")
#' }
run_sample_correlation <- function(expr_qc, sample_info, group_col,
                                    output_dir = "results/qc") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  sample_cor <- stats::cor(expr_qc, method = "pearson")
  annotation_col <- sample_info[, group_col, drop = FALSE]

  pdf_file <- file.path(output_dir, "sample_correlation_heatmap.pdf")
  grDevices::pdf(pdf_file, width = 7, height = 6)

  pheatmap::pheatmap(
    sample_cor,
    annotation_col  = annotation_col,
    annotation_row  = annotation_col,
    display_numbers = TRUE,
    number_format   = "%.2f",
    fontsize_number = 7,
    border_color    = NA,
    main            = "Sample correlation (Pearson)"
  )

  grDevices::dev.off()
  cat("Saved:", pdf_file, "\n")

  return(invisible(sample_cor))
}

#' Run QC: PCA and sample correlation
#'
#' Convenience function that runs PCA and sample correlation heatmap
#' for quality control of expression data.
#'
#' @param expr Expression matrix (genes x samples).
#' @param sample_info Sample metadata data frame.
#' @param group_col Name of the group column.
#' @param expr_type Expression data type ("count" triggers log2 transform).
#' @param output_dir Directory for QC outputs. Default "results/qc".
#' @return Invisibly returns the PCA result list.
#' @export
#' @examples
#' \dontrun{
#' run_qc(expr, sample_info, "Group", "count")
#' }
run_qc <- function(expr, sample_info, group_col, expr_type = "count",
                   output_dir = "results/qc") {

  cat("\n========================================\n")
  cat("BioMOA | Quality Control\n")
  cat("========================================\n\n")

  pca_res <- run_pca(expr, sample_info, group_col, expr_type, output_dir)
  run_sample_correlation(pca_res$expr_qc, sample_info, group_col, output_dir)

  return(invisible(pca_res))
}

#' Run differential expression analysis
#'
#' Automatically selects DESeq2 (for count data) or limma (for other data types)
#' and returns annotated DEG results with visualizations.
#'
#' @param expr Expression matrix (genes x samples).
#' @param sample_info Sample metadata data frame.
#' @param config A config list from \code{\link{load_config}}.
#' @param output_dir Directory for DEG outputs. Default "results/DEG".
#' @param figure_dir Directory for figures. Default "results/figures".
#' @return Invisibly returns a list with res_df, norm_expr, and the DEG result object.
#' @export
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' deg <- run_deg_analysis(expr, sample_info, config)
#' }
run_deg_analysis <- function(expr, sample_info, config,
                              output_dir = "results/DEG",
                              figure_dir = "results/figures") {

  cat("\n========================================\n")
  cat("BioMOA | Differential Expression\n")
  cat("========================================\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  expr_type      <- config$input$expression_type
  group_col      <- config$design$group_col
  case_group     <- config$design$case_group
  control_group  <- config$design$control_group
  padj_cutoff    <- config$deg$padj_cutoff
  logfc_cutoff   <- config$deg$logfc_cutoff

  design_formula <- build_design_formula(config)

  cat("\nRunning differential expression analysis...\n")
  cat("  Method:", ifelse(expr_type == "count", "DESeq2", "limma"), "\n")
  cat("  Comparison:", case_group, "vs", control_group, "\n")

  if (expr_type == "count") {
    deg_result <- run_deseq2(
      expr, sample_info, design_formula,
      case_group, control_group, group_col
    )
  } else {
    deg_result <- run_limma(
      expr, sample_info, design_formula,
      case_group, control_group, group_col
    )
  }

  res_df    <- deg_result$res_df
  norm_expr <- deg_result$norm_expr

  res_df <- annotate_direction(res_df, padj_cutoff, logfc_cutoff,
                                case_group, control_group)

  write_csv_result(res_df, file.path(output_dir, "DEG_results.csv"))
  save_processed(norm_expr, "normalized_expression_for_plot.rds")

  p_volcano <- plot_volcano(res_df, padj_cutoff, logfc_cutoff,
                             case_group, control_group)
  ggplot2::ggsave(file.path(figure_dir, "volcano_DEG.pdf"), p_volcano,
                  width = 7, height = 6)
  cat("Saved: results/figures/volcano_DEG.pdf\n")

  grDevices::pdf(file.path(figure_dir, "top50_DEG_heatmap.pdf"), width = 8, height = 8)
  plot_deg_heatmap(norm_expr, res_df, sample_info, group_col, n_genes = 50)
  grDevices::dev.off()
  cat("Saved: results/figures/top50_DEG_heatmap.pdf\n")

  cat("\n---- DEG Summary ----\n")
  cat("Total genes tested:", nrow(res_df), "\n")
  print(table(res_df$direction))

  return(invisible(list(res_df = res_df, norm_expr = norm_expr, deg_result = deg_result)))
}

#' Run enrichment analysis
#'
#' Performs multi-database enrichment analysis including GO BP, KEGG
#' (over-representation), and Hallmark GSEA (preranked). Supports both
#' online (msigdbr) and offline (pre-computed RDS databases) modes.
#'
#' @param res_df DEG results data frame from \code{\link{run_deg_analysis}}.
#' @param config A config list from \code{\link{load_config}}.
#' @param use_offline If TRUE, uses pre-computed pathway RDS databases
#'   shipped with the package. Default TRUE.
#' @param output_dir Directory for enrichment outputs. Default "results/enrichment".
#' @param figure_dir Directory for figures. Default "results/figures".
#' @return Invisibly returns a list of enrichment results.
#' @export
#' @importFrom clusterProfiler enrichGO enricher GSEA
#' @importFrom data.table rbindlist
#' @importFrom dplyr %>% filter pull arrange select mutate distinct row_number
#' @importFrom stats setNames
#' @examples
#' \dontrun{
#' enrich <- run_enrichment_analysis(res_df, config)
#' }
run_enrichment_analysis <- function(res_df, config,
                                     use_offline = TRUE,
                                     output_dir = "results/enrichment",
                                     figure_dir = "results/figures") {

  cat("\n========================================\n")
  cat("BioMOA | Enrichment Analysis\n")
  cat("========================================\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  case_group    <- config$design$case_group
  control_group <- config$design$control_group

  if (use_offline) {
    # Load pre-computed pathway databases
    c2_file       <- system.file("extdata", "c2.rds", package = "BioMOA")
    c5_file       <- system.file("extdata", "c5.rds", package = "BioMOA")
    hallmark_file <- system.file("extdata", "hallmark.rds", package = "BioMOA")
    pw2gene_file  <- system.file("extdata", "pathway2gene.rds", package = "BioMOA")
    pw2name_file  <- system.file("extdata", "pathway2name.rds", package = "BioMOA")
    pw2gene_sym_file <- system.file("extdata", "pathway2gene_symbol.rds", package = "BioMOA")
    go_df_file    <- system.file("extdata", "go_df.rds", package = "BioMOA")

    if (c2_file == "") {
      stop("Offline pathway databases not found in package. ",
           "Set use_offline = FALSE or reinstall BioMOA.")
    }

    c2       <- readRDS(c2_file)
    c5       <- readRDS(c5_file)
    hallmark <- readRDS(hallmark_file)
    pathway2gene <- readRDS(pw2gene_file)
    pathway2name <- readRDS(pw2name_file)
    pathway2gene_symbol <- readRDS(pw2gene_sym_file)
    go_df    <- readRDS(go_df_file)
  }

  # Over-representation analysis (GO BP/CC/MF + KEGG)
  cat("\n--- Over-representation analysis ---\n")

  go_up_list <- lapply(
    c('BP', 'CC', 'MF', 'KEGG'),
    FUN = function(term) {
      if (term != 'KEGG') {
        ego <- clusterProfiler::enrichGO(
          gene = res_df %>% dplyr::filter(log2FoldChange > 0) %>% dplyr::pull(gene),
          OrgDb = 'org.Hs.eg.db',
          keyType = 'SYMBOL',
          ont = term,
          pvalueCutoff = 1
        )
        saveRDS(object = ego, file = file.path(output_dir, paste0(term, '_ego_up.rds')))
      } else {
        ego <- clusterProfiler::enricher(
          gene = res_df %>% dplyr::filter(log2FoldChange > 0) %>% dplyr::pull(gene),
          TERM2GENE = if (use_offline) pathway2gene_symbol else NULL,
          TERM2NAME = if (use_offline) pathway2name else NULL
        )
        saveRDS(object = ego, file = file.path(output_dir, paste0(term, '_ego_up.rds')))
      }
      return(ego@result %>% dplyr::mutate(term_type = term))
    }
  )
  data.table::rbindlist(go_up_list) %>%
    as.data.frame() %>%
    write.csv(file.path(output_dir, 'go_kegg_up_results.csv'))

  go_down_list <- lapply(
    c('BP', 'CC', 'MF', 'KEGG'),
    FUN = function(term) {
      if (term != 'KEGG') {
        ego <- clusterProfiler::enrichGO(
          gene = res_df %>% dplyr::filter(log2FoldChange < 0) %>% dplyr::pull(gene),
          OrgDb = 'org.Hs.eg.db',
          keyType = 'SYMBOL',
          ont = term,
          pvalueCutoff = 1
        )
        saveRDS(object = ego, file = file.path(output_dir, paste0(term, '_ego_down.rds')))
      } else {
        ego <- clusterProfiler::enricher(
          gene = res_df %>% dplyr::filter(log2FoldChange < 0) %>% dplyr::pull(gene),
          TERM2GENE = if (use_offline) pathway2gene_symbol else NULL,
          TERM2NAME = if (use_offline) pathway2name else NULL
        )
        saveRDS(object = ego, file = file.path(output_dir, paste0(term, '_ego_down.rds')))
      }
      return(ego@result %>% dplyr::mutate(term_type = term))
    }
  )
  data.table::rbindlist(go_down_list) %>%
    as.data.frame() %>%
    write.csv(file.path(output_dir, 'go_kegg_down_results.csv'))

  # GSEA (preranked)
  cat("\n--- GSEA analysis ---\n")

  deg_genes <- res_df %>%
    dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
    dplyr::distinct(gene, .keep_all = TRUE) %>%
    dplyr::pull(log2FoldChange)
  names(deg_genes) <- res_df %>%
    dplyr::arrange(dplyr::desc(log2FoldChange)) %>%
    dplyr::distinct(gene, .keep_all = TRUE) %>%
    dplyr::pull(gene)

  if (use_offline) {
    gsea_list <- lapply(
      c('c2', 'c5', 'hallmark', 'KEGG'),
      FUN = function(term) {
        if (term != 'KEGG') {
          gsea <- clusterProfiler::GSEA(
            geneList = deg_genes,
            TERM2GENE = switch(EXPR = term,
              c2       = c2 %>% dplyr::select(c(gs_name, gene_symbol)),
              c5       = c5 %>% dplyr::select(c(gs_name, gene_symbol)),
              hallmark = hallmark %>% dplyr::select(c(gs_name, gene_symbol))
            ),
            maxGSSize = 1001,
            minGSSize = 2,
            pvalueCutoff = 1
          )
          saveRDS(object = gsea, file = file.path(output_dir, paste0(term, '_gsea_c2c5hallmark.rds')))
        } else {
          gsea <- clusterProfiler::GSEA(
            geneList = deg_genes,
            TERM2GENE = pathway2gene_symbol,
            TERM2NAME = pathway2name,
            maxGSSize = 1001,
            minGSSize = 2,
            pvalueCutoff = 1
          )
          saveRDS(object = gsea, file = file.path(output_dir, paste0(term, '_gsea_kegg.rds')))
        }
        return(gsea@result %>% dplyr::mutate(Id = dplyr::row_number(), term_type = term))
      }
    )
  } else {
    gsea_list <- lapply(
      c('c2', 'c5', 'hallmark', 'KEGG'),
      FUN = function(term) {
        if (term != 'KEGG') {
          gsea <- clusterProfiler::GSEA(
            geneList = deg_genes,
            TERM2GENE = switch(EXPR = term,
              c2       = msigdbr::msigdbr(species = "Homo sapiens", category = "C2") %>%
                dplyr::select(gs_name, gene_symbol),
              c5       = msigdbr::msigdbr(species = "Homo sapiens", category = "C5") %>%
                dplyr::select(gs_name, gene_symbol),
              hallmark = msigdbr::msigdbr(species = "Homo sapiens", category = "H") %>%
                dplyr::select(gs_name, gene_symbol)
            ),
            maxGSSize = 1001,
            minGSSize = 2,
            pvalueCutoff = 1
          )
        } else {
          gsea <- clusterProfiler::GSEA(
            geneList = deg_genes,
            organism = "hsa",
            keyType = "SYMBOL",
            ont = term,
            maxGSSize = 1001,
            minGSSize = 2,
            pvalueCutoff = 1
          )
        }
        return(gsea@result %>% dplyr::mutate(Id = dplyr::row_number(), term_type = term))
      }
    )
  }

  data.table::rbindlist(gsea_list) %>%
    as.data.frame() %>%
    write.csv(file.path(output_dir, 'gsea_c2_c5_hall_kegg_results.csv'))

  # Hallmark GSEA (fgsea)
  cat("\n--- Hallmark GSEA (fgsea) ---\n")

  rank_df <- res_df %>%
    dplyr::filter(!is.na(stat)) %>%
    dplyr::select(gene, stat) %>%
    dplyr::distinct(gene, .keep_all = TRUE)

  fgsea_df <- run_hallmark_gsea(
    rank_df,
    species  = config$project$species,
    min_size = config$enrichment$min_gene_set_size,
    max_size = config$enrichment$max_gene_set_size
  )

  write_csv_result(
    fgsea_df %>% dplyr::mutate(leadingEdge = sapply(leadingEdge, paste, collapse = "/")),
    file.path(output_dir, "Hallmark_GSEA_all.csv")
  )

  # Build enrichment summary
  cat("\n--- Building enrichment summary ---\n")

  enrich_summary <- build_enrichment_summary(
    case_group       = case_group,
    control_group    = control_group,
    go_kegg_up_file   = file.path(output_dir, "go_kegg_up_results.csv"),
    go_kegg_down_file = file.path(output_dir, "go_kegg_down_results.csv"),
    n_terms          = 10
  )

  write_csv_result(enrich_summary,
                   file.path(output_dir, "enrichment_summary_for_AI.csv"))

  # Figures
  cat("\n--- Generating enrichment figures ---\n")

  ego_up <- readRDS(file.path(output_dir, 'BP_ego_up.rds'))
  if (!is.null(ego_up) && nrow(as.data.frame(ego_up)) > 0) {
    p_go_up <- clusterProfiler::dotplot(ego_up, showCategory = 15) +
      ggplot2::ggtitle(paste0("GO BP up in ", case_group))
    ggplot2::ggsave(file.path(figure_dir, "GO_BP_up_dotplot.pdf"), p_go_up, width = 8, height = 6)
    cat("Saved: results/figures/GO_BP_up_dotplot.pdf\n")
  }

  ego_down <- readRDS(file.path(output_dir, 'BP_ego_down.rds'))
  if (!is.null(ego_down) && nrow(as.data.frame(ego_down)) > 0) {
    p_go_down <- clusterProfiler::dotplot(ego_down, showCategory = 15) +
      ggplot2::ggtitle(paste0("GO BP up in ", control_group))
    ggplot2::ggsave(file.path(figure_dir, "GO_BP_down_dotplot.pdf"), p_go_down, width = 8, height = 6)
    cat("Saved: results/figures/GO_BP_down_dotplot.pdf\n")
  }

  p_hallmark <- plot_hallmark_barplot(fgsea_df, case_group)
  if (!is.null(p_hallmark)) {
    ggplot2::ggsave(file.path(figure_dir, "Hallmark_GSEA_top_barplot.pdf"),
                    p_hallmark, width = 8, height = 6)
    cat("Saved: results/figures/Hallmark_GSEA_top_barplot.pdf\n")
  }

  return(invisible(list(
    go_up_list     = go_up_list,
    go_down_list   = go_down_list,
    gsea_list      = gsea_list,
    fgsea_df       = fgsea_df,
    enrich_summary = enrich_summary
  ))))
}

#' Run core gene prioritization
#'
#' Computes multi-factorial core gene scores based on statistical significance,
#' fold-change magnitude, and pathway membership count, then generates a heatmap
#' of top core genes.
#'
#' @param res_df DEG results data frame.
#' @param enrich_summary Enrichment summary data frame.
#' @param norm_expr Normalized expression matrix.
#' @param sample_info Sample metadata data frame.
#' @param config A config list from \code{\link{load_config}}.
#' @param output_dir Directory for outputs. Default "results/core_genes".
#' @param figure_dir Directory for figures. Default "results/figures".
#' @return Invisibly returns a list with the full candidate data frame and
#'   the top core genes data frame.
#' @export
#' @importFrom dplyr %>% filter mutate left_join arrange select slice_head group_by summarise
#'   ungroup rowwise pull rename
#' @importFrom tidyr replace_na unnest
#' @importFrom pheatmap pheatmap
#' @importFrom RColorBrewer brewer.pal
#' @importFrom grDevices colorRampPalette
#' @examples
#' \dontrun{
#' core <- run_core_gene_prioritization(res_df, enrich_summary,
#'   norm_expr, sample_info, config)
#' }
run_core_gene_prioritization <- function(res_df, enrich_summary, norm_expr,
                                          sample_info, config,
                                          output_dir = "results/core_genes",
                                          figure_dir = "results/figures") {

  cat("\n========================================\n")
  cat("BioMOA | Core Gene Prioritization\n")
  cat("========================================\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

  case_group <- config$design$case_group
  group_col  <- config$design$group_col

  extract_pathway_genes <- function(gene_string) {
    if (is.na(gene_string) || gene_string == "") return(character(0))
    unique(unlist(strsplit(gene_string, "/|;|,")))
  }

  cat("Extracting genes from enrichment pathway membership...\n")

  if (nrow(enrich_summary) > 0 && "geneID" %in% colnames(enrich_summary)) {
    pathway_gene_df <- enrich_summary %>%
      dplyr::filter(!is.na(geneID), geneID != "") %>%
      dplyr::rowwise() %>%
      dplyr::mutate(gene_list = list(extract_pathway_genes(geneID))) %>%
      tidyr::unnest(gene_list) %>%
      dplyr::ungroup() %>%
      dplyr::rename(gene = gene_list) %>%
      dplyr::group_by(gene) %>%
      dplyr::summarise(
        n_enriched_terms = dplyr::n(),
        involved_terms  = paste(unique(Description), collapse = "; "),
        involved_sources = paste(unique(source), collapse = "; "),
        .groups = "drop"
      )

    cat(sprintf("Genes found in enrichment terms: %d\n", nrow(pathway_gene_df)))
  } else {
    warning("No enrichment data available. Core gene scoring will rely on DEG stats only.")
    pathway_gene_df <- data.frame(
      gene = character(0),
      n_enriched_terms = integer(0),
      involved_terms = character(0),
      involved_sources = character(0)
    )
  }

  cat("\nComputing core gene scores...\n")
  cat("  Score = -log10(padj) + |log2FC| + log2(n_enriched_terms + 1) * 3\n")

  candidate_df <- res_df %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::mutate(
      sig_score = -log10(padj + 1e-300),
      fc_score  = abs(log2FoldChange)
    ) %>%
    dplyr::left_join(pathway_gene_df, by = "gene") %>%
    dplyr::mutate(
      n_enriched_terms = tidyr::replace_na(n_enriched_terms, 0),
      involved_terms   = tidyr::replace_na(involved_terms, ""),
      involved_sources = tidyr::replace_na(involved_sources, ""),
      core_score = sig_score + fc_score + log2(n_enriched_terms + 1) * 3
    ) %>%
    dplyr::arrange(dplyr::desc(core_score))

  write_csv_result(candidate_df, file.path(output_dir, "core_gene_prioritization_all.csv"))

  top_core <- candidate_df %>%
    dplyr::filter(padj < config$deg$padj_cutoff) %>%
    dplyr::arrange(dplyr::desc(core_score)) %>%
    dplyr::slice_head(n = config$core_gene$top_n)

  write_csv_result(top_core, file.path(output_dir, "top_core_genes.csv"))

  # Core gene heatmap
  cat("\nGenerating core gene heatmap...\n")

  top_genes <- intersect(top_core$gene, rownames(norm_expr))

  if (length(top_genes) >= 2) {
    heat_mat   <- norm_expr[top_genes, , drop = FALSE]
    heat_mat_z <- t(scale(t(heat_mat)))

    annotation_col <- sample_info[, group_col, drop = FALSE]

    grDevices::pdf(file.path(figure_dir, "core_gene_heatmap.pdf"), width = 8, height = 7)

    pheatmap::pheatmap(
      heat_mat_z,
      annotation_col = annotation_col,
      cluster_rows   = TRUE,
      cluster_cols   = TRUE,
      show_rownames  = TRUE,
      fontsize_row   = 7,
      border_color   = NA,
      color          = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
      main           = "Prioritized core genes"
    )

    grDevices::dev.off()
    cat("Saved: results/figures/core_gene_heatmap.pdf\n")
  } else {
    warning("Too few core genes available for heatmap (need >= 2).")
  }

  cat("\n---- Core Gene Summary ----\n")
  cat("Top core genes:\n")
  print(head(top_core %>% dplyr::select(gene, log2FoldChange, padj, n_enriched_terms, core_score), 10))

  return(invisible(list(candidate_df = candidate_df, top_core = top_core)))
}

#' Generate AI mechanism exploration prompt and save structured data
#'
#' Builds the AI prompt and saves structured top gene lists for
#' downstream AI interpretation.
#'
#' @param config A config list from \code{\link{load_config}}.
#' @param res_df DEG results data frame.
#' @param enrich_summary Enrichment summary data frame.
#' @param core_genes Top core genes data frame.
#' @param output_dir Directory for outputs. Default "results/ai_interpretation".
#' @param n_top_deg Number of top DEGs per direction. Default 30.
#' @param n_top_enrich Number of top enrichment terms. Default 40.
#' @param n_top_core Number of top core genes. Default 30.
#' @return Invisibly returns the generated prompt string.
#' @export
#' @importFrom dplyr %>% filter arrange slice_head select
#' @examples
#' \dontrun{
#' prompt <- generate_ai_prompt(config, res_df, enrich_summary, core_genes)
#' }
generate_ai_prompt <- function(config, res_df, enrich_summary, core_genes,
                                output_dir = "results/ai_interpretation",
                                n_top_deg = 30, n_top_enrich = 40, n_top_core = 30) {

  cat("\n========================================\n")
  cat("BioMOA | AI Prompt Generation\n")
  cat("========================================\n\n")

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  prompt <- build_ai_exploration_prompt(
    config, res_df, enrich_summary, core_genes,
    n_top_deg, n_top_enrich, n_top_core
  )

  write_ai_prompt(prompt, file.path(output_dir, "AI_mechanism_exploration_prompt.txt"))

  top_up <- res_df %>%
    dplyr::filter(padj < config$deg$padj_cutoff, log2FoldChange > 0) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = 30) %>%
    dplyr::select(gene, log2FoldChange, padj)

  top_down <- res_df %>%
    dplyr::filter(padj < config$deg$padj_cutoff, log2FoldChange < 0) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = 30) %>%
    dplyr::select(gene, log2FoldChange, padj)

  write_csv_result(top_up,   file.path(output_dir, "top_up_genes_for_AI.csv"))
  write_csv_result(top_down, file.path(output_dir, "top_down_genes_for_AI.csv"))

  cat("\nAI prompt generated!\n")
  cat("  Prompt:", file.path(output_dir, "AI_mechanism_exploration_prompt.txt"), "\n")

  return(invisible(prompt))
}
