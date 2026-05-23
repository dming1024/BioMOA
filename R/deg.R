# ============================================================
# BioMOA | R/deg.R
# Differential expression analysis functions
# ============================================================

#' Run DESeq2 differential expression analysis
#'
#' Performs differential expression analysis for count data using DESeq2.
#' Low-count genes (fewer than 10 counts in <20% of samples) are filtered.
#'
#' @param expr Numeric matrix of raw counts: genes x samples.
#' @param sample_info Data frame of sample metadata.
#' @param design_formula Formula specifying the design (e.g., ~ Group).
#' @param case_group Name of the case/treatment group.
#' @param control_group Name of the control/reference group.
#' @param group_col Name of the column in sample_info containing group labels.
#' @return A list with components: \code{res_df} (DEG results),
#'   \code{norm_expr} (VST-normalized expression matrix), and \code{dds}
#'   (the DESeqDataSet object).
#' @export
#' @importFrom DESeq2 DESeqDataSetFromMatrix DESeq results vst
#' @importFrom dplyr %>% arrange mutate
#' @importFrom tibble rownames_to_column
#' @examples
#' \dontrun{
#' deg <- run_deseq2(expr, sample_info, ~ Group, "Resistant", "Parental", "Group")
#' head(deg$res_df)
#' }
run_deseq2 <- function(expr, sample_info, design_formula,
                        case_group, control_group, group_col) {

  keep <- rowSums(expr >= 10) >= max(2, floor(ncol(expr) * 0.2))
  expr_f <- round(expr[keep, ])

  cat(sprintf("DESeq2: %d / %d genes passed low-count filter\n",
              sum(keep), length(keep)))

  sample_info[[group_col]] <- factor(
    sample_info[[group_col]],
    levels = c(control_group, case_group)
  )

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = expr_f,
    colData  = sample_info,
    design   = design_formula
  )

  dds <- DESeq2::DESeq(dds)

  res <- DESeq2::results(
    dds,
    contrast = c(group_col, case_group, control_group)
  )

  res_df <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::arrange(padj)

  vsd <- DESeq2::vst(dds, blind = FALSE)
  norm_expr <- assay(vsd)

  return(list(
    res_df    = res_df,
    norm_expr = norm_expr,
    dds       = dds
  ))
}

#' Run limma differential expression analysis
#'
#' Performs differential expression analysis for non-count data
#' (TPM/FPKM/protein intensity) using limma.
#'
#' @param expr Numeric matrix of expression values: genes x samples.
#' @param sample_info Data frame of sample metadata.
#' @param design_formula Formula specifying the design.
#' @param case_group Name of the case/treatment group.
#' @param control_group Name of the control/reference group.
#' @param group_col Name of the column in sample_info containing group labels.
#' @return A list with components: \code{res_df} (DEG results),
#'   \code{norm_expr} (log2-transformed expression matrix), and \code{fit}
#'   (the limma fit object).
#' @export
#' @importFrom limma lmFit eBayes topTable
#' @importFrom stats model.matrix
#' @importFrom dplyr %>% rename arrange
#' @importFrom tibble rownames_to_column
#' @examples
#' \dontrun{
#' deg <- run_limma(expr, sample_info, ~ Group, "Resistant", "Parental", "Group")
#' head(deg$res_df)
#' }
run_limma <- function(expr, sample_info, design_formula,
                       case_group, control_group, group_col) {

  expr_log <- as.matrix(expr)
  if (max(expr_log, na.rm = TRUE) > 100) {
    expr_log <- log2(expr_log + 1)
    cat("Limma: applied log2(x+1) transformation\n")
  }

  sample_info[[group_col]] <- factor(
    sample_info[[group_col]],
    levels = c(control_group, case_group)
  )

  design <- stats::model.matrix(design_formula, data = sample_info)

  fit <- limma::lmFit(expr_log, design)
  fit <- limma::eBayes(fit)

  coef_name <- grep(group_col, colnames(design), value = TRUE)
  if (length(coef_name) == 0) {
    coef_name <- colnames(design)[ncol(design)]
  }
  coef_name <- coef_name[1]

  cat("Limma: testing coefficient =", coef_name, "\n")

  res_df <- limma::topTable(
    fit,
    coef      = coef_name,
    number    = Inf,
    adjust.method = "BH"
  ) %>%
    tibble::rownames_to_column("gene") %>%
    dplyr::rename(
      log2FoldChange = logFC,
      padj   = adj.P.Val,
      pvalue = P.Value,
      stat   = t
    ) %>%
    dplyr::arrange(padj)

  norm_expr <- expr_log

  return(list(
    res_df    = res_df,
    norm_expr = norm_expr,
    fit       = fit
  ))
}

#' Annotate DEG direction
#'
#' Adds a "direction" column to DEG results indicating whether each gene
#' is up-regulated in the case group, up in the control group, or not
#' significant, based on adjusted p-value and log2 fold-change cutoffs.
#'
#' @param res_df Data frame of DEG results.
#' @param padj_cutoff Adjusted p-value cutoff for significance.
#' @param logfc_cutoff Absolute log2 fold-change cutoff for significance.
#' @param case_group Name of the case group.
#' @param control_group Name of the control group.
#' @return The input data frame with an added \code{direction} column.
#' @export
#' @importFrom dplyr %>% mutate case_when
#' @examples
#' \dontrun{
#' res_df <- annotate_direction(res_df, 0.05, 1, "Resistant", "Parental")
#' }
annotate_direction <- function(res_df, padj_cutoff, logfc_cutoff,
                                case_group, control_group) {
  res_df <- res_df %>%
    dplyr::mutate(
      direction = dplyr::case_when(
        padj < padj_cutoff & log2FoldChange >= logfc_cutoff ~
          paste0("Up_in_", case_group),
        padj < padj_cutoff & log2FoldChange <= -logfc_cutoff ~
          paste0("Up_in_", control_group),
        TRUE ~ "Not_significant"
      )
    )

  n_up   <- sum(res_df$direction == paste0("Up_in_", case_group))
  n_down <- sum(res_df$direction == paste0("Up_in_", control_group))
  cat(sprintf("DEGs: %d up in %s, %d up in %s (padj < %g, |log2FC| >= %g)\n",
              n_up, case_group, n_down, control_group, padj_cutoff, logfc_cutoff))

  return(res_df)
}

#' Volcano plot for differential expression results
#'
#' Creates a volcano plot showing log2 fold-change vs -log10 adjusted p-value.
#' Significant DEGs are coloured by direction and the top genes are labelled.
#'
#' @param res_df DEG results data frame with direction annotations.
#' @param padj_cutoff Adjusted p-value cutoff used for threshold lines.
#' @param logfc_cutoff Log2 fold-change cutoff used for threshold lines.
#' @param case_group Name of the case group.
#' @param control_group Name of the control group.
#' @param n_label Number of top genes to label. Default 15.
#' @return A ggplot object.
#' @export
#' @importFrom ggplot2 ggplot aes geom_point geom_vline geom_hline theme_classic labs
#' @importFrom ggrepel geom_text_repel
#' @importFrom dplyr %>% filter mutate arrange slice_head
#' @examples
#' \dontrun{
#' p <- plot_volcano(res_df, 0.05, 1, "Resistant", "Parental")
#' print(p)
#' }
plot_volcano <- function(res_df, padj_cutoff, logfc_cutoff,
                          case_group, control_group, n_label = 15) {

  neg_log10_padj <- NULL # bind global variable
  plot_df <- res_df %>%
    dplyr::mutate(neg_log10_padj = -log10(padj + 1e-300))

  top_label <- plot_df %>%
    dplyr::filter(direction != "Not_significant") %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = n_label)

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = log2FoldChange, y = neg_log10_padj)) +
    ggplot2::geom_point(ggplot2::aes(color = direction), alpha = 0.7, size = 1.5) +
    ggplot2::geom_vline(xintercept = c(-logfc_cutoff, logfc_cutoff),
               linetype = "dashed", color = "grey50") +
    ggplot2::geom_hline(yintercept = -log10(padj_cutoff),
               linetype = "dashed", color = "grey50") +
    ggrepel::geom_text_repel(
      data = top_label,
      ggplot2::aes(label = gene),
      size = 3,
      max.overlaps = 30
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::labs(
      title = paste0("Differential expression: ", case_group, " vs ", control_group),
      x     = "log2 fold change",
      y     = "-log10 adjusted P value",
      color = "Direction"
    )

  return(p)
}

#' Heatmap of top differentially expressed genes
#'
#' Generates a heatmap of the top N DEGs (by adjusted p-value) using
#' z-score normalized expression values.
#'
#' @param norm_expr Normalized expression matrix (genes x samples).
#' @param res_df DEG results data frame.
#' @param sample_info Sample metadata data frame.
#' @param group_col Name of the group column for annotation.
#' @param n_genes Number of top DEGs to include. Default 50.
#' @return A pheatmap object, or NULL if too few genes are available.
#' @export
#' @importFrom pheatmap pheatmap
#' @importFrom RColorBrewer brewer.pal
#' @importFrom grDevices colorRampPalette
#' @importFrom stats na.omit
#' @importFrom dplyr %>% filter arrange slice_head pull
#' @examples
#' \dontrun{
#' plot_deg_heatmap(norm_expr, res_df, sample_info, "Group", n_genes = 50)
#' }
plot_deg_heatmap <- function(norm_expr, res_df, sample_info, group_col,
                              n_genes = 50) {

  top_genes <- res_df %>%
    dplyr::filter(!is.na(padj)) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = n_genes) %>%
    dplyr::pull(gene)

  top_genes <- intersect(top_genes, rownames(norm_expr))

  if (length(top_genes) == 0) {
    warning("No DEGs to plot in heatmap.")
    return(NULL)
  }

  heat_mat <- norm_expr[top_genes, , drop = FALSE]
  heat_mat_z <- t(scale(t(heat_mat)))

  annotation_col <- sample_info[, group_col, drop = FALSE]

  pheatmap::pheatmap(
    heat_mat_z,
    annotation_col  = annotation_col,
    cluster_rows    = TRUE,
    cluster_cols    = TRUE,
    show_rownames   = TRUE,
    fontsize_row    = 6,
    border_color    = NA,
    color           = grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100),
    main            = paste0("Top ", n_genes, " differentially expressed genes")
  )
}
