# ============================================================
# BioMOA | R/bioMOA.R
# Main package entry point
# ============================================================

#' Create results directory structure
#'
#' Creates the standard results directory hierarchy used by the BioMOA pipeline.
#'
#' @export
#' @examples
#' setup_results_dirs()
setup_results_dirs <- function() {
  dirs <- c(
    "results/qc",
    "results/DEG",
    "results/enrichment",
    "results/core_genes",
    "results/ai_interpretation",
    "results/figures",
    "results/report",
    "data/processed"
  )
  for (d in dirs) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }
  cat("Results directory structure created.\n")
  cat("  ", paste(dirs, collapse = "\n  "), "\n")
}

#' Load and validate input data
#'
#' Loads the expression matrix and sample info from config-specified paths,
#' validates sample alignment, and returns the matched data.
#'
#' @param config A config list from \code{\link{load_config}}.
#' @return A list with components: \code{expr} (expression matrix),
#'   \code{sample_info} (sample metadata), \code{common_samples} (matched samples).
#' @export
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' data <- load_and_validate_data(config)
#' }
load_and_validate_data <- function(config) {

  cat("\n========================================\n")
  cat("BioMOA | Loading and Validating Data\n")
  cat("========================================\n\n")

  expr <- load_expression_matrix(
    file_path = config$input$expression_file,
    gene_id_type = config$input$gene_id_type
  )

  sample_info <- load_sample_info(
    file_path = config$input$sample_info_file,
    sample_col = config$design$sample_col
  )

  common_samples <- validate_samples(expr, sample_info)

  expr <- expr[, common_samples, drop = FALSE]
  sample_info <- sample_info[common_samples, , drop = FALSE]

  expr <- as.matrix(expr)
  if (!is.numeric(expr)) {
    stop("Expression matrix must be numeric. Please check the input file.")
  }

  group_col <- config$design$group_col
  if (!group_col %in% colnames(sample_info)) {
    stop(sprintf("Group column '%s' not found in sample_info.", group_col))
  }

  for (bc in config$design$batch_cols) {
    if (bc %in% colnames(sample_info)) {
      sample_info[[bc]] <- as.factor(sample_info[[bc]])
    }
  }

  save_processed(expr, "expression_matrix.rds")
  save_processed(sample_info, "sample_info.rds")
  write_csv_result(sample_info, "data/processed/sample_info_checked.csv")

  cat("\n---- Data loading summary ----\n")
  cat("Expression matrix:", nrow(expr), "genes x", ncol(expr), "samples\n")
  cat("Sample info:", nrow(sample_info), "samples\n")
  cat("Group counts:\n")
  print(table(sample_info[[group_col]]))

  return(invisible(list(
    expr            = expr,
    sample_info     = sample_info,
    common_samples  = common_samples
  )))
}

#' Run complete BioMOA pipeline
#'
#' Runs the full mechanism-of-action discovery pipeline: data loading,
#' quality control (PCA + sample correlation), differential expression,
#' multi-database enrichment, core gene prioritization, and AI prompt generation.
#'
#' @param config_path Path to the project configuration YAML file.
#'   Default "config/project_config.yml".
#' @param use_offline_enrichment If TRUE, uses pre-computed pathway databases
#'   shipped with the package. Default TRUE.
#' @param skip_ai If TRUE, skips AI prompt generation. Default FALSE.
#' @return Invisibly returns a list of all pipeline results.
#' @export
#' @examples
#' \dontrun{
#' # Run from a project directory with config/project_config.yml
#' results <- run_bioMOA_pipeline()
#'
#' # Run with custom config path
#' results <- run_bioMOA_pipeline("my_config.yml")
#' }
run_bioMOA_pipeline <- function(config_path = "config/project_config.yml",
                                 use_offline_enrichment = TRUE,
                                 skip_ai = FALSE) {

  start_time <- Sys.time()

  cat("\n")
  cat("========================================================\n")
  cat("  BioMOA Pipeline v1.0.1\n")
  cat("  Mechanism of Action Discovery from Omics Data\n")
  cat("========================================================\n\n")

  # Setup
  setup_results_dirs()

  # Step 1: Load config
  cat("\n[1/7] Loading configuration...\n")
  config <- load_config(config_path)

  # Step 2: Load and validate data
  cat("\n[2/7] Loading and validating data...\n")
  data <- load_and_validate_data(config)
  expr        <- data$expr
  sample_info <- data$sample_info

  # Step 3: QC and PCA
  cat("\n[3/7] Quality control and PCA...\n")
  pca_res <- run_qc(expr, sample_info, config$design$group_col,
                     config$input$expression_type)

  # Step 4: Differential expression
  cat("\n[4/7] Differential expression analysis...\n")
  deg_res <- run_deg_analysis(expr, sample_info, config)
  res_df    <- deg_res$res_df
  norm_expr <- deg_res$norm_expr

  # Step 5: Enrichment analysis
  cat("\n[5/7] Multi-database enrichment analysis...\n")
  enrich_res <- run_enrichment_analysis(res_df, config,
                                         use_offline = use_offline_enrichment)
  enrich_summary <- enrich_res$enrich_summary

  # Step 6: Core gene prioritization
  cat("\n[6/7] Core gene prioritization...\n")
  core_res <- run_core_gene_prioritization(
    res_df, enrich_summary, norm_expr, sample_info, config
  )
  top_core <- core_res$top_core

  # Step 7: AI prompt generation (optional)
  if (!skip_ai) {
    cat("\n[7/7] AI mechanism exploration prompt...\n")
    prompt <- generate_ai_prompt(config, res_df, enrich_summary, top_core)
  } else {
    cat("\n[7/7] AI prompt generation skipped (skip_ai = TRUE).\n")
    prompt <- NULL
  }

  # Done
  elapsed <- difftime(Sys.time(), start_time, units = "secs")

  cat("\n")
  cat("========================================================\n")
  cat("  BioMOA pipeline complete!\n")
  cat("  Elapsed time:", round(elapsed, 1), "seconds\n")
  cat("========================================================\n\n")

  cat("Next steps:\n")
  cat("  1. Review AI prompt:\n")
  cat("     results/ai_interpretation/AI_mechanism_exploration_prompt.txt\n\n")
  cat("  2. Submit to AI model:\n")
  cat("     BioMOA::run_ai_interpretation(provider = \"deepseek\")\n\n")
  cat("  3. Generate mechanism diagram:\n")
  cat("     BioMOA::generate_mechanism_diagram(config)\n\n")
  cat("  4. Render final report:\n")
  cat("     BioMOA::render_moa_report(config)\n\n")
  cat("========================================================\n")

  results <- list(
    config         = config,
    expr           = expr,
    sample_info    = sample_info,
    pca_res        = pca_res,
    res_df         = res_df,
    norm_expr      = norm_expr,
    enrich_summary = enrich_summary,
    top_core       = top_core,
    prompt         = prompt,
    elapsed        = elapsed
  )

  return(invisible(results))
}

#' @keywords internal
"_PACKAGE"
