# ============================================================
# BioMOA | R/io.R
# Input/Output utility functions
# ============================================================

#' Load project configuration from YAML
#'
#' Reads a YAML configuration file that defines the project parameters,
#' including input files, design, DEG thresholds, enrichment settings,
#' and report format.
#'
#' @param config_path Path to the project configuration YAML file.
#' @return A list containing the parsed configuration.
#' @export
#' @importFrom yaml read_yaml
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' }
load_config <- function(config_path = "config/project_config.yml") {
  if (!file.exists(config_path)) {
    stop("Config file not found: ", config_path)
  }
  config <- yaml::read_yaml(config_path)
  cat("Config loaded:", config$project$project_id, "\n")
  return(config)
}

#' Load expression matrix from CSV
#'
#' Reads a CSV file where the first column contains gene identifiers
#' and the remaining columns contain expression values for each sample.
#'
#' @param file_path Path to the expression matrix CSV file.
#' @param gene_id_type Type of gene identifiers used. One of "SYMBOL",
#'   "ENSEMBL", or "ENTREZID".
#' @return A numeric matrix with genes as rows and samples as columns.
#' @export
#' @examples
#' \dontrun{
#' expr <- load_expression_matrix("data/raw/expression_matrix.csv")
#' }
load_expression_matrix <- function(file_path, gene_id_type = c("SYMBOL", "ENSEMBL", "ENTREZID")) {
  gene_id_type <- match.arg(gene_id_type)

  if (!file.exists(file_path)) {
    stop("Expression matrix file not found: ", file_path)
  }

  expr <- read.csv(file_path, row.names = 1, check.names = FALSE)
  expr <- as.matrix(expr)

  cat(sprintf("Expression matrix loaded: %d genes x %d samples\n",
              nrow(expr), ncol(expr)))
  cat("Gene ID type:", gene_id_type, "\n")

  if (nrow(expr) < 100) {
    warning("Expression matrix has fewer than 100 genes. Please verify input.")
  }
  if (ncol(expr) < 4) {
    warning("Expression matrix has fewer than 4 samples. DEG analysis may be underpowered.")
  }
  if (any(is.na(expr))) {
    warning("Expression matrix contains NA values.")
  }

  return(expr)
}

#' Load sample information from CSV
#'
#' Reads a CSV file containing sample metadata, including group assignments.
#'
#' @param file_path Path to the sample info CSV file.
#' @param sample_col Name of the column containing sample identifiers.
#' @return A data frame with sample metadata, with sample names as row names.
#' @export
#' @examples
#' \dontrun{
#' sample_info <- load_sample_info("data/raw/sample_info.csv")
#' }
load_sample_info <- function(file_path, sample_col = "Sample") {
  if (!file.exists(file_path)) {
    stop("Sample info file not found: ", file_path)
  }

  sample_info <- read.csv(file_path, check.names = FALSE, stringsAsFactors = FALSE)

  if (!sample_col %in% colnames(sample_info)) {
    stop(sprintf("Sample column '%s' not found in sample_info. Columns: %s",
                 sample_col, paste(colnames(sample_info), collapse = ", ")))
  }

  rownames(sample_info) <- sample_info[[sample_col]]

  cat(sprintf("Sample info loaded: %d samples, %d columns\n",
              nrow(sample_info), ncol(sample_info)))
  cat("Groups:", paste(unique(sample_info[["Group"]]), collapse = " vs "), "\n")

  return(sample_info)
}

#' Validate and align samples between expression matrix and sample info
#'
#' Checks that the sample names in the expression matrix and sample info
#' are consistent and returns the set of common samples.
#'
#' @param expr Expression matrix with samples as columns.
#' @param sample_info Sample info data frame with samples as rows.
#' @return A character vector of sample names present in both inputs.
#' @export
#' @examples
#' \dontrun{
#' common <- validate_samples(expr, sample_info)
#' }
validate_samples <- function(expr, sample_info) {
  common_samples <- intersect(colnames(expr), rownames(sample_info))

  if (length(common_samples) == 0) {
    stop("No matching samples between expression matrix and sample info.\n",
         "  Expression samples: ", paste(head(colnames(expr), 5), collapse = ", "), "...\n",
         "  Sample info samples: ", paste(head(rownames(sample_info), 5), collapse = ", "), "...")
  }

  if (length(common_samples) < 4) {
    stop("Too few matched samples (", length(common_samples),
         "). Need at least 4 for reliable analysis.")
  }

  missing_in_expr <- setdiff(rownames(sample_info), colnames(expr))
  missing_in_info <- setdiff(colnames(expr), rownames(sample_info))

  if (length(missing_in_expr) > 0) {
    cat("Samples in sample_info but not in expression matrix (", length(missing_in_expr), "):\n",
        paste(missing_in_expr, collapse = ", "), "\n")
  }
  if (length(missing_in_info) > 0) {
    cat("Samples in expression matrix but not in sample_info (", length(missing_in_info), "):\n",
        paste(missing_in_info, collapse = ", "), "\n")
  }

  cat(sprintf("Matched samples: %d\n", length(common_samples)))

  return(common_samples)
}

#' Build design formula from configuration
#'
#' Constructs an R formula object for differential expression analysis
#' from the group and batch columns specified in the config.
#'
#' @param config A config list loaded by \code{\link{load_config}}.
#' @return A formula object for use with DESeq2 or limma.
#' @export
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' design <- build_design_formula(config)
#' }
build_design_formula <- function(config) {
  group_col <- config$design$group_col
  batch_cols <- config$design$batch_cols

  if (!is.null(batch_cols) && length(batch_cols) > 0 && batch_cols[1] != "") {
    batch_part <- paste(batch_cols, collapse = " + ")
    design_formula <- as.formula(paste0("~ ", batch_part, " + ", group_col))
  } else {
    design_formula <- as.formula(paste0("~ ", group_col))
  }

  cat("Design formula:", deparse(design_formula), "\n")
  return(design_formula)
}

#' Save processed data as RDS
#'
#' @param obj An R object to save.
#' @param filename Name of the output RDS file (written to data/processed/).
#' @return The file path invisibly.
#' @keywords internal
save_processed <- function(obj, filename) {
  filepath <- file.path("data/processed", filename)
  dir.create(dirname(filepath), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, filepath)
  cat("Saved:", filepath, "\n")
}

#' Read processed data from RDS
#'
#' @param filename Name of the RDS file (read from data/processed/).
#' @return The deserialized R object.
#' @keywords internal
read_processed <- function(filename) {
  filepath <- file.path("data/processed", filename)
  if (!file.exists(filepath)) {
    stop("Processed data file not found: ", filepath)
  }
  readRDS(filepath)
}

#' Write a data frame to CSV with directory creation
#'
#' @param df A data frame to write.
#' @param filepath Output file path.
#' @param row.names Whether to include row names. Default FALSE.
#' @keywords internal
write_csv_result <- function(df, filepath, row.names = FALSE) {
  dir.create(dirname(filepath), recursive = TRUE, showWarnings = FALSE)
  write.csv(df, filepath, row.names = row.names, na = "")
  cat("Output:", filepath, "  (", nrow(df), " rows x ", ncol(df), " columns)\n", sep = "")
}
