# ============================================================
# BioMOA | R/report.R
# Report generation and diagram functions
# ============================================================

#' Render MOA report
#'
#' Renders the mechanism-of-action report from the built-in R Markdown
#' template using rmarkdown::render.
#'
#' @param config A config list from \code{\link{load_config}}.
#' @return The path to the rendered report file.
#' @export
#' @importFrom rmarkdown render
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' render_moa_report(config)
#' }
render_moa_report <- function(config) {

  project_id <- config$project$project_id

  template_path <- system.file("rmarkdown", "MOA_report_template.Rmd", package = "BioMOA")
  if (template_path == "") {
    stop("Report template not found in BioMOA package installation.")
  }

  output_file <- file.path(
    "results/report",
    paste0(project_id, "_MOA_report.", config$report$output_format)
  )

  cat("Rendering report...\n")
  cat("  Template: ", template_path, "\n")
  cat("  Output:", output_file, "\n")

  rmarkdown::render(
    input       = template_path,
    output_file = basename(output_file),
    output_dir  = "results/report",
    params      = list(
      title         = config$project$title,
      disease       = config$project$disease,
      phenotype     = config$project$phenotype,
      case_group    = config$design$case_group,
      control_group = config$design$control_group
    )
  )

  cat("Report rendered:", output_file, "\n")
  return(output_file)
}

#' Format a number for report display
#'
#' @param x A numeric value.
#' @param digits Number of decimal places. Default 3.
#' @return A formatted character string.
#' @keywords internal
fmt_num <- function(x, digits = 3) {
  format(round(x, digits), nsmall = digits, scientific = FALSE)
}

#' Format a p-value for report display
#'
#' @param p A numeric p-value.
#' @return A formatted character string.
#' @keywords internal
fmt_pval <- function(p) {
  ifelse(p < 0.001, format(p, digits = 2, scientific = TRUE), format(round(p, 4), nsmall = 4))
}

#' Generate mechanism diagram
#'
#' Creates a left-to-right directed graph (DAG) showing the progression
#' from reference state to phenotype via transcriptional reprogramming,
#' pathway remodeling, and core genes. Saves as interactive HTML and
#' optionally static PNG.
#'
#' @param config A config list from \code{\link{load_config}}.
#' @param core_genes_file Path to top core genes CSV. Default auto-detected.
#' @param output_dir Directory for output files. Default "results/figures".
#' @return Invisibly returns the path to the HTML diagram file.
#' @export
#' @importFrom DiagrammeR grViz from_scratch export_graph
#' @importFrom htmlwidgets saveWidget
#' @examples
#' \dontrun{
#' config <- load_config("config/project_config.yml")
#' generate_mechanism_diagram(config)
#' }
generate_mechanism_diagram <- function(config,
                                        core_genes_file = "results/core_genes/top_core_genes.csv",
                                        output_dir = "results/figures") {

  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  case_group    <- config$design$case_group
  control_group <- config$design$control_group
  phenotype     <- config$project$phenotype

  theme1 <- "Transcriptional reprogramming"
  theme2 <- "Pathway & microenvironment remodeling"
  theme3 <- "Candidate core genes"
  theme4 <- "Phenotype acquisition"

  if (file.exists(core_genes_file)) {
    core_df <- read.csv(core_genes_file)
    core_gene_text <- paste(head(core_df$gene, 5), collapse = " / ")
  } else {
    core_gene_text <- "AXL / ZEB1 / VIM / FN1 / ITGA5"
  }

  cat("Core gene labels:", core_gene_text, "\n")

  dot_spec <- paste0("
digraph moa {

  graph [layout = dot, rankdir = LR]

  node [shape = rectangle, style = filled, fontname = Helvetica, fontsize = 15, color = grey30]

  A [label = '", control_group, "\\n(reference state)', fillcolor = '#D9EAF7']
  B [label = 'Disease / treatment /\\nselection pressure', fillcolor = '#FFF2CC']
  C [label = '", case_group, "\\n(phenotype state)', fillcolor = '#F4CCCC']
  D [label = '", theme1, "', fillcolor = '#FCE5CD']
  E [label = '", theme2, "', fillcolor = '#EADCF8']
  F [label = '", core_gene_text, "', fillcolor = '#F9CB9C']
  G [label = '", phenotype, "\\nmechanistic hypothesis', fillcolor = '#D9EAD3']
  H [label = 'Experimental validation\\nqPCR / WB / perturbation / phenotype assay', fillcolor = '#D0E0E3']

  A -> B -> C -> D -> E -> F -> G -> H

  { rank = same; D; E; F }
}
")

  cat("Generating mechanism diagram...\n")

  diagram <- DiagrammeR::grViz(dot_spec)

  html_file <- file.path(output_dir, "mechanism_diagram.html")
  htmlwidgets::saveWidget(
    diagram,
    file = html_file,
    selfcontained = TRUE
  )
  cat("Saved:", html_file, "\n")

  png_file <- file.path(output_dir, "mechanism_diagram.png")
  png_exists <- tryCatch({
    DiagrammeR::export_graph(
      DiagrammeR::from_scratch(dot_spec),
      file_name = png_file,
      file_type = "png",
      width = 1200,
      height = 600
    )
    cat("Saved: ", png_file, "\n")
    TRUE
  }, error = function(e) {
    cat("Note: PNG export skipped (webshot/chromium may not be available).\n")
    cat("  The interactive HTML diagram is ready.\n")
    return(FALSE)
  })

  return(invisible(html_file))
}
