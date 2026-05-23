# ============================================================
# BioMOA | R/enrichment.R
# Enrichment analysis functions
# ============================================================

#' Convert gene symbols to ENTREZ IDs
#'
#' Uses org.Hs.eg.db to map gene symbols to ENTREZ IDs via clusterProfiler::bitr.
#'
#' @param genes Character vector of gene symbols.
#' @param org_db The organism annotation database (default org.Hs.eg.db).
#' @return A data frame with SYMBOL and ENTREZID columns, or NULL on failure.
#' @export
#' @importFrom clusterProfiler bitr
#' @examples
#' \dontrun{
#' mapped <- symbol_to_entrez(c("TP53", "EGFR", "KRAS"))
#' }
symbol_to_entrez <- function(genes, org_db = org.Hs.eg.db) {
  if (length(genes) == 0) return(data.frame(SYMBOL = character(0), ENTREZID = character(0)))

  mapped <- tryCatch(
    clusterProfiler::bitr(genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db),
    error = function(e) {
      warning("SYMBOL -> ENTREZID conversion failed: ", e$message)
      return(NULL)
    }
  )

  if (is.null(mapped) || nrow(mapped) == 0) {
    warning("No genes could be mapped to ENTREZID.")
    return(NULL)
  }

  cat(sprintf("Gene mapping: %d/%d SYMBOL -> ENTREZID\n", nrow(mapped), length(genes)))
  return(mapped)
}

#' Run GO enrichment analysis
#'
#' Performs Gene Ontology over-representation analysis using clusterProfiler.
#'
#' @param entrez_genes Character vector of ENTREZ gene IDs.
#' @param org_db Organism annotation database.
#' @param ontology GO ontology: "BP", "CC", or "MF". Default "BP".
#' @param qvalue_cutoff Q-value cutoff. Default 1 (returns all results).
#' @return An enrichResult object, or NULL on failure.
#' @export
#' @importFrom clusterProfiler enrichGO
#' @examples
#' \dontrun{
#' ego <- run_go_enrichment(entrez_ids, ontology = "BP")
#' }
run_go_enrichment <- function(entrez_genes, org_db = org.Hs.eg.db,
                               ontology = "BP", qvalue_cutoff = 1) {
  if (is.null(entrez_genes) || length(entrez_genes) == 0) return(NULL)

  result <- tryCatch(
    clusterProfiler::enrichGO(
      gene          = entrez_genes,
      OrgDb         = org_db,
      keyType       = "ENTREZID",
      ont           = ontology,
      pAdjustMethod = "BH",
      qvalueCutoff  = qvalue_cutoff,
      readable      = TRUE
    ),
    error = function(e) {
      warning("GO enrichment failed: ", e$message)
      return(NULL)
    }
  )
  return(result)
}

#' Run KEGG enrichment analysis
#'
#' Performs KEGG pathway over-representation analysis using clusterProfiler.
#'
#' @param entrez_genes Character vector of ENTREZ gene IDs.
#' @param organism KEGG organism code. Default "hsa" (human).
#' @param qvalue_cutoff Q-value cutoff. Default 1.
#' @return An enrichResult object, or NULL on failure.
#' @export
#' @importFrom clusterProfiler enrichKEGG
#' @examples
#' \dontrun{
#' ekegg <- run_kegg_enrichment(entrez_ids)
#' }
run_kegg_enrichment <- function(entrez_genes, organism = "hsa",
                                 qvalue_cutoff = 1) {
  if (is.null(entrez_genes) || length(entrez_genes) == 0) return(NULL)

  result <- tryCatch(
    clusterProfiler::enrichKEGG(
      gene          = entrez_genes,
      organism      = organism,
      pAdjustMethod = "BH",
      qvalueCutoff  = qvalue_cutoff,
      pvalueCutoff = 1
    ),
    error = function(e) {
      warning("KEGG enrichment failed: ", e$message)
      return(NULL)
    }
  )
  return(result)
}

#' Run Reactome enrichment analysis
#'
#' Performs Reactome pathway over-representation analysis using ReactomePA.
#'
#' @param entrez_genes Character vector of ENTREZ gene IDs.
#' @param organism Organism name. Default "human".
#' @param qvalue_cutoff Q-value cutoff. Default 1.
#' @return An enrichResult object, or NULL on failure.
#' @export
#' @examples
#' \dontrun{
#' ereact <- run_reactome_enrichment(entrez_ids)
#' }
run_reactome_enrichment <- function(entrez_genes, organism = "human",
                                     qvalue_cutoff = 1) {
  if (is.null(entrez_genes) || length(entrez_genes) == 0) return(NULL)

  if (!requireNamespace("ReactomePA", quietly = TRUE)) {
    warning("ReactomePA package not installed. Skipping Reactome enrichment.")
    return(NULL)
  }

  result <- tryCatch(
    ReactomePA::enrichPathway(
      gene          = entrez_genes,
      organism      = organism,
      pAdjustMethod = "BH",
      qvalueCutoff  = qvalue_cutoff,
      readable      = TRUE
    ),
    error = function(e) {
      warning("Reactome enrichment failed: ", e$message)
      return(NULL)
    }
  )
  return(result)
}

#' Run Hallmark GSEA (preranked)
#'
#' Performs preranked Gene Set Enrichment Analysis using MSigDB Hallmark
#' gene sets and the fgsea package.
#'
#' @param rank_df Data frame with columns "gene" and "stat" (ranking metric).
#' @param species Species name for MSigDB. Default "Homo sapiens".
#' @param min_size Minimum gene set size. Default 10.
#' @param max_size Maximum gene set size. Default 500.
#' @return A data frame of GSEA results sorted by adjusted p-value.
#' @export
#' @importFrom msigdbr msigdbr
#' @importFrom fgsea fgsea
#' @importFrom dplyr %>% select arrange
#' @examples
#' \dontrun{
#' rank_df <- res_df %>% filter(!is.na(stat)) %>% select(gene, stat)
#' gsea_res <- run_hallmark_gsea(rank_df)
#' }
run_hallmark_gsea <- function(rank_df, species = "Homo sapiens",
                               min_size = 10, max_size = 500) {
  rank_vec <- rank_df$stat
  names(rank_vec) <- rank_df$gene
  rank_vec <- sort(rank_vec, decreasing = TRUE)

  hallmark <- msigdbr::msigdbr(species = species, category = "H") %>%
    dplyr::select(gs_name, gene_symbol)

  hallmark_list <- split(hallmark$gene_symbol, hallmark$gs_name)

  cat(sprintf("Hallmark GSEA: %d gene sets, %d ranked genes\n",
              length(hallmark_list), length(rank_vec)))

  fgsea_res <- fgsea::fgsea(
    pathways = hallmark_list,
    stats    = rank_vec,
    minSize  = min_size,
    maxSize  = max_size
  )

  fgsea_df <- as.data.frame(fgsea_res) %>%
    dplyr::arrange(padj)

  return(fgsea_df)
}

#' Collect top enrichment terms from a CSV file
#'
#' @param file_path Path to enrichment results CSV.
#' @param source_name Name of the enrichment source (e.g., "GO_BP").
#' @param direction Direction label (e.g., "Up_in_Case").
#' @param n Number of top terms to collect. Default 10.
#' @return A data frame of top terms, or NULL if the file is missing/empty.
#' @keywords internal
#' @importFrom dplyr %>% filter slice_head mutate
collect_top_enrichment <- function(file_path, source_name, direction, n = 10) {
  if (!file.exists(file_path)) return(NULL)

  df <- read.csv(file_path)
  if (nrow(df) == 0) return(NULL)

  df %>%
    dplyr::filter(term_type == 'BP') %>%
    dplyr::slice_head(n = n) %>%
    dplyr::mutate(
      source    = source_name,
      direction = direction
    )
}

#' Build combined enrichment summary for AI input
#'
#' Merges top terms from GO and KEGG enrichment results into a single
#' summary table for downstream AI interpretation.
#'
#' @param case_group Name of the case group.
#' @param control_group Name of the control group.
#' @param go_kegg_up_file Path to combined GO+KEGG up-regulated enrichment CSV.
#' @param go_kegg_down_file Path to combined GO+KEGG down-regulated enrichment CSV.
#' @param n_terms Number of top terms per source. Default 10.
#' @return A combined data frame of top enrichment terms.
#' @export
#' @importFrom dplyr bind_rows
#' @examples
#' \dontrun{
#' summary <- build_enrichment_summary(
#'   "Resistant", "Parental",
#'   "results/enrichment/go_kegg_up_results.csv",
#'   "results/enrichment/go_kegg_down_results.csv"
#' )
#' }
build_enrichment_summary <- function(case_group, control_group,
                                      go_kegg_up_file, go_kegg_down_file,
                                      n_terms = 10) {
  combined <- dplyr::bind_rows(
    collect_top_enrichment(go_kegg_up_file,   "GO_BP", paste0("Up_in_", case_group),    n_terms),
    collect_top_enrichment(go_kegg_down_file, "GO_BP", paste0("Up_in_", control_group), n_terms)
  )

  return(combined)
}

#' Hallmark GSEA barplot
#'
#' Creates a horizontal barplot of top Hallmark GSEA pathways ranked by NES.
#'
#' @param fgsea_df Data frame of fgsea results.
#' @param case_group Name of the case group for labeling.
#' @param padj_cutoff Adjusted p-value cutoff for filtering. Default 1.
#' @param n_top Number of top pathways to show. Default 15.
#' @return A ggplot object, or NULL if no pathways pass the cutoff.
#' @export
#' @importFrom ggplot2 ggplot aes geom_col coord_flip theme_classic labs
#' @importFrom dplyr %>% filter arrange desc slice_head
#' @examples
#' \dontrun{
#' p <- plot_hallmark_barplot(fgsea_df, "Resistant")
#' }
plot_hallmark_barplot <- function(fgsea_df, case_group, padj_cutoff = 1, n_top = 15) {
  pathway <- NES <- NULL # bind global variables
  hallmark_top <- fgsea_df %>%
    dplyr::filter(padj < padj_cutoff) %>%
    dplyr::arrange(dplyr::desc(abs(NES))) %>%
    dplyr::slice_head(n = n_top)

  if (nrow(hallmark_top) == 0) return(NULL)

  p <- ggplot2::ggplot(
    hallmark_top,
    ggplot2::aes(x = stats::reorder(pathway, NES), y = NES, fill = NES > 0)
  ) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::labs(
      title = "Top Hallmark GSEA pathways",
      x     = "",
      y     = "NES",
      fill  = paste0("Up in ", case_group)
    )

  return(p)
}
