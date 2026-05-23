# ============================================================
# BioMOA | R/ai.R
# AI prompt construction, API calling, and response parsing
# ============================================================

#' Build structured AI exploration prompt
#'
#' Constructs a comprehensive Chinese-language prompt for an LLM
#' (DeepSeek, OpenAI, or Claude) that includes project background,
#' top DEGs, enrichment terms, and core genes, asking the model to
#' derive mechanistic hypotheses.
#'
#' @param config A config list from \code{\link{load_config}}.
#' @param res_df DEG results data frame.
#' @param enrich_summary Enrichment summary data frame.
#' @param core_genes Core genes data frame.
#' @param n_top_deg Number of top DEGs to include per direction. Default 30.
#' @param n_top_enrich Number of top enrichment terms to include. Default 40.
#' @param n_top_core Number of top core genes to include. Default 30.
#' @return A character string containing the full prompt.
#' @export
#' @importFrom dplyr %>% filter arrange slice_head select
#' @examples
#' \dontrun{
#' prompt <- build_ai_exploration_prompt(config, res_df, enrich_summary, core_genes)
#' }
build_ai_exploration_prompt <- function(config, res_df, enrich_summary, core_genes,
                                         n_top_deg = 30, n_top_enrich = 40, n_top_core = 30) {

  case_group    <- config$design$case_group
  control_group <- config$design$control_group

  top_up <- res_df %>%
    dplyr::filter(padj < config$deg$padj_cutoff, log2FoldChange > 0) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = n_top_deg) %>%
    dplyr::select(gene, log2FoldChange, padj)

  top_down <- res_df %>%
    dplyr::filter(padj < config$deg$padj_cutoff, log2FoldChange < 0) %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = n_top_deg) %>%
    dplyr::select(gene, log2FoldChange, padj)

  top_enrich <- enrich_summary %>%
    dplyr::select(source, direction, Description, p.adjust, geneID) %>%
    dplyr::slice_head(n = n_top_enrich)

  top_core <- core_genes %>%
    dplyr::select(gene, log2FoldChange, padj, n_enriched_terms, core_score, involved_terms) %>%
    dplyr::slice_head(n = n_top_core)

  prompt <- paste0(
    "You are an expert in tumor biology, bioinformatics, and translational medicine. ",
    "Please explore the mechanism based on the following omics analysis results, ",
    "rather than simply restating the results.\n\n",
    "Project title:\n", config$project$title, "\n\n",
    "Disease/Background:\n", config$project$disease, "\n\n",
    "Phenotype:\n", config$project$phenotype, "\n\n",
    "Comparison:\n", case_group, " vs ", control_group, "\n\n",
    "Please strictly follow these principles:\n",
    "1. Do not pre-suppose mechanisms or selectively interpret data to fit known conclusions.\n",
    "2. First identify recurring biological themes from DEGs, enriched pathways, and core genes.\n",
    "3. Each mechanistic hypothesis must include: data evidence, key genes, key pathways, ",
    "possible biological chain, uncertainties, and validation experiments.\n",
    "4. Distinguish between 'data-supported' and 'literature/logic-inferred' statements.\n",
    "5. Finally propose 2-3 mechanism models most worthy of further validation.\n\n",
    "Please output the following structure:\n\n",
    "1. Overall data interpretation\n",
    "2. Main biological themes\n",
    "3. Candidate mechanism hypothesis 1\n",
    "  - Mechanism name\n",
    "  - Data evidence\n",
    "  - Key pathways\n",
    "  - Key genes\n",
    "  - Biological mechanism chain\n",
    "  - Uncertainties\n",
    "  - Recommended validation experiments\n\n",
    "4. Candidate mechanism hypothesis 2\n(same structure)\n\n",
    "5. Candidate mechanism hypothesis 3\n(same structure)\n\n",
    "6. Prioritized core gene ranking\n",
    "7. Final mechanism model (arrow notation)\n",
    "8. Chinese Results-style paragraph for manuscript\n",
    "9. English Results-style paragraph for manuscript\n\n",
    "Top up-regulated genes:\n",
    paste(utils::capture.output(print(top_up, row.names = FALSE)), collapse = "\n"), "\n\n",
    "Top down-regulated genes:\n",
    paste(utils::capture.output(print(top_down, row.names = FALSE)), collapse = "\n"), "\n\n",
    "Top enrichment terms:\n",
    paste(utils::capture.output(print(top_enrich, row.names = FALSE)), collapse = "\n"), "\n\n",
    "Prioritized core genes:\n",
    paste(utils::capture.output(print(top_core, row.names = FALSE)), collapse = "\n"), "\n"
  )

  return(prompt)
}

#' Get expected AI response JSON schema
#'
#' Returns a list describing the expected JSON schema for AI responses.
#'
#' @return A list describing the schema structure.
#' @export
get_ai_response_schema <- function() {
  schema <- list(
    overall_interpretation = "character (overall data interpretation)",
    main_biological_themes = "character[] (2-4 key biological themes)",
    mechanistic_hypotheses = "list of objects, each containing: name, evidence_genes, evidence_pathways, mechanism_chain, uncertainty, validation",
    prioritized_core_genes = "list of objects, each containing: gene, reason",
    report_paragraph_cn = "character (Chinese Results paragraph)",
    report_paragraph_en = "character (English Results paragraph)"
  )
  return(schema)
}

#' Write AI prompt to file
#'
#' @param prompt Character string containing the AI prompt.
#' @param output_path Path for the output text file.
#' @keywords internal
write_ai_prompt <- function(prompt, output_path = "results/ai_interpretation/AI_mechanism_exploration_prompt.txt") {
  dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
  writeLines(prompt, output_path)
  cat("AI prompt saved to:", output_path, "\n")
  cat("  Lines:", length(strsplit(prompt, "\n")[[1]]), "\n")
}

#' Parse AI JSON response from file
#'
#' @param json_file Path to a JSON file containing the AI response.
#' @return A list parsed from the JSON.
#' @export
#' @importFrom jsonlite fromJSON
parse_ai_response <- function(json_file) {
  if (!file.exists(json_file)) {
    stop("AI response file not found: ", json_file)
  }
  result <- jsonlite::fromJSON(json_file, simplifyVector = FALSE)
  return(result)
}

# ============================================================
# AI API calling functions
# ============================================================

#' Read AI prompt from file
#' @param prompt_path Path to the prompt .txt file.
#' @return Character string of the prompt.
#' @keywords internal
read_ai_prompt <- function(prompt_path = "results/ai_interpretation/AI_mechanism_exploration_prompt.txt") {
  if (!file.exists(prompt_path)) {
    stop("AI prompt file not found: ", prompt_path,
         "\nRun bioMOA_pipeline() first to generate it.")
  }
  prompt <- paste(readLines(prompt_path, warn = FALSE), collapse = "\n")
  cat("AI prompt loaded:", prompt_path, "\n")
  cat("  Characters:", nchar(prompt), "\n")
  return(prompt)
}

#' Append JSON output instruction to prompt
#' @param prompt Character string of the prompt.
#' @return Prompt with appended JSON instruction.
#' @keywords internal
append_json_instruction <- function(prompt) {
  json_instruction <- '

========================================
IMPORTANT: At the very end of your response, include a structured JSON block
wrapped in ```json ... ``` tags. Use exactly this schema:

```json
{
  "overall_interpretation": "string (1-2 paragraph synthesis)",
  "main_biological_themes": ["theme1", "theme2", "theme3"],
  "mechanistic_hypotheses": [
    {
      "name": "Hypothesis name",
      "evidence_genes": ["GENE1", "GENE2"],
      "evidence_pathways": ["pathway1", "pathway2"],
      "mechanism_chain": "A -> B -> C -> phenotype",
      "uncertainty": "What is uncertain and why",
      "validation": ["Recommended experiment 1", "Recommended experiment 2"]
    }
  ],
  "prioritized_core_genes": [
    {"gene": "GENE_SYMBOL", "reason": "Why this gene is a priority"}
  ],
  "report_paragraph_cn": "Chinese Results-style paragraph for manuscript",
  "report_paragraph_en": "English Results-style paragraph for manuscript"
}
```
'
  return(paste0(prompt, json_instruction))
}

# ---- DeepSeek API (OpenAI-compatible) ----
call_deepseek_api <- function(prompt, api_key, model, temperature, max_tokens) {
  cat("Calling DeepSeek API (model:", model, ")...\n")

  response <- httr::POST(
    url = "https://api.deepseek.com/v1/chat/completions",
    httr::add_headers(
      "Authorization" = paste("Bearer", api_key),
      "Content-Type"  = "application/json"
    ),
    body = list(
      model       = model,
      messages    = list(list(role = "user", content = prompt)),
      temperature = temperature,
      max_tokens  = max_tokens
    ),
    encode = "json"
  )

  if (httr::status_code(response) != 200) {
    stop("DeepSeek API returned HTTP ", httr::status_code(response), ":\n",
         httr::content(response, as = "text"))
  }

  content <- httr::content(response, as = "parsed")
  result  <- content$choices[[1]]$message$content

  cat("  Response received:", nchar(result), "characters\n")
  return(list(
    raw       = result,
    model     = model,
    usage     = content$usage,
    timestamp = Sys.time()
  ))
}

# ---- OpenAI API ----
call_openai_api <- function(prompt, api_key, model, temperature, max_tokens) {
  cat("Calling OpenAI API (model:", model, ")...\n")

  response <- httr::POST(
    url = "https://api.openai.com/v1/chat/completions",
    httr::add_headers(
      "Authorization" = paste("Bearer", api_key),
      "Content-Type"  = "application/json"
    ),
    body = list(
      model       = model,
      messages    = list(list(role = "user", content = prompt)),
      temperature = temperature,
      max_tokens  = max_tokens
    ),
    encode = "json"
  )

  if (httr::status_code(response) != 200) {
    stop("OpenAI API returned HTTP ", httr::status_code(response), ":\n",
         httr::content(response, as = "text"))
  }

  content <- httr::content(response, as = "parsed")
  result  <- content$choices[[1]]$message$content

  cat("  Response received:", nchar(result), "characters\n")
  return(list(
    raw       = result,
    model     = model,
    usage     = content$usage,
    timestamp = Sys.time()
  ))
}

# ---- Anthropic Claude API ----
call_claude_api <- function(prompt, api_key, model, temperature, max_tokens) {
  cat("Calling Anthropic API (model:", model, ")...\n")

  response <- httr::POST(
    url = "https://api.anthropic.com/v1/messages",
    httr::add_headers(
      "x-api-key"         = api_key,
      "anthropic-version" = "2023-06-01",
      "Content-Type"      = "application/json"
    ),
    body = list(
      model       = model,
      max_tokens  = max_tokens,
      temperature = temperature,
      messages    = list(list(role = "user", content = prompt))
    ),
    encode = "json"
  )

  if (httr::status_code(response) != 200) {
    stop("Anthropic API returned HTTP ", httr::status_code(response), ":\n",
         httr::content(response, as = "text"))
  }

  content <- httr::content(response, as = "parsed")
  result  <- content$content[[1]]$text

  cat("  Response received:", nchar(result), "characters\n")
  return(list(
    raw       = result,
    model     = model,
    usage     = content$usage,
    timestamp = Sys.time()
  ))
}

#' Submit prompt to AI provider
#'
#' Sends a prompt to a chosen AI provider API (DeepSeek, OpenAI, or Claude)
#' and returns the response.
#'
#' @param prompt Character string of the full prompt.
#' @param provider Which AI provider: "deepseek", "openai", or "claude".
#' @param api_key API key string. If NULL, reads from environment variable.
#' @param model Model name. If NULL, uses provider default.
#' @param temperature Creativity level (0-1). Default 0.3 for scientific reasoning.
#' @param max_tokens Max tokens for the response. Default 4096.
#' @return A list with components: \code{raw}, \code{model}, \code{usage}, \code{timestamp}.
#' @export
#' @importFrom httr POST add_headers content status_code
submit_to_ai <- function(prompt,
                          provider   = c("deepseek", "openai", "claude"),
                          api_key    = NULL,
                          model      = NULL,
                          temperature = 0.3,
                          max_tokens  = 4096) {
  provider <- match.arg(provider)

  if (is.null(api_key)) {
    env_var <- switch(provider,
      deepseek = "DEEPSEEK_API_KEY",
      openai   = "OPENAI_API_KEY",
      claude   = "ANTHROPIC_API_KEY"
    )
    api_key <- Sys.getenv(env_var)
    if (api_key == "") {
      stop("No API key found. Set environment variable ", env_var,
           " or pass api_key = \"your-key\" to submit_to_ai().")
    }
  }

  if (is.null(model)) {
    model <- switch(provider,
      deepseek = "deepseek-v4-pro",
      openai   = "gpt-4o",
      claude   = "claude-sonnet-4-6"
    )
  }

  cat("\n========================================\n")
  cat("Submitting prompt to AI\n")
  cat("  Provider:   ", provider, "\n")
  cat("  Model:      ", model, "\n")
  cat("  Prompt len: ", nchar(prompt), "characters\n")
  cat("  Temperature:", temperature, "\n")
  cat("  Max tokens: ", max_tokens, "\n")
  cat("========================================\n\n")

  result <- switch(provider,
    deepseek = call_deepseek_api(prompt, api_key, model, temperature, max_tokens),
    openai   = call_openai_api(prompt, api_key, model, temperature, max_tokens),
    claude   = call_claude_api(prompt, api_key, model, temperature, max_tokens)
  )

  cat("\nAI interpretation complete!\n")
  return(result)
}

#' Extract JSON block from AI response
#'
#' Parses a markdown-wrapped AI response to extract a JSON block.
#'
#' @param text Character string of the AI response.
#' @return A character string of the extracted JSON, or NULL if not found.
#' @keywords internal
extract_json_from_response <- function(text) {
  pattern_json <- "```json\\s*\n([\\s\\S]*?)\n```"
  m <- regmatches(text, regexpr(pattern_json, text, perl = TRUE))
  if (length(m) > 0 && nchar(m) > 0) {
    inner <- sub("```json\\s*\n", "", m)
    inner <- sub("\n```$", "", inner)
    return(inner)
  }

  pattern_any <- "```\\s*\n(\\{[\\s\\S]*?\\})\n```"
  m <- regmatches(text, regexpr(pattern_any, text, perl = TRUE))
  if (length(m) > 0 && nchar(m) > 0) {
    inner <- sub("```\\s*\n", "", m)
    inner <- sub("\n```$", "", inner)
    return(inner)
  }

  return(NULL)
}

#' Save AI response to files
#'
#' Saves the raw AI response text, extracts and saves structured JSON,
#' and writes run metadata.
#'
#' @param ai_result A list returned by \code{\link{submit_to_ai}}.
#' @param output_dir Directory to save results. Default "results/ai_interpretation".
#' @keywords internal
#' @importFrom jsonlite fromJSON toJSON
save_ai_response <- function(ai_result, output_dir = "results/ai_interpretation") {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  raw_path <- file.path(output_dir, "AI_mechanism_response.txt")
  writeLines(ai_result$raw, raw_path)
  cat("\n--- Saved ---\n")
  cat("Raw response: ", raw_path, "\n")

  json_str <- extract_json_from_response(ai_result$raw)

  if (!is.null(json_str)) {
    json_path <- file.path(output_dir, "AI_mechanism_response.json")
    writeLines(json_str, json_path)
    cat("JSON response:", json_path, "\n")

    tryCatch({
      parsed <- jsonlite::fromJSON(json_str, simplifyVector = FALSE)
      cat("  JSON is valid. Top-level keys: ",
          paste(names(parsed), collapse = ", "), "\n")
    }, error = function(e) {
      cat("  Warning: JSON parsing failed:", e$message, "\n")
      cat("  The JSON block was extracted but may be malformed.\n")
    })
  } else {
    cat("Note: No JSON block found in AI response.\n")
  }

  meta_path <- file.path(output_dir, "AI_call_metadata.txt")
  meta_lines <- c(
    paste("Provider:     ", ai_result$model),
    paste("Timestamp:    ", ai_result$timestamp),
    paste("Response chars:", nchar(ai_result$raw)),
    paste("Usage:        ",
          if (!is.null(ai_result$usage))
            jsonlite::toJSON(ai_result$usage, auto_unbox = TRUE)
          else "N/A")
  )
  writeLines(meta_lines, meta_path)
  cat("Metadata:     ", meta_path, "\n")
}

#' Run full AI interpretation pipeline
#'
#' Reads a pre-generated AI prompt, submits it to an AI model API,
#' and saves the response (raw text + extracted JSON) to disk.
#'
#' @param prompt_path Path to the AI prompt .txt file.
#' @param provider AI provider: "deepseek", "openai", or "claude".
#' @param model Model name override (NULL = provider default).
#' @param api_key API key string (NULL = read from environment variable).
#' @param temperature Creativity (0-1). Default 0.3 for scientific reasoning.
#' @param max_tokens Max output tokens. Default 4096.
#' @return Invisibly returns the AI result list.
#' @export
#' @examples
#' \dontrun{
#' # Set your API key first:
#' Sys.setenv(DEEPSEEK_API_KEY = "sk-xxxxxxxxxx")
#' run_ai_interpretation(provider = "deepseek")
#' }
run_ai_interpretation <- function(
    prompt_path = "results/ai_interpretation/AI_mechanism_exploration_prompt.txt",
    provider    = c("deepseek", "openai", "claude"),
    model       = NULL,
    api_key     = NULL,
    temperature = 0.3,
    max_tokens  = 4096
) {
  provider <- match.arg(provider)

  cat("\n========================================================\n")
  cat("  BioMOA | AI Mechanism Interpretation\n")
  cat("========================================================\n\n")

  cat("[1/3] Reading AI prompt file...\n")
  prompt <- read_ai_prompt(prompt_path)

  cat("\n[2/3] Preparing prompt with JSON output instruction...\n")
  prompt <- append_json_instruction(prompt)

  cat("\n[3/3] Submitting to AI model...\n")
  ai_result <- submit_to_ai(
    prompt      = prompt,
    provider    = provider,
    api_key     = api_key,
    model       = model,
    temperature = temperature,
    max_tokens  = max_tokens
  )

  cat("\n[4/4] Saving AI response...\n")
  save_ai_response(ai_result)

  cat("\n========================================================\n")
  cat("  Done! AI interpretation results saved to:\n")
  cat("    results/ai_interpretation/\n")
  cat("      AI_mechanism_response.txt  -- full text response\n")
  cat("      AI_mechanism_response.json -- structured JSON (if extracted)\n")
  cat("      AI_call_metadata.txt       -- run metadata\n")
  cat("========================================================\n\n")

  return(invisible(ai_result))
}

#' Simple chat function for BioVibeR
#'
#' A convenience wrapper around the DeepSeek API (OpenAI-compatible)
#' for sending prompts and receiving responses.
#'
#' @param user_prompt Character string of the user's prompt.
#' @param system_prompt Optional system prompt. If NULL, a default bioinformatics expert prompt is used.
#' @param model Model name. Defaults to DEEPSEEK_MODEL env var or "deepseek-v4-pro".
#' @param base_url API base URL. Defaults to DEEPSEEK_BASE_URL env var or DeepSeek endpoint.
#' @param api_key API key. Defaults to DEEPSEEK_API_KEY env var.
#' @param temperature Temperature parameter. Default 0.2.
#' @return Character string of the model's response.
#' @export
#' @examples
#' \dontrun{
#' Sys.setenv(DEEPSEEK_API_KEY = "sk-xxxx")
#' response <- biovibe_chat("Explain the role of EGFR in lung cancer")
#' }
biovibe_chat <- function(
    user_prompt,
    system_prompt = NULL,
    model = Sys.getenv("DEEPSEEK_MODEL", unset = "deepseek-v4-pro"),
    base_url = Sys.getenv("DEEPSEEK_BASE_URL", unset = "https://api.deepseek.com"),
    api_key = Sys.getenv("DEEPSEEK_API_KEY"),
    temperature = 0.2
) {
  if (base_url == "") {
    stop("DEEPSEEK_BASE_URL is not set.")
  }

  if (api_key == "") {
    stop("DEEPSEEK_API_KEY is not set. Set it via Sys.setenv or .Renviron.")
  }

  if (is.null(system_prompt)) {
    system_prompt <- paste(
      "You are BioMOA, an expert R programming and bioinformatics assistant.",
      "You specialize in RNA-seq, proteomics, machine learning, statistics,",
      "drug resistance research, multi-omics integration, and publication-quality figures.",
      "Return clean, runnable, well-commented R code when code is requested."
    )
  }

  body <- list(
    model = model,
    messages = list(
      list(role = "system", content = system_prompt),
      list(role = "user", content = user_prompt)
    ),
    temperature = temperature
  )

  req <- httr::POST(
    url = paste0(base_url, "/v1/chat/completions"),
    httr::add_headers(
      "Content-Type" = "application/json",
      "Authorization" = paste("Bearer", api_key)
    ),
    body = jsonlite::toJSON(body, auto_unbox = TRUE),
    encode = "raw"
  )

  resp <- jsonlite::fromJSON(httr::content(req, as = "text"))
  out <- resp$choices[[1]]$message$content

  out
}
