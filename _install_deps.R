# Install required packages for BioMOA
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}

# CRAN packages
cran_pkgs <- c("tidyverse", "yaml", "pheatmap", "RColorBrewer", "ggrepel",
               "DiagrammeR", "htmlwidgets", "rmarkdown", "httr", "jsonlite",
               "data.table", "roxygen2")
for (pkg in cran_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

# Bioconductor packages
bioc_pkgs <- c("DESeq2", "limma", "clusterProfiler", "org.Hs.eg.db",
               "msigdbr", "fgsea")
for (pkg in bioc_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

cat("\nAll dependencies installed.\n")
