# Install failed Bioc packages with memory-friendly settings
Sys.setenv(MAKEFLAGS = "-j1")

# Install RSQLite and AnnotationDbi first (failed due to OOM)
BiocManager::install(c("RSQLite", "AnnotationDbi"), update = FALSE, ask = FALSE,
                     Ncpus = 1)

# Then the rest
BiocManager::install(c("DESeq2", "clusterProfiler", "org.Hs.eg.db"),
                     update = FALSE, ask = FALSE, Ncpus = 1)

cat("\nDone.\n")
