if (!requireNamespace("roxygen2", quietly = TRUE)) {
  install.packages("roxygen2", repos = "https://cloud.r-project.org")
}
roxygen2::roxygenize(package.dir = "/home/fqq/BioMOA", roclets = c("collate", "namespace", "rd"))
cat("\nDone: roxygenize complete.\n")
