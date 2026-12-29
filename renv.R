# Convenience launcher: install any missing packages listed in
# DESCRIPTION. Run `source("renv.R")` once from the project root
# (RStudio Console preferred, so packages land in the library
# RStudio sees).

required_packages <- c(
  "dplyr", "tidyr", "tibble", "purrr",
  "readr",
  "ggplot2", "knitr",
  "broom", "broom.helpers",
  "rms", "mgcv", "glmnet",
  "pROC", "testthat"
)

install_missing <- function(pkgs,
                            repos = "https://cloud.r-project.org") {
  not_installed <- pkgs[!vapply(pkgs,
                                requireNamespace,
                                logical(1),
                                quietly = TRUE)]
  if (length(not_installed) > 0) {
    install.packages(not_installed, repos = repos)
  }
}

if (sys.nframe() == 0L) {
  install_missing(required_packages)
  cat("All required packages present.\n")
}
