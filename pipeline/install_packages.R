# Installs the R packages used by the pipeline.

pk <- c("data.table", "maps", "jsonlite", "R.utils", "sf", "readxl", "tigris", "tidycensus", "lme4", "clubSandwich",
        "sandwich", "brglm2", "spdep", "spatialreg", "metafor", "Matrix", "copula", "ggplot2", "patchwork",
        "scales", "ragg")
miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org")
cat("missing after install:", paste(pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)], collapse = ", "), "\n")
