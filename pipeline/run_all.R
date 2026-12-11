# Runs the pipeline.
#   Rscript pipeline/run_all.R          analyses and outputs
#   Rscript pipeline/run_all.R build    rebuild the data first

args <- commandArgs(trailingOnly = TRUE)
source("pipeline/R/00_config.R")
run <- function(f) {
  log <- file.path(OUT_LOG, paste0(sub("\\..*$", "", basename(f)), ".log"))
  msg("running", f)
  t0 <- Sys.time()
  if (grepl("\\.py$", f)) {
    py <- Sys.getenv("COEXP_PYTHON", file.path(PROJ_ROOT, ".venv", "bin", "python"))
    st <- system2(py, f, stdout = log, stderr = log)
  } else {
    st <- system2(file.path(R.home("bin"), "Rscript"), f, stdout = log, stderr = log)
  }
  if (st != 0) stop(f, " failed (exit ", st, "); see ", log)
  msg("done", f, "in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
}

if ("build" %in% args) {
  for (f in c("pipeline/A_build/A1_cbsa_tracts.R",
              # A2_gee_modis_lst.py is run once by hand (needs your Earth Engine login)
              "pipeline/A_build/A3_acs.R", "pipeline/A_build/A4_faqsd.R",
              "pipeline/A_build/A5_climate_surfaces.py", "pipeline/A_build/A6_holc.R",
              "pipeline/A_build/A7_ancillary.R", "pipeline/A_build/A9_build_master.R")) run(f)
}
for (f in c("pipeline/B_analysis/B1_descriptives.R", "pipeline/B_analysis/B2_multilevel.R",
            "pipeline/B_analysis/B3_holc.R", "pipeline/B_analysis/B4_cer_tail.R",
            "pipeline/B_analysis/B5_spatial.R", "pipeline/B_analysis/B6_sensitivity.R",
            "pipeline/B_analysis/B7_daily_cooccurrence.R", "pipeline/B_analysis/B8_evalues_multiplicity.R",
            "pipeline/B_analysis/B9_stress_tests.R",
            "pipeline/C_outputs/C1_figures.R", "pipeline/C_outputs/C3_numbers.R")) run(f)
writeLines(capture.output(sessionInfo()), file.path(OUT_LOG, "sessionInfo.txt"))
msg("ALL DONE. Numbers: output/numbers.json  Tables: output/tables/  Figures: output/figures/")
