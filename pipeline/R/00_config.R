# Paths, study constants, bootstrap sizes and seed.

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

# ---- Project root -----------------------------------------------------------
PROJ_ROOT <- Sys.getenv("COEXP_ROOT", normalizePath("."))
REV_DIR <- Sys.getenv("COEXP_REV", PROJ_ROOT)

# Raw inputs (never modified)
RAW <- file.path(PROJ_ROOT, "data", "raw")

# Derived data and results
DATA_REV   <- file.path(REV_DIR, "data")          # rebuilt intermediate data
OUT        <- file.path(REV_DIR, "output")        # all results
OUT_TAB    <- file.path(OUT, "tables")
OUT_FIG    <- file.path(OUT, "figures")
OUT_NUM    <- file.path(OUT, "numbers")           # one JSON fragment per script
OUT_CACHE  <- file.path(OUT, "cache")             # bootstrap draws etc.
OUT_LOG    <- file.path(OUT, "logs")
for (d in c(DATA_REV, OUT_TAB, OUT_FIG, OUT_NUM, OUT_CACHE, OUT_LOG))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Canonical analysis file produced by A_build/A9_build_master.R
MASTER_PATH <- Sys.getenv("COEXP_MASTER", file.path(DATA_REV, "master_v3.csv"))

# ---- Study constants --------------------------------------------------------
STUDY_YEARS   <- 2015:2020
SUMMER_MONTHS <- 6:8                 # June-August
N_CBSA_TARGET <- 50                  # 50 largest MSAs, 2023 OMB delineation
EXCLUDE_CBSA  <- c("41980")          # San Juan-Bayamon-Caguas, PR: no FAQSD coverage
P_PRIMARY     <- 0.80                # primary exceedance quantile (a priori)
P_GRID        <- c(0.70, 0.75, 0.80, 0.85, 0.90, 0.95)
U_GRID        <- c(0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.975)
GROUP_THRESH  <- 50                  # % for predominant racial/ethnic composition
GROUPS_MAIN   <- c("White", "Black", "Hispanic")
HOLC_MIN_COVER <- 0.50               # primary: >= 50% of tract area graded

# Bootstrap sizes (same everywhere; the paper states these numbers)
# (environment overrides exist only for quick code testing; the paper uses the defaults)
B_BOOT      <- as.integer(Sys.getenv("COEXP_B", 5000))      # CBSA-block bootstrap, rate/tail metrics
B_BOOT_GLMM <- as.integer(Sys.getenv("COEXP_BG", 1000))     # CBSA-block bootstrap, refitted GLMMs
N_PERM      <- as.integer(Sys.getenv("COEXP_NPERM", 1000))  # permutation null replicates
N_SIM       <- as.integer(Sys.getenv("COEXP_NSIM", 500))    # simulation replicates
TEST_MODE   <- B_BOOT < 5000 || B_BOOT_GLMM < 1000

SEED <- 20261210
set.seed(SEED)

N_CORES <- max(1L, parallel::detectCores() - 2L)

# ---- Census regions (by state FIPS) -----------------------------------------
REGION_OF_STATE <- c(
  setNames(rep("Northeast", 9),  c("09","23","25","33","34","36","42","44","50")),
  setNames(rep("Midwest",  12),  c("17","18","19","20","26","27","29","31","38","39","46","55")),
  setNames(rep("South",    17),  c("01","05","10","11","12","13","21","22","24","28","37","40","45","47","48","51","54")),
  setNames(rep("West",     13),  c("02","04","06","08","15","16","30","32","35","41","49","53","56"))
)

msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")
