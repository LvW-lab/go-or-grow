# ============================================================
# paths.R -- every location the pipeline reads from or writes to.
#
# Defaults assume scripts are run from the repository root:
#     Rscript R/<script>.R
# Each location can be overridden with an environment variable:
#     GOGROW_R      R script directory          (default: R)
#     GOGROW_ROOT   repository root             (default: parent of GOGROW_R)
#     GOGROW_DATA   downloaded source data      (default: <root>/data)
#     GOGROW_REF    reference files             (default: <root>/ref)
#     GOGROW_RES    results                     (default: <root>/results)
# ============================================================

R_DIR        <- normalizePath(Sys.getenv("GOGROW_R", unset = "R"), mustWork = TRUE)
PROJ         <- normalizePath(Sys.getenv("GOGROW_ROOT", unset = dirname(R_DIR)),
                              mustWork = FALSE)
DATA_ROOT    <- Sys.getenv("GOGROW_DATA", unset = file.path(PROJ, "data"))
REF_DIR      <- Sys.getenv("GOGROW_REF",  unset = file.path(PROJ, "ref"))
RESULTS_ROOT <- Sys.getenv("GOGROW_RES",  unset = file.path(PROJ, "results"))
