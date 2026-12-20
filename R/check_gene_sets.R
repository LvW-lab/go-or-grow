# Standalone check: resolve GENE_SETS and print what was found.
# Run this before anything else --  seconds, no data touched.
#   Rscript R/check_gene_sets.R      (from the repository root)
R_DIR <- Sys.getenv("GOGROW_R", unset = "R")
source(file.path(R_DIR, "gene_sets_resolve.R"))
gs <- resolve_gene_sets(R_DIR, write_canonical = TRUE)
cat("\n")
print(data.frame(set = names(gs), n = lengths(gs), row.names = NULL))
cat("\nfirst 6 genes per set:\n")
for (n in names(gs)) cat(sprintf("  %-9s %s\n", n, paste(utils::head(gs[[n]], 6), collapse = ", ")))
