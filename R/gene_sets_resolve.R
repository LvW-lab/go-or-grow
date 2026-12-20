# ============================================================
# gene_sets_resolve.R
#
# Find GENE_SETS wherever it actually lives in this project and load it
# WITHOUT running the script it lives in.
#
# The Ivy GAP sets are defined inside 01_ivygap_gogrow.R, which also runs the
# whole analysis. source()-ing it to get a list of gene names would rerun the
# permutation nulls and the mixed models as a side effect. So this parses the
# file, evaluates only the assignment statements that are pure data
# construction (c/list/sort/... and nothing else), and pulls the object out.
#
# On first success it writes R/gene_sets_gogrow.R. Point 01_ivygap_gogrow.R at
# that file too and the drift problem is gone permanently -- one definition,
# both arms.
# ============================================================

## Calls allowed inside a gene-set definition. Anything else -- read.csv,
## library, a model fit -- and the statement is skipped rather than evaluated.
.SAFE_FUNS <- c("c", "list", "unique", "sort", "rev", "toupper", "tolower",
                "setdiff", "union", "intersect", "paste", "paste0", "character",
                "rep", "unlist", "strsplit", "trimws", "gsub", "sub", "as.character",
                "names", "setNames", "[", "[[", "$", "(", ":", "seq_len", "seq_along")

.expr_is_safe <- function(e) {
  if (is.atomic(e) || is.name(e)) return(TRUE)
  if (!is.call(e)) return(FALSE)
  fn <- e[[1]]
  fname <- if (is.name(fn)) as.character(fn) else paste(deparse(fn), collapse = "")
  if (!fname %in% .SAFE_FUNS) return(FALSE)
  args <- tryCatch(as.list(e)[-1], error = function(...) NULL)
  if (is.null(args)) return(FALSE)
  args <- args[!vapply(args, function(a) identical(a, quote(expr = )), logical(1))]
  all(vapply(args, .expr_is_safe, logical(1)))
}

## Evaluate only safe top-level assignments from `path`, return the env.
.safe_eval_file <- function(path) {
  ex <- tryCatch(parse(path), error = function(e) NULL)
  if (is.null(ex)) return(NULL)
  env <- new.env(parent = baseenv())
  for (e in ex) {
    if (!is.call(e)) next
    op <- tryCatch(as.character(e[[1]]), error = function(...) "")
    if (!length(op) || !op[1] %in% c("<-", "=", "<<-")) next
    if (length(e) < 3) next
    lhs <- e[[2]]
    if (!is.name(lhs)) next
    if (!.expr_is_safe(e[[3]])) next
    try(assign(as.character(lhs), eval(e[[3]], envir = env), envir = env), silent = TRUE)
  }
  env
}

## Does this object look like a set of gene sets?
.looks_like_gene_sets <- function(x) {
  is.list(x) && length(x) >= 3 && !is.null(names(x)) &&
    all(vapply(x, is.character, logical(1))) &&
    all(lengths(x) > 0)
}

resolve_gene_sets <- function(r_dir,
                              targets = c("GENE_SETS", "gene_sets", "GS",
                                          "MODULES", "modules", "SETS"),
                              write_canonical = TRUE,
                              verbose = TRUE) {
  ## explicit override wins
  ovr <- Sys.getenv("GOGROW_GENESETS", unset = "")
  files <- list.files(r_dir, pattern = "\\.[Rr]$", full.names = TRUE)
  ## prefer a dedicated file, then the config, then the Ivy GAP script, then rest
  rank <- function(f) {
    b <- basename(f)
    if (grepl("^gene_?sets", b, ignore.case = TRUE)) return(1)
    if (grepl("^00_config", b)) return(2)
    if (grepl("ivygap", b, ignore.case = TRUE)) return(3)
    4
  }
  files <- files[order(vapply(files, rank, numeric(1)), basename(files))]
  if (nzchar(ovr)) files <- c(ovr, files)
  files <- files[file.exists(files)]
  ## don't try to parse ourselves or the caller
  files <- files[!grepl("gene_sets_resolve\\.R$|_sc\\.R$", files)]

  for (f in files) {
    txt <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
    if (!any(grepl(paste(targets, collapse = "|"), txt))) next
    env <- .safe_eval_file(f)
    if (is.null(env)) next
    for (tg in targets) {
      if (!exists(tg, envir = env, inherits = FALSE)) next
      obj <- get(tg, envir = env)
      if (!.looks_like_gene_sets(obj)) next
      if (verbose)
        message("GENE_SETS resolved from ", basename(f), " (object '", tg, "'): ",
                length(obj), " sets, ", sum(lengths(obj)), " genes total")
      if (write_canonical) {
        out <- file.path(r_dir, "gene_sets_gogrow.R")
        if (!file.exists(out)) {
          cat("## Canonical gene sets for the go-or-grow project.\n",
              "## Auto-extracted from ", basename(f), " on ",
              format(Sys.Date()), ".\n",
              "## Both the Ivy GAP and Darmanis arms should source THIS file,\n",
              "## so the two arms can never drift apart. Edit here, not there.\n\n",
              "GENE_SETS <- ", paste(deparse(obj), collapse = "\n"), "\n",
              sep = "", file = out)
          message("wrote canonical ", out,
                  " -- point 01_ivygap_gogrow.R at it and delete its inline copy")
        }
      }
      return(obj)
    }
  }

  ## Fallback: the sets may exist as separate vectors (PROLIF <- c(...),
  ## INVASION <- c(...)) with no list object, because the Ivy GAP script scored
  ## them one at a time. Assemble the list ourselves.
  WANT <- c("PROLIF", "G2M", "HYPOXIA", "NEURONAL", "OLIGO", "TUMOUR", "INVASION")
  for (f in files) {
    env <- .safe_eval_file(f)
    if (is.null(env)) next
    got <- Filter(function(n) exists(n, envir = env, inherits = FALSE) &&
                             is.character(get(n, envir = env)) &&
                             length(get(n, envir = env)) > 0, WANT)
    if (length(got) < length(WANT)) next
    obj <- stats::setNames(lapply(got, get, envir = env), got)
    if (verbose)
      message("GENE_SETS assembled from individual vectors in ", basename(f),
              ": ", paste(got, collapse = ", "))
    if (write_canonical) {
      out <- file.path(r_dir, "gene_sets_gogrow.R")
      if (!file.exists(out))
        cat("## Canonical gene sets, assembled from individual vectors in ",
            basename(f), " on ", format(Sys.Date()), ".\n",
            "## Both arms should source THIS file so they cannot drift.\n\n",
            "GENE_SETS <- ", paste(deparse(obj), collapse = "\n"), "\n",
            sep = "", file = out)
    }
    return(obj)
  }

  ## failed: say exactly where to look rather than just erroring
  hits <- Filter(function(f) {
    txt <- tryCatch(readLines(f, warn = FALSE), error = function(e) character(0))
    any(grepl("PROLIF|INVASION|HYPOXIA", txt))
  }, files)
  stop("could not resolve GENE_SETS.\n",
       "Files scanned: ", paste(basename(files), collapse = ", "), "\n",
       if (length(hits))
         paste0("These mention PROLIF/INVASION/HYPOXIA and are the likely home: ",
                paste(basename(hits), collapse = ", "), "\n") else "",
       "Either (a) cut the gene-set definitions into R/gene_sets_gogrow.R and\n",
       "have both arms source it, or (b) set GOGROW_GENESETS=/path/to/file.R\n",
       "If the object is built by a function call rather than plain c()/list(),\n",
       "the safe-evaluation whitelist will not run it -- extract it by hand.")
}
