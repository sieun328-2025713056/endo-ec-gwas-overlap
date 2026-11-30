# Package selection only; the saved-input calculations below are unchanged.
# GSEM_LIB and LAVAAN_LIB are library roots, not package directories.
library_root <- function(variable) {
  value <- Sys.getenv(variable, "")
  if (!nzchar(value)) return(character(0))
  value <- path.expand(value)
  if (!dir.exists(value)) {
    stop(variable, " is not an existing R library directory: ", value,
         call.=FALSE)
  }
  normalizePath(value, mustWork=TRUE)
}

gsem_lib <- library_root("GSEM_LIB")
lavaan_lib <- library_root("LAVAAN_LIB")
legacy_lib <- path.expand("~/R/gsem019")
if (!dir.exists(legacy_lib)) legacy_lib <- character(0)
.libPaths(unique(c(lavaan_lib, gsem_lib, legacy_lib, .libPaths())))

use_verified_package <- function(package, required_version, explicit_root) {
  roots <- if (length(explicit_root)) explicit_root else .libPaths()
  selected <- find.package(package, lib.loc=roots, quiet=TRUE)
  if (length(selected) != 1L) {
    stop(package, " was not found in the selected R library paths. ",
         "Set GSEM_LIB and LAVAAN_LIB to the required library roots.",
         call.=FALSE)
  }
  selected <- normalizePath(selected, mustWork=TRUE)
  required <- package_version(required_version)
  installed <- utils::packageVersion(package, lib.loc=dirname(selected))
  if (!isTRUE(installed == required)) {
    stop("Required ", package, " ", required_version, "; selected ",
         as.character(installed), " at ", selected,
         ". No model calculation was started.", call.=FALSE)
  }
  suppressPackageStartupMessages(
    library(package, character.only=TRUE, lib.loc=dirname(selected))
  )
  actual_version <- getNamespaceVersion(package)
  actual_path <- normalizePath(
    getNamespaceInfo(asNamespace(package), "path"), mustWork=TRUE
  )
  cat("Using ", package, " ", as.character(actual_version),
      " at ", actual_path, "\n", sep="")
  if (!isTRUE(actual_version == required) || actual_path != selected) {
    stop("Loaded ", package, " does not match the selected installation. ",
         "Start a fresh Rscript --vanilla process with explicit library roots. ",
         "No model calculation was started.", call.=FALSE)
  }
  invisible(actual_path)
}

use_verified_package("lavaan", "0.6-19", lavaan_lib)
use_verified_package("GenomicSEM", "0.0.5", gsem_lib)

run <- function(infile, outfile, outcome, blocks){

  x <- readRDS(infile)
  y <- rgmodel(x)
  # Read-only verification: preserve existing rgmodel RDS files.

  r <- c(y$R[1,4], y$R[2,4], y$R[3,4])
  V <- y$V_R[c(3,5,6), c(3,5,6)]

  C <- rbind(
    c(1,-1,0),
    c(1,0,-1)
  )

  d <- C %*% r
  Q <- drop(
    t(d) %*%
    solve(C %*% V %*% t(C)) %*%
    d
  )

  data.frame(
    Outcome=outcome,
    Blocks=blocks,
    ChiSq=Q,
    df=2,
    P=pchisq(Q,2,lower.tail=FALSE)
  )
}

res <- rbind(
  run("results/ldsc_allEC_b100.rds",
      "results/rgmodel_allEC_b100.rds","allEC",100),

  run("results/ldsc_allEC_b400.rds",
      "results/rgmodel_allEC_b400.rds","allEC",400),

  run("results/ldsc_EEC_b100.rds",
      "results/rgmodel_EEC_b100.rds","EEC",100),

  run("results/ldsc_EEC_b400.rds",
      "results/rgmodel_EEC_b400.rds","EEC",400)
)

print(res)
