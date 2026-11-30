# MAF >=0.05 sensitivity: post-hoc reproducibility verification
# Newly prepared verification script; not the original execution record.
# Uses existing four-trait LDSC RDS files. Does not rerun LDSC.
# Requires explicit opt-in. Does not write or overwrite results.

if (Sys.getenv("RUN_MAF05_VERIFICATION") != "1") {
  stop("Set RUN_MAF05_VERIFICATION=1 to enable verification.")
}

# GSEM_LIB and LAVAAN_LIB are library roots, not package directories.
# Explicit choices take precedence; otherwise use the current library paths.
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
.libPaths(unique(c(lavaan_lib, gsem_lib, .libPaths())))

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

base <- Sys.getenv(
  "MAF_LDSC_DIR",
  file.path(path.expand("~"), "GenomicSEM_PoC_1", "results", "maf05")
)

check_outcome <- function(outcome, cancer_trait) {
  infile <- file.path(base, paste0("ldsc_", outcome, "_4trait.rds"))
  if (!file.exists(infile)) stop("Missing input: ", infile)

  x <- readRDS(infile)

  expected <- c("ENDO", "ADENO", "NOADENO", cancer_trait)
  stopifnot(identical(colnames(x$S), expected))

  y <- rgmodel(x)

  r <- c(
    ENDO = y$R[1,4],
    ADENO = y$R[2,4],
    NOADENO = y$R[3,4]
  )
  V <- y$V_R[c(3,5,6), c(3,5,6), drop=FALSE]

  stopifnot(
    all(is.finite(r)),
    all(is.finite(V)),
    isTRUE(all.equal(V, t(V), tolerance=1e-7))
  )

  C <- rbind(c(1,-1,0), c(1,0,-1))
  d <- drop(C %*% r)
  W <- C %*% V %*% t(C)

  stopifnot(
    all(eigen(W, symmetric=TRUE, only.values=TRUE)$values > 0)
  )

  Q <- drop(t(d) %*% solve(W) %*% d)

  omni <- data.frame(
    Outcome=outcome,
    ChiSq=Q,
    df=2,
    P=pchisq(Q, 2, lower.tail=FALSE)
  )

  Cp <- rbind(
    "ENDO-ADENO"=c(1,-1,0),
    "ENDO-NOADENO"=c(1,0,-1),
    "ADENO-NOADENO"=c(0,1,-1)
  )

  delta <- drop(Cp %*% r)
  se <- sqrt(diag(Cp %*% V %*% t(Cp)))

  pair <- data.frame(
    Outcome=outcome,
    Contrast=rownames(Cp),
    Difference=delta,
    SE=se,
    P=2*pnorm(-abs(delta/se))
  )

  list(omni=omni, pair=pair)
}

a <- check_outcome("allEC", "ALLEC")
e <- check_outcome("EEC", "EEC")

omni <- rbind(a$omni, e$omni)
pair <- rbind(a$pair, e$pair)
pair$Holm_P_6 <- p.adjust(pair$P, method="holm")

cat("\n=== MAF sensitivity omnibus ===\n")
print(omni)

cat("\n=== MAF sensitivity pairwise ===\n")
print(pair)

# Previously reported values: comparison only, not inputs to computation.
reported <- c(
  allEC_omni=0.02458479,
  EEC_omni=0.01214624,
  allEC_ENDO_ADENO_Holm=0.08779310,
  EEC_ENDO_ADENO_Holm=0.05680075
)

computed <- c(
  allEC_omni=omni$P[omni$Outcome=="allEC"],
  EEC_omni=omni$P[omni$Outcome=="EEC"],
  allEC_ENDO_ADENO_Holm=pair$Holm_P_6[
    pair$Outcome=="allEC" & pair$Contrast=="ENDO-ADENO"
  ],
  EEC_ENDO_ADENO_Holm=pair$Holm_P_6[
    pair$Outcome=="EEC" & pair$Contrast=="ENDO-ADENO"
  ]
)

cat("\n=== Comparison with previously reported values ===\n")
print(data.frame(
  Metric=names(reported),
  Reported=unname(reported),
  Computed=unname(computed),
  Absolute_difference=abs(computed-reported)
))

if (any(abs(computed-reported) > 1e-5)) {
  stop("Reported and computed results differ; investigate.")
}

cat("\nVERIFICATION PASSED\n")
