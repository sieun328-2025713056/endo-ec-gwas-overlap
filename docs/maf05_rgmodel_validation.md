# ENDO-only MAF sensitivity: GenomicSEM validation

Validation date: 2026-11-09

The sections through "Software and limitations" describe the 9 November validation. Later preserved verification and the current script environment are documented separately below.

## Analysis definition

Only the overall-endometriosis LDSC input was replaced with
the MAF-filtered summary statistics.

The adenomyosis, endometriosis-without-adenomyosis,
and endometrial cancer inputs were unchanged.

LDSC munging used `--maf-min 0.05`.
The ENDO munged dataset contained 1,064,328 retained SNPs.

## Existing LDSC inputs

- `results/maf05/ldsc_allEC_4trait.rds`
- `results/maf05/ldsc_EEC_4trait.rds`

These paths are relative to the original GenomicSEM analysis directory.

## Verification script

`scripts/15_maf05_rgmodel_verification.R`

This script was newly prepared for reproducibility validation.
It is not claimed to be the original execution script.

It reads existing LDSC RDS files, computes rgmodel results,
performs covariance-aware omnibus and pairwise Wald tests,
and applies Holm correction jointly across six pairwise tests.

No GWAS munging or LDSC rerun is performed.

## Verified results

| Outcome | Omnibus ChiSq(2) | Omnibus P | ENDO-ADENO Holm P |
|---|---:|---:|---:|
| allEC | 7.411255 | 0.02458479 | 0.08779310 |
| EEC | 8.821470 | 0.01214624 | 0.05680075 |

All four values matched the previously reported values
within an absolute tolerance of 1e-5.

Verification status: PASSED.

## Interpretation

Both omnibus tests met the primary two-outcome
Bonferroni threshold of P < 0.025.

No individual pairwise contrast survived Holm correction
across all six comparisons in this sensitivity analysis.

The allEC omnibus result was close to the threshold.
This sensitivity analysis does not resolve the
overall-endometriosis LDSC intercept deflation.

## Software and limitations

Observed software:

- GenomicSEM 0.0.5
- lavaan 0.6-19

The 9 November record reported 23 startup warnings without
a classified log of their individual messages.

The verification confirms the downstream calculations
from saved LDSC RDS files, not the correctness of
the original GWAS or LD reference resources.

## Preserved verification on 23 November 2026

The two MAF `rgmodel` objects were re-created from stored LDSC objects using R 4.3.3, GenomicSEM 0.0.5, and lavaan 0.6-19 on Ubuntu 24.04.4. The GenomicSEM commit for that verification was `da95d431a4709693d07eae55e172ade55526948b`; it does not establish the commit used to generate the original historical objects.

The supplementary Wald archive preserves six original baseline/block model objects, the two stored MAF LDSC inputs, and the two re-created MAF model objects. Eight correlation vectors and their sampling covariance matrices reproduced eight omnibus results and twelve baseline/MAF contrasts within the reported precision. Baseline and MAF each use a separate Holm family of six contrasts.

All 23 warnings captured in this later run were namespace import-replacement messages. None concerned convergence, nonpositive matrices, smoothing, or invalid standard errors. This classification applies to the captured 23 November messages and does not establish the individual earlier-run warnings.

No original GWAS munging or LDSC estimation was rerun for that verification. The full archive is supplied with the submission Supplement. The repository's `reproducibility/wald/verify_wald.py` and adjacent `core_inputs.json` provide the same downstream matrix calculation without RDS decoding.

## Current package-selection guards

Scripts 13 and 15 accept separate `GSEM_LIB` and `LAVAAN_LIB` roots containing the package directories. They require GenomicSEM 0.0.5 and lavaan 0.6-19, load lavaan first, print loaded versions and paths, and stop on a mismatch before reading model inputs. They do not install packages or constitute a complete dependency lockfile.

The calculation bodies are unchanged. The added guards were statically reviewed but were not parsed or executed in R because Rscript was unavailable. Earlier successful calculations should not be described as execution of these edited copies.

To verify from the two stored MAF LDSC objects in the supplementary archive, run from the repository root in a fresh R process:

```bash
RUN_MAF05_VERIFICATION=1 \
GSEM_LIB=/path/to/library_with_GenomicSEM \
LAVAAN_LIB=/path/to/library_with_lavaan \
MAF_LDSC_DIR=/path/to/EJHG_Wald_Reproducibility_Data_20261123/Source_Objects \
Rscript --vanilla scripts/15_maf05_rgmodel_verification.R
```

Explicit library roots take precedence. Otherwise script 15 uses current R library paths; script 13 also retains the historical `~/R/gsem019` fallback when present. Script 13 needs separate block-specific LDSC objects that are not supplied by the supplementary archive. Its fitted block `rgmodel` objects are not substitutes for those inputs.
