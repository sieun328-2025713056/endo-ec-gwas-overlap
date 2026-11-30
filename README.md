# Endometriosis, adenomyosis and endometrial cancer GWAS

Selected analysis scripts and documentation for a study of shared genetic
architecture between overall endometriosis, adenomyosis, endometriosis without
adenomyosis, and two endometrial cancer outcomes: all-histology cancer (allEC)
and endometrioid cancer (EEC).

## Verify the main statistical calculations

From the repository root, run:

```bash
python3 reproducibility/wald/verify_wald.py
```

This command requires only Python 3 and its standard library. It reads
[`core_inputs.json`](reproducibility/wald/core_inputs.json) beside the
[verification script](reproducibility/wald/verify_wald.py) and recalculates:

- Eight outcome-by-specification omnibus Wald tests from saved correlation
  vectors and sampling covariance matrices.
- Six baseline and six MAF-restricted pairwise contrasts, applying Holm
  correction separately within each six-test family.

It prints the results and comparison checks as JSON and exits with a nonzero
status if they differ from the archived reference P values beyond their
displayed rounding. The two files are unchanged copies from
`EJHG_Wald_Reproducibility_Data_20261123.zip`, supplied with the manuscript's
Supplementary Information.

This verifies downstream calculations from saved estimates. It does not
regenerate the original GWAS, LDSC estimates or colocalization inputs.

## Analysis hierarchy and principal results

| Level | Analysis and interpretation |
|---|---|
| Primary | Outcome-specific four-trait LDSC and GenomicSEM `rgmodel()` provide the three phenotype–cancer correlations and their sampling covariance. Two omnibus tests assess equality across phenotypes, with a Bonferroni threshold of P < 0.025. Six separately estimated bivariate LDSC correlations provide descriptive context. |
| Follow-up to primary inference | Six covariance-aware pairwise contrasts use Holm correction. Sensitivity analyses vary the jackknife block count (100/200/400) and restrict the overall-endometriosis input to MAF ≥ 0.05. |
| Secondary | Six matched conjFDR analyses identify lead-SNP records, which are grouped by coordinates and described by detection and allele-aligned direction. |
| Exploratory | A recurrently detected chromosome 12 region near *SSPN*–*BHLHE41* is examined with colocalization and GTEx V10 eQTL annotation. |

The baseline omnibus P values were 0.016945159 (allEC) and 0.008097669 (EEC).
The EEC overall-endometriosis–adenomyosis contrast had Holm-adjusted
P = 0.03626443 at baseline and P = 0.05680075 after the MAF restriction.
The overall-endometriosis univariate LDSC intercept was 0.7672 (SE = 0.0098);
its cause remains unresolved.

The secondary analysis yielded 92 lead-SNP records in 45 coordinate-grouped
regions, including 22 detected in multiple comparisons. Repeated detection
across dependent comparisons is descriptive. Candidate annotations include
*WNT4*, *SKAP1*, *LINC02912* (formerly *TMEM75*) and *PVT1* at 8q24.21,
and *SSPN*–*BHLHE41* on chromosome 12. These are not confirmed causal genes.

## Data and accompanying materials

Endometriosis and adenomyosis summary statistics were obtained from the
[source GWAS resource](https://doi.org/10.5281/zenodo.18983492); the overall
endometriosis input excluded 23andMe. Endometrial cancer inputs correspond to
[GCST006464](https://www.ebi.ac.uk/gwas/studies/GCST006464) and
[GCST006465](https://www.ebi.ac.uk/gwas/studies/GCST006465).
See [data sources](docs/data_sources.md) for cohort and sample-size details.

The manuscript's Supplementary Information supplies 15 result TSVs, the
variant nomenclature TSV (Table S5), and the complete downstream Wald archive,
including saved model objects. The submission also includes the figures and
variant-nomenclature validation records. These materials are not duplicated
in this repository.

Source GWAS summary statistics and large reference resources must be obtained
from their providers under the applicable access and use conditions.

## Other workflow scripts

The [code inventory](docs/code_inventory.md) describes the selected upstream
scripts, required inputs and validation status. They include LDSC processing,
conjFDR input preparation and grouping, saved-model R calculations, exploratory
colocalization and GTEx queries. Small previously released GTEx outputs remain
under `results/reproduced_gtex/`.

These components do not form a complete one-command upstream pipeline. In
particular, source statistics, reference resources and some intermediate
four-trait LDSC inputs are not included. R scripts 13 and 15 require
GenomicSEM 0.0.5 and lavaan 0.6-19; their package-selection guards were
statically reviewed, not rerun here. The original analysis and later saved-model
verification history are distinguished in the documentation.

## Documentation

- [Code inventory and input requirements](docs/code_inventory.md)
- [Data sources](docs/data_sources.md)
- [Output tables and Supplement mapping](docs/final_output_tables.md)
- [Reproducibility scope](docs/reproducibility_notes.md)
- [MAF sensitivity verification history](docs/maf05_rgmodel_validation.md)
- [Sample-size derivation](docs/sample_size_derivation.md)
- [Interpretation limits](docs/interpretation_limits.md)

Please cite the original data providers and the associated manuscript when
available. Questions about the study should be directed to its corresponding
author.
