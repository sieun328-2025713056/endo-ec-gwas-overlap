# Data sources

This repository contains code and documentation for reproducing the GWAS summary-statistics workflow. Raw GWAS summary statistics, LD/reference files, and large intermediate outputs are not redistributed.

## Endometriosis and adenomyosis GWAS summary statistics

Endometriosis and adenomyosis GWAS summary statistics were obtained from Koller et al. (2026) through Zenodo (DOI `10.5281/zenodo.18983492`), subject to the provider's research-use and non-commercial terms.

The analyses use the following European-ancestry phenotype definitions:

- Overall endometriosis, using the publicly released European combined GWAS summary-statistics file excluding the 23andMe component.
- Adenomyosis.
- Endometriosis without adenomyosis.

Adenomyosis combines UK Biobank, All of Us, and FinnGen; endometriosis without adenomyosis combines UK Biobank and All of Us. The latter uses the source-defined exclusion of recorded adenomyosis and does not establish complete clinical absence of adenomyosis.

The source README describes the three SNP-level `N` fields as sums of study weights. These fields were retained using `--N-col N`; recruitment counts should not be substituted for them. Their precise conversion to effective sample size remains unresolved. The exploratory coloc value 33,460.65 is the median eligible regional `AD_N`, and `s = 0.5` is an assumption rather than the observed recruitment case fraction.

For overall endometriosis, case and control counts were not directly reported for the 23andMe-excluded public release. Approximate counts used for manuscript description were derived from the reported full European combined meta-analysis after subtracting the reported 23andMe contribution. The derivation is documented in `docs/sample_size_derivation.md`.

## Endometrial cancer GWAS summary statistics

Endometrial cancer GWAS summary statistics were obtained from O'Mara et al. (2018).

The analyses use the following datasets:

- All-histology endometrial cancer: GWAS Catalog accession `GCST006464`.
- Endometrioid endometrial cancer: GWAS Catalog accession `GCST006465`.

The total sample sizes used for preparation of the LDSC inputs were:

- All-histology endometrial cancer: N = 121,885, including 12,906 cases and 108,979 controls.
- Endometrioid endometrial cancer: N = 54,884, including 8,758 cases and 46,126 controls.

These sample sizes are also defined in `scripts/00_config.sh`.

UK Biobank contributed to allEC but was excluded from EEC because histology information was unavailable. The two cancer outcomes overlap and do not provide independent replication.

Supplementary Table S1A, supplied with the submission, records cohort definitions, provider identifiers, local aliases, and N-input handling. Its provider-metadata check was made on 23 November 2026, not on the original download date. Exact byte identity between current public downloads and the historical analysis inputs has not been established.

## Local workflow filenames

The reproducibility workflow expects the following local raw input filenames:

```text
raw/
├── adenomyosis_EUR.txt
├── endometriosis_EUR_wo_23andMe.txt
├── endometriosis_wo.adenomyosis_EUR.txt
├── ECAC_allEC.valid_2.tsv
└── ECAC_EEC.valid_2.tsv
```

These filenames reflect the local analysis environment and are provided only to document the expected workflow inputs. They should not be interpreted as canonical filenames used by the original data providers.

## Data redistribution and use restrictions

This repository does not redistribute raw GWAS summary statistics, restricted-access data, large LD/reference resources, generated `.mat` files, or large local pleioFDR/conjFDR output directories.

Users must obtain source GWAS summary statistics and reference resources from the respective original providers and comply with all applicable data-use terms and restrictions.

Users should cite the corresponding original GWAS publications when using these data.
