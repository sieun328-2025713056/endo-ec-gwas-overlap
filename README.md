# Endometriosis, adenomyosis and endometrial cancer GWAS

Analysis scripts for comparing genetic correlations with all-histology and
endometrioid endometrial cancer across overall endometriosis, adenomyosis,
and endometriosis without adenomyosis.

## Verify Wald calculations

From the repository root, run:

```bash
python3 reproducibility/wald/verify_wald.py
```

Requires Python 3 with no additional packages. The script reads
[`core_inputs.json`](reproducibility/wald/core_inputs.json), recalculates omnibus
Wald tests and pairwise contrasts from stored correlation estimates and sampling
covariance matrices, and checks them against the reference results.

This command verifies calculations from saved estimates. Upstream analyses
require source GWAS summary statistics, reference resources, and intermediate
inputs that are not included in this repository.

## Documentation

- [Analysis scripts and input requirements](docs/code_inventory.md)
- [Data sources and access](docs/data_sources.md)
- [Reproducibility scope](docs/reproducibility_notes.md)
