# Data acquisition

The project does not commit large upstream biomedical data files. During rendering,
`R/project_helpers.R` downloads and caches:

- Orphadata epidemiology: `en_product9_prev.xml`
- Orphadata natural history: `en_product9_ages.xml`
- Orphadata genes: `en_product6.xml`
- Orphadata disease cross-references: `en_product1.xml`
- NCBI ClinVar: `variant_summary.txt.gz`

Cached files are stored under `data-raw/cache/` and ignored by git. This keeps the
repository small while making provenance explicit and reproducible.
