# Data Gaps in Rare Genetic Diseases

**Miaoyuan Wen · BST260 Final Project · Fall 2026**

Rare diseases are uncommon, but the amount of biomedical information
available about them is also uneven. This project integrates
[Orphadata](https://www.orphadata.com/) with [NCBI
ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) to ask which diseases
are better documented and whether disease prevalence is associated with
the amount of available genetic evidence. The first analysis examines
prevalence, age of onset, inheritance and gene annotations; the second
uses OMIM cross-references to connect disease-level information to
submitted pathogenic and likely pathogenic allele records.

## Main findings

![Point prevalence and ClinVar linkage coverage across 7,912 Orphanet
entries](reference/figures/evidence-coverage.png)

Point prevalence and ClinVar linkage coverage across 7,912 Orphanet
entries

In the December 2026 local data snapshot, 3,153 of 7,912 entries (39.9%)
lacked a classified point-prevalence estimate, and 2,963 (37.4%) could
not be mapped through the selected OMIM identifiers. Among the 4,949
mapped entries, the median number of matched pathogenic or likely
pathogenic alleles was 14, while the mean was 80.87, indicating
substantial heterogeneity.

In the regression cohort of 2,647 genetically annotated, OMIM-mapped
entries with known prevalence rank, each one-category increase in
prevalence was associated with **31% more expected matched alleles**
(quasi-Poisson count ratio 1.31, 95% CI 1.18–1.45), adjusting for
log(1 + known gene count). The corresponding logistic model did not
provide clear evidence of a positive association with having any matched
allele (odds ratio 0.815, p = 0.0642). Extreme overdispersion and
residual outliers underscore that neither prevalence nor known gene
count fully describes the amount of available evidence.

These are associations in the documented knowledge base, not causal
effects or evidence that particular diseases are neglected. Missing
mappings are not zero counts, and pathogenic allele counts are not
measurements of disease severity or complexity.

## Explore the project

- [Rare-disease
  landscape](https://miaoyuan12138.github.io/finalproject/articles/orphanet-landscape.html):
  epidemiology, onset, inheritance, gene annotations and missingness.
- [Genetic evidence
  gaps](https://miaoyuan12138.github.io/finalproject/articles/clinvar-gaps.html):
  OMIM linkage, count models, binary outcome comparison and unusual
  disease profiles.
- [Original
  proposal](https://miaoyuan12138.github.io/finalproject/articles/proposal.html):
  motivation and planned research questions.

## Sources and reproducibility

The analysis uses Orphadata’s epidemiology, natural history,
gene-association and cross-reference XML products, and ClinVar’s
tab-delimited variant summary. Useful background: [Rath et al. (2012),
Orphanet](https://doi.org/10.1002/humu.22078), and [Landrum et
al. (2014), ClinVar](https://doi.org/10.1093/nar/gkt1113). The articles
include bibliographies and expandable R code.

``` r

install.packages(c("pkgdown", "quarto", "xml2", "dplyr", "tidyr", "stringr",
                   "purrr", "ggplot2", "readr", "data.table", "broom",
                   "scales", "tibble", "R.utils"))
pkgdown::build_site()
```

Run from the repository root with Quarto installed. Raw files and
processed caches are stored under `vignettes/data-raw/cache/` and
excluded from Git. The first run downloads public data; later runs reuse
the cache. The reported numbers and homepage figure reflect the author’s
December 2026 local snapshot; newer upstream releases may change the
results. The articles recompute their tables and plots from the cached
data. The homepage graphic summarizes the observed counts reported in
the articles.

## AI assistance

AI tools (ChatGPT) were used to brainstorm research ideas, assist with
complex R code, troubleshoot technical issues, and refine the
presentation of results. I ran the analyses locally, reviewed the
outputs, and checked the statistical results and interpretations.
