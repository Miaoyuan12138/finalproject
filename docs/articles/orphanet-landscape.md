# Rare-disease landscape: prevalence, onset, inheritance, and missingness

## Abstract

Rare diseases are not only uncommon; the amount of structured
information about them is also uneven. Using Orphadata epidemiology,
natural-history and gene-association products, I integrated 7,912 unique
ORPHA-coded entries. In the December 2026 local snapshot, 4,759 (60.1%)
had an interpretable point-prevalence category and 4,245 (53.7%) had at
least one documented gene association. Among entries with a classified
prevalence, 3,754 (78.9%) were in the rarest category, below one per
million. These findings show substantial information gaps and motivate
an analysis of genetic evidence in ClinVar. Prevalence and annotation
coverage describe the available knowledge base, not a representative
sample of patients.

Orphanet was built specifically to improve the visibility and
interoperability of rare diseases, and ORPHAcodes provide a stable
identifier around which multiple information sources can be joined
([Rath et al. 2012](#ref-rath2012orphanet)).

Code

``` r

source("../R/project_helpers.R")
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

disease <- build_disease_table()
```

## Data provenance

The analysis uses three freely available Orphadata Science products:
epidemiology (`en_product9_prev.xml`), natural history
(`en_product9_ages.xml`), and genes associated with rare diseases
(`en_product6.xml`). The source files are downloaded directly from
Orphadata and cached locally. The unit of analysis is the ORPHA-coded
disease. The full landscape includes records with and without documented
gene associations; comparisons specifically concerning genetic diseases
use the subset with at least one documented Orphanet-associated gene.
This is an operational definition, not proof that other diseases are
non-genetic.

Code

``` r

coverage <- disease |>
  summarise(
    diseases = n(),
    prevalence = mean(!is.na(prev_rank)),
    onset = mean(!is.na(age_onset)),
    inheritance = mean(!is.na(inheritance)),
    genes = mean(n_orphanet_genes > 0)
  ) |>
  pivot_longer(-diseases, names_to = "field", values_to = "coverage")
coverage
```

    # A tibble: 4 × 3
      diseases field       coverage
         <int> <chr>          <dbl>
    1     7912 prevalence     0.601
    2     7912 onset          0.889
    3     7912 inheritance    0.869
    4     7912 genes          0.537

Code

``` r

ggplot(coverage, aes(x = reorder(field, coverage), y = coverage)) +
  geom_col() +
  coord_flip() +
  scale_y_continuous(labels = percent_format()) +
  labs(x = NULL, y = "Share of diseases with information",
       title = "Coverage is uneven across rare-disease attributes") +
  theme_minimal(base_size = 12)
```

![](orphanet-landscape_files/figure-html/unnamed-chunk-3-1.png)

## Prevalence categories

Orphadata reports multiple epidemiologic measures that are not
interchangeable. I restrict the analysis to point prevalence records
with one of six interpretable categories; incidence, birth prevalence,
case/family counts and unknown categories do not qualify. Where a
worldwide record exists, I prioritize it over other geographic records.
If several distinct categories remain, I use the lower middle observed
category and flag disagreements. This is an ordinal summary, not a
precise global prevalence estimate.

Code

``` r

prev_dist <- disease |>
  filter(!is.na(prevalence_class)) |>
  count(prevalence_class, sort = TRUE)
prev_dist
```

    # A tibble: 6 × 2
      prevalence_class     n
      <chr>            <int>
    1 <1 / 1 000 000    3754
    2 1-9 / 100 000      450
    3 1-9 / 1 000 000    314
    4 1-5 / 10 000       224
    5 >1 / 1000           11
    6 6-9 / 10 000         6

Code

``` r

ggplot(prev_dist, aes(x = reorder(prevalence_class, n), y = n)) +
  geom_col() + coord_flip() +
  labs(x = NULL, y = "Number of diseases",
       title = "Reported prevalence categories in Orphadata") +
  theme_minimal(base_size = 12)
```

![](orphanet-landscape_files/figure-html/unnamed-chunk-5-1.png)

Code

``` r

disease |>
  summarise(n = n(), known_point_prevalence = sum(!is.na(prev_rank)),
            missing_point_prevalence = sum(is.na(prev_rank)),
            conflicting_categories = sum(n_prevalence_classes > 1),
            with_documented_genes = sum(n_orphanet_genes > 0))
```

    # A tibble: 1 × 5
          n known_point_prevalence missing_point_prevalence conflicting_categories
      <int>                  <int>                    <int>                  <int>
    1  7912                   4759                     3153                    137
    # ℹ 1 more variable: with_documented_genes <int>

In the analyzed snapshot, 3,153 entries lacked a classified
point-prevalence category. Of the 4,759 classified entries, 137 had more
than one distinct eligible category after geographic prioritization. The
distribution is concentrated in the rarest category, so treating
prevalence as an evenly distributed continuous exposure would be
misleading.

## Age of onset and inheritance

Age of onset is stored as broad natural-history intervals. Many
disorders also have more than one inheritance annotation. I keep these
fields as descriptive categories instead of translating them into
artificial exact ages.

Code

``` r

onset <- disease |>
  filter(!is.na(age_onset)) |>
  count(age_onset, sort = TRUE) |>
  slice_head(n = 15)

ggplot(onset, aes(x = reorder(age_onset, n), y = n)) +
  geom_col() + coord_flip() +
  labs(x = NULL, y = "Diseases", title = "Most common age-of-onset annotations") +
  theme_minimal(base_size = 12)
```

![](orphanet-landscape_files/figure-html/unnamed-chunk-7-1.png)

Code

``` r

inheritance <- disease |>
  filter(!is.na(inheritance)) |>
  count(inheritance, sort = TRUE) |>
  slice_head(n = 15)
inheritance
```

    # A tibble: 15 × 2
       inheritance                                                     n
       <chr>                                                       <int>
     1 Autosomal recessive                                          2223
     2 Not applicable                                               1594
     3 Autosomal dominant                                           1421
     4 Unknown                                                       304
     5 Autosomal dominant; Autosomal recessive                       259
     6 X-linked recessive                                            259
     7 Autosomal dominant; Not applicable                            151
     8 Multigenic/multifactorial                                      90
     9 Multigenic/multifactorial; Not applicable                      88
    10 Not applicable; Unknown                                        86
    11 X-linked dominant                                              60
    12 Autosomal dominant; Autosomal recessive; X-linked recessive    47
    13 Autosomal dominant; Autosomal recessive; Not applicable        37
    14 Autosomal recessive; X-linked recessive                        28
    15 Autosomal recessive; Not applicable                            22

## Does prevalence vary by age of onset among genetically annotated diseases?

I compare prevalence categories across the most common recorded onset
annotations. Combined annotations remain separate rather than being
assigned to a single age. This analysis is descriptive and restricted to
diseases with both fields and at least one Orphanet-associated gene.

Code

``` r

onset_dat <- disease |>
  filter(n_orphanet_genes > 0, !is.na(prev_rank), !is.na(age_onset),
         !grepl("unknown|not yet documented", age_onset, ignore.case = TRUE))
common_onset <- onset_dat |> count(age_onset, sort = TRUE) |> slice_head(n = 8)
onset_summary <- onset_dat |>
  semi_join(common_onset, by = "age_onset") |>
  count(age_onset, prev_rank) |>
  group_by(age_onset) |>
  mutate(proportion = n / sum(n)) |>
  ungroup()
common_onset
```

    # A tibble: 8 × 2
      age_onset               n
      <chr>               <int>
    1 Infancy; Neonatal     727
    2 Childhood             297
    3 Neonatal              221
    4 Antenatal; Neonatal   209
    5 Adult                 189
    6 Infancy               177
    7 All ages              154
    8 Childhood; Infancy    145

Code

``` r

ggplot(onset_summary, aes(x = age_onset, y = proportion, fill = factor(prev_rank))) +
  geom_col() + coord_flip() + scale_y_continuous(labels = percent_format()) +
  labs(x = NULL, y = "Within-onset proportion", fill = "Prevalence rank",
       title = "Point prevalence categories across common onset annotations") +
  theme_minimal(base_size = 12)
```

![](orphanet-landscape_files/figure-html/unnamed-chunk-9-1.png)

## Do better documented diseases also have more known genes?

A useful diagnostic is whether epidemiologic documentation and genetic
documentation move together. This is not a causal analysis: both can be
influenced by disease recognition, testing availability, and research
interest.

Code

``` r

disease |>
  mutate(has_prevalence = !is.na(prevalence_class),
         has_onset = !is.na(age_onset)) |>
  group_by(has_prevalence, has_onset) |>
  summarise(n = n(), median_genes = median(n_orphanet_genes), .groups = "drop")
```

    # A tibble: 4 × 4
      has_prevalence has_onset     n median_genes
      <lgl>          <lgl>     <int>        <dbl>
    1 FALSE          FALSE       795            1
    2 FALSE          TRUE       2358            0
    3 TRUE           FALSE        85            0
    4 TRUE           TRUE       4674            1

Code

``` r

ggplot(filter(disease, !is.na(prev_rank)), aes(x = factor(prev_rank), y = n_orphanet_genes)) +
  geom_boxplot(outlier.alpha = .15) +
  scale_y_continuous(trans = "log1p") +
  labs(x = "Ordered prevalence category (rarer to more common)",
       y = "Number of Orphanet-associated genes (log1p scale)",
       title = "Genetic annotation varies across prevalence groups") +
  theme_minimal(base_size = 12)
```

![](orphanet-landscape_files/figure-html/unnamed-chunk-11-1.png)

## What missingness means here

Missingness is not automatically evidence that a disease lacks a
feature. A missing prevalence estimate can mean that epidemiologic
evidence is insufficient; a zero gene count can mean that no gene
association is represented in this Orphadata product, not that the
disease is certainly non-genetic. The most defensible interpretation is
therefore about **documented knowledge**, not the underlying biology
alone.

This distinction motivates the second analysis: ClinVar record counts
are used as an outcome describing the amount of submitted genetic
evidence, while explicitly avoiding the interpretation that more records
necessarily mean a biologically more complex disease.

## Takeaway

The Orphanet landscape establishes the core problem for this project:
almost two in five entries lack a classified point-prevalence estimate,
and nearly half lack a documented gene association in the selected
product. The onset and inheritance comparisons describe recorded
annotations rather than patient-level natural history. Because
complete-case analyses select a better-documented subset, the next
vignette reports the linkage and regression denominators explicitly. The
numerical narrative reflects the December 2026 local snapshot; the
tables and figures are recomputed when this article is rendered.

Rath, Ana, Annie Olry, Ferdinand Dhombres, Mary M Brandt, Bruno Urbero,
and Segolene Ayme. 2012. “Representation of Rare Diseases in Health
Information Systems: The Orphanet Approach to Serve a Wide Range of End
Users.” *Human Mutation* 33 (5): 803–8.
<https://doi.org/10.1002/humu.22078>.
