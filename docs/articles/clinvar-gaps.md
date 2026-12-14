# Genetic evidence gaps: linking Orphanet with ClinVar

## Abstract

This analysis asks whether more prevalent rare diseases also have more
pathogenic or likely pathogenic alleles documented in ClinVar. Of 7,912
Orphanet entries, 4,949 had an eligible OMIM mapping and 3,966 of those
had at least one matched allele. Among 2,647 entries with documented
genes, classified point prevalence and OMIM linkage, a quasi-Poisson
model estimated a count ratio of 1.31 per prevalence-category increase
(95% CI 1.18–1.45), adjusting for log-transformed gene count. In
contrast, the logistic model for the presence of any matched allele did
not show clear evidence of a positive association (odds ratio 0.815, p =
0.064). The results distinguish the amount of documented evidence from
its presence and highlight the limitations of interpreting database
coverage as biological knowledge or research attention. All numerical
statements refer to the December 2026 local snapshot.

ClinVar is a public archive of submitted interpretations of
relationships between human variants and phenotypes ([Landrum et al.
2014](#ref-landrum2014clinvar), [2018](#ref-landrum2018clinvar)).
Because interpretations are contributed by laboratories and expert
groups, the database is especially useful for studying the structure of
documented evidence, but its counts should not be treated as an unbiased
sample of all disease-causing variation.

Code

``` r

source("../R/project_helpers.R")
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(scales)
library(broom)

disease <- build_disease_table()
xref <- parse_crossrefs()
cv <- load_clinvar_pathogenic()
linked <- link_clinvar(disease, xref, cv)
```

## Linking disease identifiers

Disease names differ across databases, so exact string matching would
create avoidable errors. I use standardized OMIM cross-references from
Orphadata as the main bridge. A disease may have multiple OMIM
identifiers, and several ORPHAcodes can occasionally map into related
external concepts; the linkage diagnostics are therefore reported
explicitly.

Code

``` r

linkage <- linked |>
  summarise(total = n(), with_omim = sum(n_omim_ids > 0),
            with_omim_and_hit = sum(n_pathogenic_variants > 0, na.rm = TRUE),
            with_omim_no_hit = sum(n_pathogenic_variants == 0, na.rm = TRUE),
            without_omim = sum(n_omim_ids == 0))
linkage
```

    # A tibble: 1 × 5
      total with_omim with_omim_and_hit with_omim_no_hit without_omim
      <int>     <int>             <int>            <int>        <int>
    1  7912      4949              3966              983         2963

The unit counted is a distinct ClinVar allele identifier, not a
submission, and alleles linked through multiple OMIM identifiers are
counted only once per ORPHA code. I restrict the summary to GRCh38
records with aggregate germline classifications of pathogenic, likely
pathogenic or pathogenic/likely pathogenic. The variant summary is not a
condition-specific assertion table, so an allele’s aggregate
classification is a proxy for evidence, not proof that it is pathogenic
for every listed phenotype. OMIM cross-references can also differ in
concept granularity. Diseases without an OMIM mapping have an unknown
count, not zero; mapped diseases with no matching allele have zero
observed matches under this method.

The filtered ClinVar input contains 239,528 GRCh38 rows with an eligible
germline classification and a numeric OMIM identifier. This is a row
count, not the number of distinct alleles or the size of all ClinVar.
Among mapped ORPHA entries, 983 have zero matches; 2,963 unmapped
entries are excluded from count summaries because their counts are
unknown under this linkage strategy.

## The evidence distribution is highly skewed

If biomedical attention were distributed evenly, disease-level ClinVar
counts would be relatively similar after accounting for disease
characteristics. Instead, the first thing to inspect is the
concentration of evidence and the long right tail.

Code

``` r

summary(linked$n_pathogenic_variants[linked$n_omim_ids > 0])
```

        Min.  1st Qu.   Median     Mean  3rd Qu.     Max.
        0.00     2.00    14.00    80.87    57.00 12620.00 

Code

``` r

ggplot(filter(linked, n_omim_ids > 0), aes(x = n_pathogenic_variants)) +
  geom_histogram(bins = 60) +
  scale_x_continuous(trans = "log1p") +
  labs(x = "Pathogenic/likely pathogenic variants (log1p scale)",
       y = "Diseases", title = "ClinVar evidence is concentrated in a subset of diseases") +
  theme_minimal(base_size = 12)
```

![](clinvar-gaps_files/figure-html/unnamed-chunk-4-1.png)

In this snapshot, the median count among mapped entries was 14, compared
with a mean of 80.87 and a maximum of 12,620. The difference between
median and mean indicates a long right tail, motivating explicit model
diagnostics.

## Prevalence and documented genetic evidence

The primary question is whether a more common rare disease tends to have
more ClinVar evidence. Prevalence is ordinal because Orphadata
frequently provides a category rather than a point estimate.

Code

``` r

model_dat <- linked |>
  filter(n_omim_ids > 0, n_orphanet_genes > 0, !is.na(prev_rank)) |>
  mutate(log_genes = log1p(n_orphanet_genes))

nrow(model_dat)
```

    [1] 2647

Code

``` r

stopifnot(nrow(model_dat) > 10, length(unique(model_dat$prev_rank)) > 1,
          any(model_dat$n_pathogenic_variants > 0))

m_pois <- glm(n_pathogenic_variants ~ prev_rank + log_genes,
              family = poisson(), data = model_dat)

dispersion <- sum(residuals(m_pois, type = "pearson")^2) / df.residual(m_pois)
dispersion
```

    [1] 453.165

The primary analytic cohort includes diseases with a documented Orphanet
gene association, a known point-prevalence rank, and at least one OMIM
cross-reference. This selection can introduce bias. A one-rank increase
is treated as an ordinal step, not an equal absolute prevalence
increase. A Poisson model assumes the conditional variance is
approximately equal to the conditional mean. Disease-level database
counts are often overdispersed, so I use the dispersion statistic as a
diagnostic rather than automatically trusting the Poisson standard
errors.

Code

``` r

# Quasi-Poisson retains the mean model and adjusts uncertainty for dispersion.
m_quasi <- glm(n_pathogenic_variants ~ prev_rank + log_genes,
               family = quasipoisson(), data = model_dat)
coef_table <- broom::tidy(m_quasi) |>
  mutate(rate_ratio = exp(estimate),
         lower_95 = exp(estimate - qt(.975, df.residual(m_quasi)) * std.error),
         upper_95 = exp(estimate + qt(.975, df.residual(m_quasi)) * std.error)) |>
  select(term, rate_ratio, lower_95, upper_95, p.value)
coef_table
```

    # A tibble: 3 × 5
      term        rate_ratio lower_95 upper_95   p.value
      <chr>            <dbl>    <dbl>    <dbl>     <dbl>
    1 (Intercept)      16.2     13.5     19.5  7.46e-166
    2 prev_rank         1.31     1.18     1.45 2.75e-  7
    3 log_genes         2.76     2.46     3.11 9.54e- 62

Code

``` r

ggplot(model_dat, aes(x = prev_rank, y = n_pathogenic_variants,
                      size = n_orphanet_genes)) +
  geom_jitter(width = .12, alpha = .35) +
  scale_y_continuous(trans = "log1p") +
  scale_size_continuous(range = c(1, 7)) +
  labs(x = "Ordered prevalence category (rarer to more common)",
       y = "Pathogenic/likely pathogenic variants (log1p)",
       size = "Known genes",
       title = "Prevalence, gene count, and ClinVar evidence") +
  theme_minimal(base_size = 12)
```

![](clinvar-gaps_files/figure-html/unnamed-chunk-7-1.png)

The ordinary Poisson model had a Pearson dispersion statistic of 453.17,
indicating very substantial overdispersion. In the quasi-Poisson model,
the estimated count ratio for prevalence rank was 1.31 (95% CI
1.18–1.45, p = 2.75 × 10^-7). For a one-unit increase in log(1 + known
gene count), the corresponding estimate was 2.76. These estimates
describe conditional associations, not causal effects. The cohort is
heavily concentrated in the rarest category (2,174 of 2,647); only four
entries occupy ranks five and six combined. Thus the single rank slope
is an exploratory trend, not a precise comparison of every prevalence
category. Quasi-Poisson adjusts uncertainty for dispersion but does not
correct mean-model misspecification, influential observations or
dependence between overlapping disease concepts.

## Which diseases are unusual?

The scientifically interesting cases are not only the diseases with the
most variants. I also look for diseases whose observed evidence is much
larger or smaller than predicted by prevalence and the number of
Orphanet-associated genes.

Code

``` r

model_dat <- model_dat |>
  mutate(expected = predict(m_pois, type = "response"),
         pearson_resid = residuals(m_pois, type = "pearson"))

under <- model_dat |>
  arrange(pearson_resid) |>
  select(disease, prevalence_class, n_orphanet_genes,
         n_pathogenic_variants, expected, pearson_resid) |>
  slice_head(n = 15)

over <- model_dat |>
  arrange(desc(pearson_resid)) |>
  select(disease, prevalence_class, n_orphanet_genes,
         n_pathogenic_variants, expected, pearson_resid) |>
  slice_head(n = 15)
under
```

    # A tibble: 15 × 6
       disease      prevalence_class n_orphanet_genes n_pathogenic_variants expected
       <chr>        <chr>                       <int>                 <int>    <dbl>
     1 Systemic lu… 1-5 / 10 000                   30                    10    1558.
     2 Brugada syn… 1-5 / 10 000                   22                   137    1150.
     3 Behçet dise… 1-5 / 10 000                   15                     5     795.
     4 Williams sy… 1-9 / 100 000                  18                    10     724.
     5 Amyotrophic… 1-9 / 100 000                  33                   363    1309.
     6 Hirschsprun… 1-5 / 10 000                   14                    47     745.
     7 1p36 deleti… 1-5 / 10 000                   13                    47     694.
     8 Seckel synd… 1-5 / 10 000                   15                   114     795.
     9 Isolated co… 1-5 / 10 000                   13                    78     694.
    10 B-cell chro… 1-5 / 10 000                   10                     3     543.
    11 Semilobar h… 1-9 / 100 000                  18                   111     724.
    12 Cleft lip/p… 1-5 / 10 000                   13                    98     694.
    13 Chromosome … 1-5 / 10 000                    9                     4     493.
    14 Diamond-Bla… 1-9 / 1 000 000                26                   173     792.
    15 Alobar holo… 1-9 / 100 000                  17                   111     686.
    # ℹ 1 more variable: pearson_resid <dbl>

Code

``` r

over
```

    # A tibble: 15 × 6
       disease      prevalence_class n_orphanet_genes n_pathogenic_variants expected
       <chr>        <chr>                       <int>                 <int>    <dbl>
     1 Titin-relat… <1 / 1 000 000                  1                  4051     42.9
     2 Ataxia-tela… 1-9 / 1 000 000                 1                  2515     56.1
     3 Familial ad… 1-9 / 100 000                   1                  2864     73.4
     4 Autosomal r… <1 / 1 000 000                  1                  1761     42.9
     5 Intermediat… <1 / 1 000 000                  4                  1985    109.
     6 Severe cong… <1 / 1 000 000                  5                  2056    131.
     7 Duchenne mu… 1-9 / 100 000                   2                  1831    111.
     8 Fabry disea… 1-9 / 1 000 000                 1                  1155     56.1
     9 Childhood-o… <1 / 1 000 000                  7                  2014    176.
    10 Tuberous sc… 1-9 / 100 000                   3                  1745    148.
    11 Homozygous … 1-9 / 1 000 000                 6                  1929    201.
    12 Alström syn… 1-9 / 1 000 000                 1                   931     56.1
    13 Typical nem… 1-9 / 100 000                   6                  2022    262.
    14 X-linked Al… 1-9 / 100 000                   1                   949     73.4
    15 Wilson dise… 1-9 / 100 000                   1                   868     73.4
    # ℹ 1 more variable: pearson_resid <dbl>

These outliers are hypotheses, not verdicts. A disease with fewer
ClinVar variants than expected may have limited testing, a different
variant architecture, weak identifier linkage, or less submission
activity. A disease with many more variants than expected may have
extensive clinical testing, substantial allelic heterogeneity, or
unusually strong research attention.

For example, titin-related limb-girdle muscular dystrophy R10 had 4,051
matched alleles compared with about 43 predicted by the fitted mean
model, while systemic lupus erythematosus had 10 compared with about
1,558 predicted. These discrepancies are useful for investigating the
model and the linkage, but they cannot rank actual research neglect. In
particular, multifactorial conditions such as systemic lupus
erythematosus and disorders with structural or complex genetic
mechanisms may not be well represented by this germline allele-count
outcome. The raw Poisson residuals are descriptive rankings, not
calibrated outlier tests under such extreme overdispersion.

## Sensitivity analysis: presence versus amount of evidence

A second outcome asks a simpler question: does a disease have any
pathogenic/likely pathogenic ClinVar variant after linkage? This avoids
letting a few extremely high-count diseases dominate the result.

Code

``` r

model_dat <- model_dat |>
  mutate(any_clinvar = n_pathogenic_variants > 0)

m_logit <- glm(any_clinvar ~ prev_rank + log_genes,
               family = binomial(), data = model_dat)
broom::tidy(m_logit) |>
  mutate(odds_ratio = exp(estimate), lower_95 = exp(estimate - 1.96 * std.error),
         upper_95 = exp(estimate + 1.96 * std.error)) |>
  select(term, odds_ratio, lower_95, upper_95, p.value)
```

    # A tibble: 3 × 5
      term        odds_ratio lower_95 upper_95  p.value
      <chr>            <dbl>    <dbl>    <dbl>    <dbl>
    1 (Intercept)     17.5     11.3      27.1  6.96e-38
    2 prev_rank        0.815    0.657     1.01 6.42e- 2
    3 log_genes        1.38     0.853     2.24 1.89e- 1

The logistic prevalence coefficient corresponds to an odds ratio of
0.815 (p = 0.0642), with an interval spanning one. The data therefore do
not establish a positive association with having at least one matched
allele, despite the positive count-model association. This is a
complementary outcome, not a test of the same parameter; in particular,
it does not show that higher prevalence causes additional documentation
among diseases already represented in ClinVar.

## Limitations

There are four important limitations. First, Orphanet prevalence
estimates are heterogeneous across populations and are frequently
categorical. Second, ClinVar is a submission archive rather than a
population sample, and classifications can change over time. Third,
OMIM-based linkage does not capture every valid disease relationship and
may fail when concepts differ in granularity. Fourth, the number of
pathogenic variants is affected by testing intensity, gene size, allelic
heterogeneity, historical attention, and laboratory submission behavior.
A documented gene association does not establish monogenic etiology. Age
of onset, inheritance, variant architecture, disease classification and
research intensity are not adjusted for in the primary model; the same
alleles or OMIM identifiers can contribute to several related ORPHA
entries, potentially violating independence. The snapshot is cached
locally, and new public database releases can change the exact results.

For these reasons, I interpret the project as a study of **uneven
biomedical characterization**. It can identify patterns and candidate
knowledge gaps, but it cannot show that prevalence itself causes a
disease to receive more research attention or genetic evidence.

## Conclusion

The combined Orphanet–ClinVar analysis finds a positive association
between ordered prevalence category and the number of matched pathogenic
alleles after adjusting for known gene count, but no clear positive
association with the binary presence of evidence. The substantial
overdispersion and striking residuals show that prevalence and gene
count alone do not explain the heterogeneity of documented evidence. The
distinction between unmapped entries and mapped entries with zero
matches is essential: database coverage and missingness are outcomes
worth studying rather than simply obstacles to cleaning data.

Landrum, Melissa J et al. 2018. “ClinVar: Improving Access to Variant
Interpretations and Supporting Evidence.” *Nucleic Acids Research* 46
(D1): D1062–67. <https://doi.org/10.1093/nar/gkx1153>.

Landrum, Melissa J, Jennifer M Lee, George R Riley, et al. 2014.
“ClinVar: Public Archive of Relationships Among Sequence Variation and
Human Phenotype.” *Nucleic Acids Research* 42 (D1): D980–85.
<https://doi.org/10.1093/nar/gkt1113>.
