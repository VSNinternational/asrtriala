# ASRtriala <img src="man/figures/logo.png" align="right" height="40" alt="ASRtriala logo" />

<!-- badges: start -->
[![R](https://img.shields.io/badge/R-%3E%3D%204.2.0-blue.svg)](https://www.r-project.org/)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![GitHub release](https://img.shields.io/github/v/release/VSNinternational/asrtriala?include_prereleases&sort=semver)](https://github.com/VSNinternational/asrtriala/releases)
<!-- badges: end -->

**Single- and multi-environment trial (MET) analyses using ASReml-R**

## Description

`ASRtriala` is a companion R package for
[**ASReml-R**](https://vsni.co.uk/software/asreml-r) that helps you audit and
prepare field trial data, select the *best* spatial or non-spatial model for
each trial, and fit two-stage multi-environment trial (MET) analyses. In the
second stage, genotype-by-environment (GxE) interaction is modelled with complex
variance-covariance structures, with an emphasis on factor analytic (FA) models.

The package follows the two-stage approach proposed by
Smith *et al.* (2001). In
**stage 1**, each trial is analysed on its own with the best model chosen from a
predefined set. Its predictions (adjusted means) and their weights are then
passed to **stage 2**, a weighted MET analysis. The stage 1 predictions can be
stored and reused, for example in other MET analyses or in genomic prediction
(see `ASRgblup`) and GWAS (see `ASRgwas`), without refitting each trial.

Main features:

- Auditing of single-trial and MET data via `audit.single()` and `audit.met()`.
- Semi-automatic selection of the *best* spatial or non-spatial single-trial
  model via `select.single()`.
- Fitting of single-trial models, with predictions and weights for stage 2, via
  `fit.single()`.
- Selection and fitting of MET models (`diag`, `corv`, `corh`, `corgh`, and
  factor analytic `fa1` to `fa10`) via `select.met()` and `fit.met()`.

Additional features (preparation and post-analysis):

- Completion of incomplete row × column field layouts via `fill.grid()`.
- Filtering of the predefined model specifications by design via
  `filter.specifications()`.
- Enhanced factor analytic output (rotated loadings, variance explained,
  genotype-specific plots) via `fa.summary()`.
- GxE biplots via `gbiplot()`.
- Stability coefficients (superiority, static, Wricke's ecovalence and rank)
  via `stability()`.

## Installation

You can install `ASRtools` and `ASRtriala` from [GitHub](https://github.com/)
with:

``` r
# install.packages("remotes")
remotes::install_url("https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz")
remotes::install_url("https://github.com/VSNinternational/asrtriala/releases/latest/download/ASRtriala_latest.tar.gz")
```

### Dependencies

`ASRtriala` depends on **R (>= 4.2.0)** and on the following packages:
`ggplot2`, `methods`, `plyr`, `stats`, `utils`, and
[`ASRtools`](https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz) (>= 0.1.1).

`gbiplot()` also suggests `mice`, which it uses to impute missing
genotype × trial predictions.

> **Note on ASReml-R:** model fitting and selection (`fit.single()`,
> `select.single()`, `fit.met()`, `select.met()`) rely on
> [**asreml**](https://vsni.co.uk/software/asreml-r), a commercial package
> available from VSN International. A valid licence is required. Install it
> separately before using these functions. The auditing and data-preparation
> functions can be used without it.

## Loading the package

Once installed, load the package as usual:

``` r
library(asreml)
library(ASRtriala)
```

A quick check that the package is ready:

``` r
?ASRtriala
ls("package:ASRtriala")
```

## Overview

`ASRtriala` organises the trial-analysis workflow into four stages:

1. **Prepare** — audit single-trial and MET data with `audit.single()` and
   `audit.met()`, and complete field layouts with `fill.grid()`.
2. **Stage 1** — select and fit the *best* single-trial model with
   `select.single()` and `fit.single()`, and obtain predictions and weights.
3. **Stage 2** — select and fit the *best* MET model with `select.met()` and
   `fit.met()`.
4. **Explore** — interpret GxE and rank genotypes with `fa.summary()`,
   `gbiplot()`, and `stability()`.

### 1. Input data

`ASRtriala` works with a **phenotypic data frame**. Column names are fully
flexible and are passed to each function as arguments. Keep in mind:

- A column identifying the **genotypes** and a numeric **response** column are
  always required.
- Optional design columns are **replicate**, **incomplete block** and
  **check**. The check column must be coded as **`0`** for test lines and
  **`1`** for checks/controls. It is only needed when checks are fitted as fixed
  effects and test lines as random effects.
- For spatial analyses, numeric **row** and **col** coordinates must identify a
  unique experimental unit (plot). ASReml-R requires a complete row × column
  grid. If yours is incomplete, use `fill.grid()`.
- For MET analyses, the data frame holds the stage 1 **predictions** with a
  **trial** (or location) column and, ideally, a **weight** column.

The package ships with three demonstration datasets based on the winter wheat
data from [Belamkar *et al.* (2018)](https://doi.org/10.1534/g3.118.200415):
8 locations, 3 checks and 270 test lines, with yield in bushels/acre.

``` r
# Example datasets shipped with the package
data(pheno.wheat)        # raw plot data for 8 locations
data(pheno.wheat.preds)  # stage 1 predictions (and weights) for the 8 locations
data(model.setup)        # predefined spatial and non-spatial model specifications
```

### 2. Auditing a single trial with `audit.single()`

`audit.single()` checks the integrity and quality of the data for a single trial.
It returns summary statistics for the whole trial and by replicate, the incidence
of checks and test lines by replicate, and a plot of the field layout.

``` r
pheno.wheat <- pheno.wheat[order(pheno.wheat$location, pheno.wheat$row, pheno.wheat$col), ]
st.data <- pheno.wheat[pheno.wheat$location == "Alliance", ]

audit <- audit.single(
  data = st.data, gen = "gen", check = "check",
  row  = "row", col = "col", ibk = "ibk",
  rep  = "rep", resp = "yield", type.label = "none")

audit$trial.stats   # statistics for the whole trial
audit$rep.stats     # statistics by replicate
audit$check.inc     # incidence of checks and test lines by replicate
audit$trial.plot    # field layout (missing values in grey)
```

### 3. Stage 1: single-trial analysis

#### 3.a. Fitting a user-defined model with `fit.single()`

`fit.single()` builds and fits the single-trial model in ASReml-R. Checks are
always fitted as fixed effects, and genotypes can be fixed or random. The model
can include:

- replicates (`add.rep`) and incomplete blocks (`add.ibk`);
- random rows and columns, within replicate if replicates are present
  (`add.row`, `add.col`);
- trends across rows and columns (`trend.row`, `trend.col`: `"linear"`,
  `"quadratic"` or `"spline"`);
- residual structures (`type.residual`: `"indep"`, `"ar1.row"`, `"ar1.col"` or
  `"ar1.rowcol"`), with or without a nugget effect (`add.nugget`).

Observations whose standardised residuals exceed `threshold` are flagged as
suggested outliers.

``` r
mT1 <- fit.single(
  data = st.data, gen = "gen", check = "check",
  rep  = "rep", ibk = "ibk", row = "row", col = "col", resp = "yield",
  type.gen = "random", type.rep = "fixed",
  add.rep = TRUE, add.ibk = TRUE,
  type.residual = "ar1.rowcol", add.nugget = FALSE,
  threshold = 3.5)

mT1$warnings      # check that the model fitted successfully
mT1$call          # the asreml call (can be reused directly in ASReml-R)
mT1$outliers      # suggested outliers
mT1$gof.stats     # goodness-of-fit statistics
mT1$aov           # Wald statistics
head(mT1$predictions)
```

The goodness-of-fit statistics are:
- `logL`, `AIC` and `BIC`;
- the A- and D-optimality criteria (`Aopt`, `logDopt`), based on the prediction
  error variance matrix;
- two heritability estimates, `h2.vc` and `h2.pev`, reported when genotype is
  random.

The full `asreml` object is available under `$mod`.

#### 3.b. Selecting the *best* model with `select.single()`

`select.single()` fits a set of spatial and non-spatial models on the same
data and returns their goodness-of-fit statistics, ranked according to
`criteria`: `"Aopt"`, `"logDopt"`, `"h2.vc"` or `"h2.pev"`. Model
specifications come from the `model.setup` data frame. `select.single()`
removes the models that use design factors your data does not have. You can
also subset `model.setup` yourself, or use `filter.specifications()`. Setting
`criteria = "simplified"` computes fewer statistics and speeds up model
testing considerably.

``` r
specs.single <- model.setup[model.setup$add.rep == TRUE &
                            model.setup$trend.row == "none" &
                            model.setup$trend.col == "none" &
                            model.setup$add.nugget == FALSE, ]

models.stats <- select.single(
  data = st.data, gen = "gen", check = "check", rep = "rep",
  ibk  = "ibk", row = "row", col = "col", resp = "yield",
  type.gen = "random", data.model = specs.single,
  threshold = 3.5, criteria = "Aopt")

models.stats$gof.stats   # one row per model
models.stats$warnings    # models that failed to fit
```

#### 3.c. Fitting the selected model and obtaining weights for stage 2

The specification of the selected model (one row of `$gof.stats`) can be passed
directly to `fit.single()` through `data.model`. Setting `fix.vc = TRUE` first
fits genotype as random. It then refits the model with the variance components
fixed and genotype as fixed, which gives un-shrunken predictions and weights for
a two-stage MET analysis (Smith *et al.*, 2001; Gogel *et al.*, 2018).

``` r
sel.m <- models.stats$gof.stats[1, ]

mT1.r <- fit.single(
  data = st.data, data.model = sel.m,
  fix.vc = TRUE, threshold = 3.5)

head(mT1.r$predictions)   # predictions, standard errors and weights
```

### 4. Stage 2: multi-environment analysis

#### 4.a. Auditing MET data with `audit.met()`

The stage 1 predictions from all trials are combined into a single data frame.
`audit.met()` reports summary statistics by trial and the genotype-by-trial
incidence matrix. This matrix measures connectivity between trials: the number
of genotypes shared by each pair. We recommend at least 5 genotypes in common
between any two trials.

``` r
audit.all <- audit.met(
  data = pheno.wheat.preds, trial = "location", gen = "gen",
  resp = "predicted.value")

audit.all$met.stats   # statistics by trial
audit.all$gen.inc     # genotype-by-trial incidence (connectivity)
```

#### 4.b. Selecting the *best* MET model with `select.met()`

`select.met()` fits several GxE variance-covariance structures as a weighted
linear mixed model and ranks them by `AIC`, `BIC` or `logL`. Records without a
weight are dropped. If no weights are available, use a column of ones.

``` r
met.stats <- select.met(
  data = pheno.wheat.preds, trial = "location", gen = "gen",
  resp = "predicted.value", weight = "weight",
  type.trial = "fixed",
  vc.models  = c("corv", "corh", "fa1", "fa2", "fa3", "fa4"),
  criteria   = "AIC")

met.stats$gof.stats     # one row per GxE structure
met.stats$best.call     # asreml call of the best model
```

#### 4.c. Fitting the final MET model with `fit.met()`

``` r
met.model.fa4 <- fit.met(
  data = pheno.wheat.preds, trial = "location", gen = "gen",
  resp = "predicted.value", weight = "weight",
  type.gen = "random", type.trial = "fixed",
  vc.model = "fa4")

met.model.fa4$corr.g        # type B genetic correlations between trials
met.model.fa4$vcov.g        # genetic variance-covariance matrix between trials
met.model.fa4$fa.loadings   # factor analytic loadings
head(met.model.fa4$predictions)
```

The table of predictions gives the expected performance of each genotype in
each trial. The `extrap` column flags predictions for trials where the genotype
was not tested. These are extrapolated through the genetic correlations between
trials.

### 5. Exploring GxE and selecting genotypes

#### 5.a. Factor analytic output with `fa.summary()`

`fa.summary()` enhances the output of an FA model fitted with `fit.met()`. It
reports:
- loadings and genotype coefficients rotated by SVD;
- the cumulative genetic variance explained, overall and by trial;
- a regression plot or added-variable plot of a genotype's BLUPs or predictions
  against the loadings of a given factor.

``` r
fa.extras <- fa.summary(
  mod.met = met.model.fa4, gen.id = "Freeman", factor.loading = 1,
  type.resp = "blup", type.plot = "regression.plot",
  rotation = "svd", trend = "coefficient")

fa.extras$fa.loadings.rot     # rotated loadings
fa.extras$cum.var.rot         # cumulative variance explained by the factors
fa.extras$cum.var.trial.rot   # ... and by trial
fa.extras$fa.plot             # genotype-specific plot
fa.extras$fa.gen              # data behind the plot
```

#### 5.b. Biplots with `gbiplot()`

`gbiplot()` displays trials as vectors and genotypes as points. We recommend
supplying the genetic variance-covariance matrix estimated by the MET model
through `vcov.g`. Missing genotype × trial predictions are imputed with `mice`;
use this with care, and only for small proportions of missing data.

``` r
gbiplot(
  data = met.model.fa4$predictions, pcs = c(1, 2),
  vector = "location", unit = "gen", resp = "predicted.value",
  vcov.g = met.model.fa4$vcov.g, scale = FALSE,
  vector.label = TRUE, unit.label = FALSE)$biplot
```

#### 5.c. Stability coefficients with `stability()`

`stability()` calculates one or more stability measures for each genotype across
trials:
- `"superiority"`: the cultivar-superiority measure;
- `"static"`: Shukla's stability variance;
- `"wricke"`: Wricke's ecovalence;
- `"rank"`: a rank coefficient.

It also plots stability against mean performance, highlighting the top and
bottom genotypes.

``` r
stab.index <- stability(
  data = met.model.fa4$predictions, trial = "location", gen = "gen",
  resp = "predicted.value", method = "static", best = "min",
  plot = TRUE, top = TRUE, bottom = TRUE, percentage = 2)

stab.index$plot$static
```

All plots produced by `ASRtriala` are `ggplot2` objects and can be further
customised with standard `ggplot2` layers.

## Bibliography

**Belamkar V., Guttieri M.J., Hussain W., Jarquin D., El-Basyoni I., Poland J.,
Lorenz A.J. and Baenziger P.S.** (2018). *Genomic selection in preliminary yield
trials in a winter wheat breeding program.* G3 Genes, Genomes, Genetics
8(8):2735–2747. doi:[10.1534/g3.118.200415](https://doi.org/10.1534/g3.118.200415)

**Gezan S.A., White T.L. and Huber D.A.** (2010). *Accounting for spatial
variability in breeding trials: A simulation study.* Agronomy Journal
102(6):1562–1571.

**Gogel B.J., Smith A.B. and Cullis B.R.** (2018). *Comparison of a one- and
two-stage mixed model analysis of Australia's National Variety Trial Southern
Region wheat data.* Euphytica 214(2):1–21.

**Smith A., Cullis B.R. and Gilmour A.R.** (2001). *The analysis of crop variety
evaluation data in Australia.* Australian & New Zealand Journal of Statistics
43(2):129–145.

**Smith A., Cullis B.R. and Thompson R.** (2001). *Analysing variety by
environment data using multiplicative mixed models and adjustments for spatial
field trend.* Biometrics 57(4):1138–1147.

## Citation

If you use `ASRtriala` in your research, please cite it as:

> Gezan, S.A., Galli, G., and Murray, D. (2026). *ASRtriala: An R package with complementary functions for single and multi-environment trial analyses*. Version 1.0.5. VSN International, Hemel Hempstead, United Kingdom.

A BibTeX entry can be obtained at any time from R with:

``` r
citation("ASRtriala")
```

## Contact

Maintained by the VSN International team. For questions, bug reports or
feature requests, please open an issue on GitHub or contact:

- **General support** — [support@vsni.co.uk](mailto:support@vsni.co.uk)

## License

`ASRtriala` is released under the [MIT License](LICENSE.md).
Copyright © 2024 VSN International.
