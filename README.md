# ASRimpute <img src="man/figures/logo.png" align="right" height="40" alt="ASRimpute logo" />

<!-- badges: start -->
[![R](https://img.shields.io/badge/R-%3E%3D%204.1.0-blue.svg)](https://www.r-project.org/)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![GitHub release](https://img.shields.io/github/v/release/VSNinternational/asrimpute?include_prereleases&sort=semver)](https://github.com/VSNinternational/asrimpute/releases)
<!-- badges: end -->

**Imputation of SNP marker matrices and its evaluation**

## Description

The `ASRimpute` package offers a comprehensive solution for imputation of
genomic SNP marker data and its evaluation. The library includes functions to
impute missing SNP values using simple/naive approaches, such as **mean** and
**mode** imputation, but it also imputes missing values using the free software
[**Beagle 5.5**](https://faculty.washington.edu/browning/beagle/beagle.html), this
with and without the use of genetic maps, through a simplified and integrated
interface within **R**.

The library `ASRimpute` also contains functions to summarize and visualize missing and
imputed data. In addition, several tools are integrated to assist with the
evaluation and comparison of imputation methods. Such as masking some marker
data (i.e., delete at random) and, after imputation, assessing the
results in terms of efficiency to compare different methods. The goal is to
evaluate and select the best approach for future operational imputation on a given
genomic project.

The main available features are:

- Naive imputation (using mean or mode) via `impute.naive()`.
- Beagle-based imputation (with or without genetic map) via `impute.beagle()`.
- One-step download of the Beagle software via `install.beagle()`.

Additional features (for testing and simulation):

- Filtering markers by call rate and sampling markers via `filter.markers()`.
- Random masking of marker data via `delete.random()`.
- Summary and diagnostics of missing/imputed data via `impute.summary()`.
- Evaluate imputation misses/failures via `impute.misses()`.
- Graphical exploration of markers via `impute.plot()`.
- Evaluate and compare imputation methods via `test.impute()`.

## Installation

You can install `ASRtools` and `ASRimpute` from [GitHub](https://github.com/)
with:

``` r
# install.packages("remotes")
remotes::install_url("https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz")
remotes::install_url("https://github.com/VSNinternational/asrimpute/releases/latest/download/ASRimpute_latest.tar.gz")
```

### Dependencies

`ASRimpute` depends on **R (>= 4.1.0)** and on the following packages:
`data.table`, `R.utils`, and
[`ASRtools`](https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz).

Some functionality additionally suggests `ggplot2`, `scattermore`, and
[`ASRgenomics`](https://github.com/VSNinternational/asrgenomics/releases/latest/download/ASRgenomics_latest.tar.gz).

> **Note on Beagle:** to use `impute.beagle()` you need:
> 1. The Java runtime (version 1.8 or later), installed on your system.
> Follow the installation instructions on the official [Java](https://java.com) website.
> 2. The Beagle JAR file. After installing `ASRimpute`, download it once with:
``` r
ASRimpute::install.beagle()
```
> The function `install.beagle()` downloads the Beagle JAR file (by default
> `beagle.27Feb25.75f.jar`) from the official
> [Beagle](https://faculty.washington.edu/browning/beagle/beagle.html) website
> and saves it in a folder (`tools::R_user_dir("ASRimpute", "data")`).
> It only needs to be
> run once; if Beagle is already there, nothing is downloaded. Use the argument
> `version` to choose another Beagle release, and `overwrite = TRUE` to download
> it again. Alternatively, point to your own copy with
> `Sys.setenv(BEAGLE_JAR_PATH = "path/to/beagle.jar")`. 

## Loading the package

Once installed you are ready to load the package as usual:

``` r
library(ASRimpute)
```

A quick check on its help and that the package is ready:

``` r
? ASRimpute
ls("package:ASRimpute")
```

## Overview

The flow of the use of `ASRimpute` is presented in the following graph. This includes modules to load, impute, testing imputation,
and some summarization. These will be presented below in further detail. 

<img src="man/figures/flowchart.png" alt="flowchart" style="max-width: 650px; width: 100%; height: auto; display: block; margin: 0 auto;">

### 1. Input data

`ASRimpute` works with two complementary objects: a **genotype matrix** and,
optionally, a **genomic map**.

The genotype matrix `M` must be a numeric matrix with **individuals on the
rows** and **SNP markers on the columns**. Row names should hold the
individual (genotype) identifiers and column names the marker identifiers.
In this package, allele dosages are encoded with the integers **`0`**, **`1`** and **`2`**
(counting copies of the reference or alternative allele), and
**`NA`** is used for any missing cell. 

The genomic map is a `data.frame` describing the position of each marker in
the genotype matrix. It must contain at least three columns: **`marker`**
(the marker name matching the column names of matrix `M`), **`chrom`** (the
chromosome identifier) and **`pos`** (the physical position in bp). An optional
fourth column **`cM`** gives the genetic position; without it Beagle assumes
1 cM = 1 Mb.
The set of marker names in column `marker` must correspond to (and cover fully) the
columns of `M`. Supplying a map allows `impute.beagle()` to leverage
linkage information and this can improve imputation accuracy.

We will illustrate the functionality of `ASRimpute` using the included datasets `geno.sealice`
(genotype matrix) and `map.sealice` (genomic map), which can be loaded with
`data()` as shown below.

``` r
# Example genotype matrix and genomic map
data(geno.sealice)
data(map.sealice)
geno.sealice[1:5,1:5]
head(map.sealice)
```
This `M` matrix has a dimension of 624 individuals by 78,362 markers with a proportion of 
missing of ~0.2%.

### 2. Imputing and evaluating

`ASRimpute` supports three usage patterns, which are described in the following sections.
- Section **2.a.** Shows a basic call to impute missing genotypes with either naive or Beagle-based imputation.
- Section **2.b.** Executes the evaluation workflow: artificially mask part of a reference matrix and assess the 
imputation against the known true value supported by reported diagnostics. 
- Section **2.c.** Scales the workflow by running multiple methods across multiple missingness levels into a single call.

### 2.a. Basic imputation call

Once the genotype matrix is loaded, the simplest way to fill in missing
cells is to use `impute.naive()`. Below, we will use two approaches. First, 
with `method = "mean"`, every `NA` in a given column
is replaced by the arithmetic mean of the observed dosages in that column,
rounded to the nearest integer (keeping the `0/1/2` encoding); and second with
`method = "mode"`, missing cells are replaced by the most frequent
observed dosage in the respective column (keeping the `0/1/2` integer encoding).
This function returns a matrix with the same dimensions and encoding as the original `M`.

``` r
# Sampling 5000 markers (used to illustrate) 
set.seed(123)
M_reference <- geno.sealice[, sort(sample(1:ncol(geno.sealice), 5000))]
# Mean and Mode imputation
impute.naive(M = M_reference, method = "mean") |> head(c(10, 5))
impute.naive(M = M_reference, method = "mode") |> head(c(10, 5))
```

The above imputation approaches are recommended when levels of missing cells are relatively low (< 4%).
But a better alternative is to use **Beagle**, which uses an algorithm that phases genotypes into
haplotypes and imputes missing or ungenotyped markers. It models shared haplotype segments with 
a hidden Markov model. Within `ASRimpute` we will use the function `impute.beagle()` that 
wraps the **Beagle 5.5** engine behind a single R call.

After loading the data, we only need
to provide three objects: the genotype matrix `M`, a `map` data.frame
aligned to its columns (optional) and an `allele` data.frame with the
reference (`ref`) and alternative (`alt`) alleles for each marker (also optional).
These are used to write a valid **VCF** file for Beagle; when `map` and/or `allele`
data frames are not provided, a dummy map (markers evenly spaced in their column order) and/or
dummy alleles are created. This function also returns a 
matrix with the same dimensions and encoding as `M`, but with missing values 
imputed accordingly. 

Two arguments deserve attention. First, `seed` makes Beagle results
reproducible (exact repeats also require a
single Beagle thread, `nthreads = 1`). Second, without a `map`, the markers of the
dummy map are placed `dummy.spacing` bp apart (default `1e5`, i.e., 100 kb or
0.1 cM under Beagle's 1 cM = 1 Mb assumption). This spacing determines how much
linkage Beagle assumes between neighbouring markers, and it can affect 
imputation accuracy.

``` r
# Sampling 5000 markers (used to illustrate) 
set.seed(123)
M_reference <- geno.sealice[, sort(sample(1:ncol(geno.sealice), 5000))]
# Filtering map to match M_reference
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
# Defining dummy alleles
allele_f <- data.frame(ref = rep("G", ncol(M_reference)), alt = rep("C", ncol(M_reference)))

# Calling function
Mimp <- impute.beagle(
  M = M_reference,
  map = map_reference,
  allele = allele_f
)
Mimp[1:5, 1:5]
```

In addition to the function arguments, most native **Beagle** parameters can be 
forwarded through `...`. For example, we can specify `em` (whether to refine genotype 
likelihoods via the EM algorithm) and `iterations` (the number of phasing/
imputation iterations). These are shown in the code below. 
See `? impute.beagle` for the full list of arguments and Beagle parameters 
accepted via `...`. Beagle uses all available CPU cores by default; this can be
limited with `nthreads` (e.g., `nthreads = 1`), and the memory available to Java
can be set with the argument `java.mem` (e.g., `java.mem = "8g"`). The Beagle
parameters `gt`, `out`, `seed` and `map` are set by `impute.beagle()` and cannot
be passed through `...` (use the function's own `seed` argument instead).
For troubleshooting, `keep.files = TRUE` keeps Beagle's input and output files
(in `workingdir`, by default a temporary folder), and `print(Mimp, log = TRUE)`
shows the Beagle log of a run.

``` r
# Using parameters `em` and `iterations` within Beagle
M_imputed <- impute.beagle(
  M = M_reference,
  map = map_reference,
  allele = allele_f,
  stdout = TRUE, 
  em = FALSE,
  iterations = 10
) 
M_imputed[1:5, 1:5]
```

### 2.b. Testing imputation methods

The goal of the functions described in this section is to complement the basic
use of imputation with the aim of helping to objectively assess how well a given 
method performs. This should help to define future implementation
of imputation on operational scenarios. 

This starts from a (nearly) complete reference matrix `M_reference`. This matrix 
can be filtered with `filter.markers()`, keeping only markers with a high
call rate via `call.rate` and, optionally, select a random subset of them via
`sample.size`; later, we artificially introduce missing
values at random with the function `delete.random()` to obtain a missing matrix that
we will call `M_NA`; next we run our selected imputation method on `M_NA` to produce
an imputed matrix (called here `M_imputed`); and finally, we compare
`M_imputed` against its original `M_reference`, which is facilitated by several 
functions such as `impute.summary()`.

Since the true values are known (from `M_reference`), every imputation can be assessed. 
The package bundles three diagnostic tools to streamline this workflow: 
- `impute.summary()` reports global statistics on missingness and imputation, 
- `impute.misses()` returns per-marker and per-individual error metrics, and 
- `impute.plot()` provides a visual comparison of the three matrices. 

Together they make it easy to explore over different methods and parameter choices 
before committing to an imputation strategy.

``` r
set.seed(123)
# Sampling 5000 markers: reference data
M_reference <- geno.sealice[, sort(sample(1:ncol(geno.sealice), 5000))]
# Matrix with 10% of cells randomly masked 
M_NA <- delete.random(M = M_reference, p.miss = 0.1)
# Filtering map to match M_NA
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_NA), ]
# Defining dummy alleles
allele_f <- data.frame(ref = rep("G", ncol(M_NA)), alt = rep("C", ncol(M_NA)))

# Imputed matrix for comparison
M_imputed <- impute.beagle(M = M_NA, map = map_reference, allele = allele_f)
```
The function `delete.random()` helps to mask marker data. Using the 
matrix `M_reference` it randomly replaces a fraction of the entries with 
`NA`. The proportion of missing values is controlled by
`p.miss` (default `0.1`, i.e., 10%), and `seed` makes the masking
reproducible. Note that pre-existing `NA`s in `M_reference` are counted
toward the target specified in `p.miss`. Alternatively, with `by = "panel"`,
the masking mimics genotyping a proportion `p.ind` of individuals with a
lower-density panel: the same random set of markers is masked for all of
them. The returned object has the
same dimensions and dimnames as
`M_reference` and can be passed directly to any imputation function
(`impute.naive()`, `impute.beagle()`) and to the diagnostic helpers.

The function `impute.summary()` returns a named list with eleven summary components.
These are computed on the masked cells with a known true value (cells already
missing in `M_reference` cannot be assessed and are excluded).

``` r
# Summary of masked imputation
impute.summary(M_reference, M_NA, M_imputed)
```

The information that these components provide is detailed below: 

- `missingness`: counts and proportions of `NA` values in `M_reference`,
`M_NA` and `M_imputed`. 
- `summary_imputed`: per-dosage (`0`/`1`/`2`) genotype frequencies of the
masked cells in `M_reference` versus `M_imputed`. 
- `concordance`: proportion of masked cells imputed exactly right; this is
the main accuracy measure.
- `concordance.class`: concordance by true dosage (`0`/`1`/`2`), useful to
check how well heterozygotes and the rarer homozygote are recovered.
- `jaccard`: Jaccard-like similarity over the masked positions, in
`[0, 1]`; closer to `1` means more imputations matched the reference
dosage exactly.
- `correlation`: Pearson product-moment correlation between reference and imputed
dosages on the masked positions, pooled over all markers. 
- `r2`: mean per-marker squared correlation between reference and imputed
dosages. Unlike `correlation`, it is not inflated by allele frequency
differences between markers (mean and mode imputation give `0`).
- `r2.maf`: `r2` and `concordance` by minor allele frequency class.
- `mae`: mean absolute error between reference and imputed dosages on
the masked positions, reported on the dosage scale (`0`–`2`) so it can
be interpreted as average deviation per imputed call.
- `confusion`: confusion matrix with reference dosages on the rows and
imputed dosages on the columns. Here, diagonal entries are correct calls;
off-diagonal entries show errors.
- `p.confusion`: column-normalised version of `confusion`. Useful for 
detecting potential imputation biases.

The function `impute.misses()` returns a list with two `data.table` objects.
The first is `$markers` that summarises imputation failures **per marker**, and
the second is `$individuals` that does the same but **per individual**. 
Both tables only report rows with at least one miss. An example is presented below:

``` r
# Report imputation misses
rep_imp <- impute.misses(M_reference, M_NA, M_imputed)
head(rep_imp$markers)
head(rep_imp$individuals)
``` 

These tables are important to identify markers or individuals that suffer from poor
imputation quality, and this can help to eliminate some of these from future
implementations. The reported two tables share the same numeric columns that are:

- `n_added_na`: number of cells masked by `delete.random()` in that given
marker (or individual) whose true value is known.
- `na_on_ref`: number of cells already missing in `M_reference`
(they are excluded from the miss count).
- `n_misses`: number of masked cells where `M_imputed` disagrees
with `M_reference` (or that were left unimputed).
- `f_miss`: `n_misses / n_added_na`, the per-marker (or per-individual)
failure rate among the positions that were actually masked.

The function `impute.plot()` produces a visual diagnostic of the imputation,
overlaying every missing position on a marker (x-axis) by individual
(y-axis) grid, that is useful to detect missingness patterns. The colour code it uses is:

- **Black**: positions where `M_reference` itself is `NA`, so no truth
exists to assess against. When `M_imputed` is not provided, all missing
positions are shown in black.
- **Blue**: imputation **hits** — `M_imputed` matches `M_reference`
exactly.
- **Red**: imputation **misses** — `M_imputed` disagrees with
`M_reference`.

By default this function returns the `ggplot` object; setting
`plot.data = TRUE` will return, in addition, the underlying long-format
`data.table` (columns `row`, `col`, `colour`), useful for further exploration.

``` r
# Comparative plot between matrices (requires ggplot2 and scattermore installed)
# Plot only missing cells in the original matrix
impute.plot(M_reference)
# Plot original matrix and the matrix with masked values
impute.plot(M_reference, M_NA)
# Plot missing and imputed cells (hits/misses)
impute.plot(M_reference, M_NA, M_imputed, plot.data = TRUE)$plot
```

<!-- <img src="man/figures/impute_plot.png" alt="impute_plot" style="max-width: 650px; width: 100%; height: auto; display: block; margin: 0 auto;">
-->

### 2.c. Testing multiple NA proportions

It is possible to scan a range of scenarios instead of testing one
configuration at a time. This is possible thanks to the function
`test.impute()`, which provides a wrapper
around the workflow described earlier. An example is provided below:

``` r
set.seed(123)
# Sampling 5000 markers: reference data
M_reference <- geno.sealice[, sort(sample(1:ncol(geno.sealice), 5000))]
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
# Testing methods and proportions (p.miss) of missing data
test_imputation <- test.impute(
  M = M_reference,
  map = map_reference,
  methods = c("beagle_map", "mean"),
  seed = 654,
  p.miss = c(0.1, 0.2, 0.3)
)
test_imputation$summary
```

The available `methods` are `"mean"` and `"mode"` (naive imputation),
`"beagle"` (Beagle **without** the map) and `"beagle_map"` (Beagle **with** the
map provided in `map`); by default all four are run. Note that the `map` is only
used by `"beagle_map"`: in the example above, **Beagle** imputes with the map.
If `map` is not provided, `"beagle_map"` is skipped.

Internally, this function loops over every
proportion of missing data supplied in `p.miss` and every method listed in
`methods`. It calls `delete.random()` to mask the reference marker matrix, then runs
the chosen imputation method, and collects the diagnostics from
`impute.summary()` / `impute.misses()` into an organized output. The
`seed` argument makes the random masking reproducible, so different
methods are compared on the same simulated missing pattern at each
proportion. 
The arguments `by` and `p.ind` select the masking scheme used by
`delete.random()`, and `reps` repeats each scenario with independent random
masks.

This function allows to determine the best method, and to
assess the levels of accuracy at different levels of missing cells.
The three components provided are:

- `summary`: a list of five data frames: `$concordance`, `$correlation`,
`$jaccard`, `$mae` and `$r2`, each with columns `p.miss`, `metric`,
`method`, `value`, `sd` and `n.reps`. 
- `results`: a list with the full diagnostics for every
combination of `p.miss` (outer level) and `method` (inner level); with
`reps > 1` a level `rep1`, `rep2`, ... is added between them. Each
leaf carries the per-run `metrics` block 
plus the matrices and confusion tables produced by
`impute.summary()` and `impute.misses()`.
- `error_log`: the same list structure as `results`, but populated
only with the `p.miss` by `method` combinations that failed to run.

## Bibliography

**Browning B.L., Zhou Y., Browning S.R.** (2018). *A one-penny imputed genome from next generation reference panels*. Am J Hum Genet 103(3):338-348. doi:[10.1016/j.ajhg.2018.07.015](https://doi.org/10.1016/j.ajhg.2018.07.015)

## Citation

If you use `ASRimpute` in your research, please cite it as:

> Souza, V.F., Galli, G., Murray, D., and Gezan, S.A. (2026). *ASRimpute: Imputation of SNP marker matrices and its evaluation*. Version 1.0.0. VSN International, Hemel Hempstead, United Kingdom.

A BibTeX entry can be obtained at any time from R with:

``` r
citation("ASRimpute")
```

## Contact

Maintained by the VSN International team. For questions, bug reports or
feature requests, please open an issue on GitHub or contact:

- **General support** — [support@vsni.co.uk](mailto:support@vsni.co.uk)

## License

`ASRimpute` is released under the [MIT License](LICENSE.md).
Copyright © 2026 VSN International.
