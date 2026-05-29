# ASRimpute <img src="man/figures/logo.png" align="right" height="40" alt="ASRimpute logo" />

<!-- badges: start -->
[![R](https://img.shields.io/badge/R-%3E%3D%204.1.0-blue.svg)](https://www.r-project.org/)
[![Lifecycle: maturing](https://img.shields.io/badge/lifecycle-maturing-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html#maturing)
[![GitHub release](https://img.shields.io/github/v/release/VSNi/ASRimpute?include_prereleases&sort=semver)](https://github.com/VSNi/ASRimpute/releases)
<!-- badges: end -->

**Imputation of SNP marker matrices and its evaluation**

## Description

The `ASRimpute` package offers a comprehensive solution for imputation of
genomic SNP marker data and its evaluation. The library includes functions to
impute missing SNP values using simple/naive approaches, such as **mean** and
**mode** imputation, but it also imputes values using 
[**Beagle 5.5**](https://faculty.washington.edu/browning/beagle/beagle.html)
with and without the use of genetic maps, through a simplified
interface within [**R**](https://www.r-project.org/).

The package also contains functions to summarize and visualize missing and
imputed data. In addition, several tools are integrated to assist with the
evaluation and comparison of imputation methods: these can mask some marker
data (i.e., delete at random) and, after performing imputation, assess the
results in terms of efficiency and compare different methods. The goal is to
evaluate and select the best approach for future imputation on a given
genomic dataset.

Main features:

- Naive imputation (using mean or mode) via `impute.naive()`.
- Beagle-based imputation (with or without genetic map) via `impute.beagle()`.

Additional features (for testing and simulation):

- Random masking of marker data via `delete.random()`.
- Summary and diagnostics of missing/imputed data via `impute.summary()`.
- Evaluate imputation misses/failures via `impute.misses()`.
- Graphical exploration via `impute.plot()`.
- Method evaluation and comparison via `test.impute()`.

## Installation

`ASRimpute` depends on **R (>= 4.1.0)** and on the following packages:

``` r
install.packages("data.table")
```

You can install `ASRtools` and `ASRimpute` from [GitHub](https://github.com/) using the `remotes` package:

``` r
install.packages("remotes")
remotes::install_url("https://github.com/VSNinternational/asrtools/releases/latest/download/ASRtools_latest.tar.gz")
remotes::install_url("https://github.com/VSNinternational/asrimpute/releases/latest/download/ASRimpute_latest.tar.gz")
```

### Dependencies

Some functionality additionally suggests: `ggplot2`, `scattermore`, and
[`ASRgenomics`](https://github.com/VSNinternational/asrgenomics/releases/latest/download/ASRgenomics_latest.tar.gz).

> **Note on Beagle:** to use `impute.beagle()` you need:
> 1. The Java runtime (version 1.8 or later version) must be available on your system;  
> Follow the installation instructions on the official [Java](https://java.com) website.
> 2. Include the Beagle JAR file in the `ASRimpute\java` folder after installing the package;  
> After installing `ASRimpute`, perform the following steps in R:
``` r
# 1. Define the URL for the Beagle JAR file
beagle_homepage <- "https://faculty.washington.edu/browning/beagle/"
beagle_version <- "beagle.17Dec24.224.jar" # recommended
beagle_url <- paste0(beagle_homepage, beagle_version, collapse = "/")

# 2. Create a temporary local path to receive the download
temp_beagle <- tempfile(fileext = ".jar")

# 3. Download the file from the internet (use mode = "wb" for binary files like .jar)
download.file(url = beagle_url, destfile = temp_beagle, mode = "wb")

# 4. Locate the folder of the already installed package
asrimpute_path <- system.file(package = "ASRimpute")
java_folder <- file.path(asrimpute_path, "java")

# 5. Copy the temporary file to the final destination within the package
beagle_destination <- file.path(java_folder, beagle_version)
file.copy(from = temp_beagle, to = beagle_destination, overwrite = TRUE)

# 6. Clean up the created temporary file
unlink(temp_beagle)
```

## Loading the package

Once installed, load the package as usual:

``` r
library(ASRimpute)
```

A quick check that the package is ready:

``` r
?ASRimpute
ls("package:ASRimpute")
```

## Overview

<img src="man/figures/flowchart.png" alt="flowchart" style="max-width: 650px; width: 100%; height: auto; display: block; margin: 0 auto;">

### 1. Input data

`ASRimpute` works with two complementary objects: a **genotype matrix** and,
optionally, a **genomic map**.

The genotype matrix `M` must be a numeric matrix with **individuals on the
rows** and **SNP markers on the columns**. Row names should hold the
individual (genotype) identifiers and column names the marker identifiers.
Allele dosages are encoded with the integers **`0`**, **`1`** and **`2`**
(typically counting copies of the reference or alternative allele), and
**`NA`** is used for any missing call. This dosage encoding is required by
every imputation and evaluation function in the package.

The genomic map is a `data.frame` describing the position of each marker in
the genotype matrix. It must contain at least three columns: **`marker`**
(the marker name, matching the column names of `M`), **`chrom`** (the
chromosome identifier) and **`pos`** (the physical or genetic position).
The set of marker names in `map$marker` must correspond to (and cover) the
columns of `M`; this alignment is what allows `impute.beagle()` to leverage
linkage information when a map is supplied.

If you want to inspect a fully formatted example before preparing your own
data, the package ships with the demonstration datasets `geno.sealice`
(genotype matrix) and `map.sealice` (genomic map), which can be loaded with
`data()` as shown below and used as a template throughout this guide.

``` r
# Example genotype matrix and genomic map shipped with the package
data(geno.sealice)
data(map.sealice)
```

### 2. Imputing and evaluating

`ASRimpute` supports three usage patterns. 
- Section **2.a.** shows the bare-minimum call to fill in missing genotypes with either naive or Beagle-based imputation.
- Section **2.b.** introduces the evaluation workflow: artificially mask part of a reference matrix and score the 
imputation against the known truth using the diagnostic helpers. 
- Section **2.c.** scales that workflow up, running multiple methods across multiple missingness levels in a single call.

### 2.a. Just impute

Once the genotype matrix is loaded, the simplest way to fill in missing
calls is to call `impute.naive()` directly on `M`. This function implements
two marker-wise rules: with `method = "mean"`, every `NA` in a given column
is replaced by the arithmetic mean of the observed dosages in that column
(producing non-integer values that preserve allele frequency); with
`method = "mode"`, missing calls are instead replaced by the most frequent
observed dosage in the column (keeping the `0/1/2` integer encoding).
This function returns a matrix with the same dimensions and encoding as `M`, 
but with missing values imputed according to input.

``` r
# seed to make the sampling reproducible.
set.seed(123)
# sampling is only used to make the example faster.
M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
# using imputation by mean and mode
impute.naive(M = M_reference, method = "mean") |> head(c(10, 5))
impute.naive(M = M_reference, method = "mode") |> head(c(10, 5))
```

For a model-based alternative, `impute.beagle()` wraps the **Beagle 5.5**
engine behind a single R call. After loading the data, the user only needs
to provide three objects: the genotype matrix `M`, a `map` data.frame
aligned to its columns (see section 1) and an `allele` data.frame with the
reference (`ref`) and alternative (`alt`) alleles for each marker — these
are required to write a valid VCF for Beagle. This function also returns a 
matrix with the same dimensions and encoding as `M`, but with missing values 
imputed according to input. 

``` r
set.seed(123)
M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
# filtering to match M_reference
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
# defining arbitrary alleles
allele_f <- data.frame(ref = rep("G", ncol(M_reference)), alt = rep("C", ncol(M_reference)))
# using imputation by beagle
impute.beagle(
  M = M_reference,
  map = map_reference,
  allele = allele_f
)
```

In addition to the function arguments, any native Beagle parameter can be 
forwarded through `...`; two examples are `em` (whether to refine genotype 
likelihoods via the EM algorithm) and `iterations` (the number of phasing/
imputation iterations), shown below. 
See `?impute.beagle` for the full list of arguments and Beagle parameters 
accepted via `...`.

``` r
# `em` and `iterations` are Beagle parameters forwarded via `...`
impute.beagle(
  M = M_reference,
  map = map_reference,
  allele = allele_f,
  stdout = TRUE, 
  em = FALSE,
  iterations = 10
) |> head(c(10, 5))
```

### 2.b. Testing imputation methods

This section is **complementary** to the basic imputation calls in 2.a and
is designed to help the user objectively assess how well a given method
performs on their own dataset. The idea is to start from a (nearly)
complete reference matrix `M_reference`, artificially introduce missing
values at random with `delete.random()` to obtain `M_NA`, run any
imputation method on `M_NA` to produce `M_imputed`, and finally compare
`M_imputed` against the original `M_reference`.  
Since the true values are known, every imputation can be scored. 
The package bundles three diagnostic tools to streamline this workflow: 
`impute.summary()` reports global statistics on missingness and imputation, 
`impute.misses()` returns per-marker and per-individual error metrics, and 
`impute.plot()` provides a visual comparison of the three matrices. 
Together they make it easy to iterate over methods and parameter choices 
before committing to an imputation strategy.

``` r
set.seed(123)
# Initial matrix of reference data
M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]

# Matrix with 10% of markers randomly masked to simulate missing data
M_NA <- delete.random(M = M_reference, p.miss = 0.1)

# filtering map to match M_NA
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_NA), ]
# defining arbitrary alleles
allele_f <- data.frame(ref = rep("G", ncol(M_NA)), alt = rep("C", ncol(M_NA)))

# Imputed matrix for comparison
M_imputed <- impute.beagle(M = M_NA, map = map_reference, allele = allele_f)
# or M_imputed <- impute.naive(M_NA, method = "mean")
# or M_imputed <- impute.naive(M_NA, method = "mode")
```

`delete.random()` is the masking helper that given a "complete" reference 
matrix `M_reference`, it randomly replaces a fraction of the entries with 
`NA` so that the remaining values can be hidden from an imputation method 
and later used as ground truth. The proportion of missing values is controlled by
`p.miss` (default `0.1`, i.e., 10%), and `seed` makes the masking
reproducible across runs.

Pre-existing `NA`s in `M_reference` are counted toward the target: with
`p.miss = 0.1` on a matrix that already has 3% missing calls, only an
additional 7% are introduced so that final missingness reaches 10%
overall. The returned object has the same dimensions and dimnames as
`M_reference` and can be passed directly to any imputation function
(`impute.naive()`, `impute.beagle()`) and to the diagnostic helpers
covered next.

``` r
# Summary of the imputation
impute.summary(M_reference, M_NA, M_imputed)
```

`impute.summary()` returns a named list with seven components. The first
two describe the inputs and the imputed output; the last five score the
imputation on the positions that were masked in `M_NA`:

- `missingness`: counts and proportions of `NA` values in `M_reference`,
`M_NA` and `M_imputed`. Useful as a sanity check that `M_imputed` has no
residual `NA`s and that masking introduced the requested fraction.
- `summary_imputed`: per-dosage (`0`/`1`/`2`) allele frequencies in
`M_reference` versus `M_imputed`. A drift between the two columns
indicates that the method is shifting the allele distribution rather
than just filling gaps.
- `jaccard`: Jaccard-like similarity over the masked positions, in
`[0, 1]`; closer to `1` means more imputations matched the reference
dosage exactly.
- `correlation`: Pearson correlation between reference and imputed
dosages on the masked positions. Less strict than Jaccard — captures
cases where the imputed value is close to but not identical to the
reference (e.g., `1.4` against a true `1`).
- `mae`: mean absolute error between reference and imputed dosages on
the masked positions, reported on the dosage scale (`0`–`2`) so it can
be read directly as average deviation per imputed call.
- `confusion`: confusion matrix with reference dosages on the rows and
imputed dosages on the columns. Diagonal entries are correct calls;
off-diagonal entries show the direction of each error.
- `p.confusion`: column-normalised version of `confusion` — each column
sums to one, answering *"given that the method imputed value k, what was
the true dosage?"*. Useful for spotting systematic biases such as
heterozygotes called as one of the homozygotes.

``` r
# evaluates the imputation misses
impute.misses(M_reference, M_NA, M_imputed)$markers
impute.misses(M_reference, M_NA, M_imputed)$individuals
``` 

`impute.misses()` returns a named list with two `data.table`s: `$markers`
summarises imputation failures **per marker** and `$individuals` does the
same **per individual**. Both tables are filtered to rows with at least
one miss and sorted by `f_miss` in descending order, so the worst
offenders appear at the top.

The two tables share the same numeric columns:

- `n_added_na`: number of values masked by `delete.random()` in that
marker (or individual).
- `na_on_ref`: number of values already missing in `M_reference` —
excluded from the miss count, since there is no truth to compare against.
- `n_misses`: number of masked positions where `M_imputed` disagrees
with `M_reference`.
- `f_miss`: `n_misses / n_added_na`, the per-marker/per-individual
failure rate among the positions that were actually masked.

In addition, `$markers` carries `marker` and `n_individuals` columns;
`$individuals` carries `individual` and `n_markers`. This makes it easy
to spot markers that are consistently hard to impute or individuals whose
missing calls are recovered less reliably than the rest.

``` r
# Comparative plot between the matrices
library(ggplot2)
library(scattermore)
# Plot only missing values in the original matrix
impute.plot(M_reference, NULL, NULL)
# Plot original plus the missing values generated
impute.plot(M_reference, M_NA, NULL)
# Plot missing values and imputed values (hits/misses)
impute.plot(M_reference, M_NA, M_imputed, plot.data = TRUE)
```

<img src="man/figures/impute_plot.png" alt="impute_plot" style="max-width: 650px; width: 100%; height: auto; display: block; margin: 0 auto;">

`impute.plot()` produces a visual diagnostic of the imputation,
overlaying every missing position on a marker (x-axis) × individual
(y-axis) grid. For the full call, the colour code is:

- **Black**: positions where `M_reference` itself is `NA`, so no truth
exists to score against.
- **Blue**: imputation **hits** — `M_imputed` matches `M_reference`
exactly.
- **Red**: imputation **misses** — `M_imputed` disagrees with
`M_reference`.

By default the function returns the `ggplot` object; setting
`plot.data = TRUE` additionally returns the underlying long-format
`data.table` (columns `row`, `col`, `colour`), useful when the user
wants to build a custom plot or compute summary statistics from the
hit/miss pattern.

### 2.c. Testing multiple NA proportions

When the user wants to scan a range of scenarios instead of testing one
configuration at a time, `test.impute()` provides a convenient wrapper
around the workflow described in 2.b. Internally, it loops over every
proportion of missing data supplied in `p.miss` and every method listed in
`methods`, calling `delete.random()` to mask the reference matrix, running
the chosen imputation method, and collecting the diagnostics from
`impute.summary()` / `impute.misses()` into a single tidy output. The
`seed` argument makes the random masking reproducible, so different
methods are compared on the same simulated missing pattern at each
proportion. The result is a one-shot benchmark that lets the user pick
the best-performing method (and tolerable missingness level) for their
genomic dataset.

``` r
set.seed(123)
M_reference <- geno.sealice[1:15, sort(sample(1:ncol(geno.sealice), 500))]
map_reference <- map.sealice[map.sealice$marker %in% colnames(M_reference), ]
# testing multiple methods and multiple proportions (p.miss) of missing data
test_imputation <- test.impute(
  M = M_reference,
  map = map_reference,
  methods = c("beagle", "mean"),
  seed = 123,
  p.miss = c(0.1, 0.2, 0.3)
)
```
`test.impute()` returns a named list with three components:

- `summary`: a list of three tidy `data.frame` — `jaccard`, `mae` and
`correlation` — each in long format with columns `p.miss`, `metric`,
`method` and `value`. This is the main object for comparing methods:
every row corresponds to one method evaluated at one missingness level,
ready to be plotted or aggregated.
- `results`: a nested list with the full diagnostics for every
combination of `p.miss` (outer level) and `method` (inner level). Each
leaf carries the per-run `metrics` block (the scalar values that fed
`summary`) plus the matrices and confusion tables produced by
`impute.summary()` and `impute.misses()`. Use this when you want to
inspect a specific run in detail.
- `error_log`: the same nested structure as `results`, but populated
only with the `p.miss` × `method` combinations that failed to run.
Methods that succeeded across all proportions appear in `results` and
are absent here.

## Bibliography

**B L Browning, Y Zhou, and S R Browning** (2018). *A one-penny imputed genome from next generation reference panels*. Am J Hum Genet 103(3):338-348. doi:[10.1016/j.ajhg.2018.07.015](https://doi.org/10.1016/j.ajhg.2018.07.015)

## Citation

If you use `ASRimpute` in your research, please cite it as:

> Souza, V.F., Galli, G., Murray, D., Gezan, S. (2025). *ASRimpute: Imputation of SNP marker matrices and its evaluation*. Version 0.1.0. VSN International, Hemel Hempstead, United Kingdom.

A BibTeX entry can be obtained at any time from R with:

``` r
citation("ASRimpute")
```

## Contact

Maintained by the VSN International team. For questions, bug reports or
feature requests, please open an issue on GitHub or contact:

- **Salvador Gezan** (maintainer) — [salvador.gezan@vsni.co.uk](mailto:salvador.gezan@vsni.co.uk)
- **Vander Fillipe de Souza** — [vander.souza@vsni.co.uk](mailto:vander.souza@vsni.co.uk)
- **Giovanni Galli** — [giovanni.galli@vsni.co.uk](mailto:giovanni.galli@vsni.co.uk)
- **Darren Murray** — [darren.murray@vsni.co.uk](mailto:darren.murray@vsni.co.uk)
- **General support** — [support@vsni.co.uk](mailto:support@vsni.co.uk)

## License

`ASRimpute` is released under the [MIT License](LICENSE.md).
Copyright © 2026 VSN International.
