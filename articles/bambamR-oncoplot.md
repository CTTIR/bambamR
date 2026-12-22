# Creating Onco Plots with bambamR

![bambamR logo](figures/logo.svg)![bambamR logo](figures/logo-dark.svg)

The Zenodo DOI `10.5281/zenodo.21889924` is reserved for `bambamR` and
will resolve after publication.

[![R-CMD-check](https://github.com/CTTIR/bambamR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/CTTIR/bambamR/actions/workflows/R-CMD-check.yaml)
[![pkgdown](https://github.com/CTTIR/bambamR/actions/workflows/pkgdown.yaml/badge.svg)](https://cttir.github.io/bambamR/)
[![Codecov test
coverage](https://codecov.io/gh/CTTIR/bambamR/branch/main/graph/badge.svg)](https://app.codecov.io/gh/CTTIR/bambamR?branch=main)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/bambamR)](https://cran.r-project.org/package=bambamR)
[![CRAN downloads
total](https://cranlogs.r-pkg.org/badges/grand-total/bambamR)](https://cran.r-project.org/package=bambamR)
[![License:
MIT](https://img.shields.io/badge/license-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)

## Overview

The
[`bb_oncoplot()`](https://cttir.github.io/bambamR/reference/bb_oncoplot.md)
function creates publication-ready onco plots (waterfall plots) showing
the mutation landscape across samples. The plot is constructed entirely
with ggplot2 and returned as a modifiable ggplot object.

``` r

library(bambamR)
#> bambamR: Optional Bioconductor engines are installed
library(ggplot2)
```

## Input Data Format

[`bb_oncoplot()`](https://cttir.github.io/bambamR/reference/bb_oncoplot.md)
accepts two input formats:

### Simple format

A data.frame with columns `sample`, `gene`, and `mutation_type`:

``` r

# Load bundled example mutation data
ex <- bb_example_mutations()
mut_data <- ex$mutations
clinical_data <- ex$clinical
head(mut_data)
#>     sample   gene     mutation_type
#> 1 TCGA-021   NRAS      In_Frame_Ins
#> 2 TCGA-037 PIK3CA Missense_Mutation
#> 3 TCGA-037   BRAF       Splice_Site
#> 4 TCGA-031 PIK3CA   Frame_Shift_Ins
#> 5 TCGA-042    RB1 Missense_Mutation
#> 6 TCGA-008   NRAS Missense_Mutation
```

### MAF format

A data.frame with MAF-style columns: `Hugo_Symbol`,
`Tumor_Sample_Barcode`, `Variant_Classification`.

## Basic Oncoplot

``` r

bb_oncoplot(mut_data, n_genes = 10)
```

![Oncoplot of the ten most frequently mutated genes with tiles coloured
by mutation type, the percentage of mutated samples per gene and
marginal bar
charts.](bambamR-oncoplot_files/figure-html/basic-oncoplot-1.png)

## Customizing Colours

Pass a named character vector to `mutation_colors`:

``` r

my_colors <- c(
  "Missense_Mutation" = "#3182BD",
  "Nonsense_Mutation" = "#E6550D",
  "Frame_Shift_Del"   = "#31A354",
  "Frame_Shift_Ins"   = "#756BB1",
  "Splice_Site"       = "#DE2D26",
  "In_Frame_Del"      = "#636363",
  "Multi_Hit"         = "#FDAE6B",
  "Other"             = "#BDBDBD"
)

bb_oncoplot(mut_data, n_genes = 10, mutation_colors = my_colors)
```

![The same oncoplot drawn with a user-supplied colour for each mutation
type.](bambamR-oncoplot_files/figure-html/custom-colors-1.png)

## Selecting Specific Genes

``` r

bb_oncoplot(mut_data, genes = c("TP53", "KRAS", "PIK3CA", "BRAF", "EGFR"))
```

![Oncoplot restricted to the five genes TP53, KRAS, PIK3CA, BRAF and
EGFR.](bambamR-oncoplot_files/figure-html/select-genes-1.png)

## Adding Clinical Annotations

Provide a data.frame with sample annotations:

``` r

# Use the bundled clinical annotations
bb_oncoplot(mut_data, n_genes = 8, annotation_df = clinical_data)
```

![Oncoplot of eight genes with clinical annotation tracks for each
sample below the mutation
tiles.](bambamR-oncoplot_files/figure-html/annotations-1.png)

## Sorting Options

Sort samples by mutation frequency (default) or by co-occurrence
clustering:

``` r

bb_oncoplot(mut_data, n_genes = 8, sort_by = "cluster")
```

![Oncoplot of eight genes with samples ordered by co-occurrence
clustering instead of mutation
frequency.](bambamR-oncoplot_files/figure-html/sort-cluster-1.png)

## Customizing with ggplot2

The ggplot object returned by
[`bb_oncoplot()`](https://cttir.github.io/bambamR/reference/bb_oncoplot.md)
can be customised further. The legend is laid out in three columns for
its default position below the plot; reset the layout when you move it:

``` r

p <- bb_oncoplot(mut_data, n_genes = 8, show_barplot = FALSE,
                 title = "Mutation Landscape")
p + theme(legend.position = "right") +
  guides(fill = guide_legend(ncol = 1))
```

![Oncoplot without marginal bar charts, titled Mutation Landscape, with
a one-column legend moved to the
right.](bambamR-oncoplot_files/figure-html/customize-1.png)

## Exporting Publication-Quality Figures

``` r

p <- bb_oncoplot(mut_data, n_genes = 15, title = "Cohort Mutation Landscape")
ggsave("oncoplot.pdf", p, width = 12, height = 8, dpi = 300)
ggsave("oncoplot.png", p, width = 12, height = 8, dpi = 300)
```
