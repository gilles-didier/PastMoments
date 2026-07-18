# PastMoments

`PastMoments` reconstructs empirical means and variances of continuous traits
through phylogenetic time under Brownian models, conditionally on observed tip
values. It includes clade-specific graphical summaries.

## Installation

From the package directory:

```r
install.packages(".", repos = NULL, type = "source")
```

or from the source archive:

```r
install.packages(
    "PastMoments_0.0.0.9000.tar.gz",
    repos = NULL,
    type = "source"
)
```

## Minimal example

```r
library(PastMoments)

tree <- ape::read.tree(
    text = "((a:1,b:1):1,(c:1,d:1):1);"
)
trait <- c(a = 1, b = 2, c = 3, d = 4)

result <- reconstruct_empirical_moments(
    tree,
    trait,
    times = seq(0.1, 2, length.out = 50),
    sigma2 = 1
)

print(result)
plot(result)
```

Selected non-contemporaneous tips can be aligned before reconstruction by
changing only their terminal branches:

```r
non_contemporaneous_tree <- ape::read.tree(
    text = "((a:1,b:0.5):1,(c:0.25,d:1):1);"
)
tree <- make_tips_contemporaneous(
    non_contemporaneous_tree,
    c("a", "b", "c", "d")
)
```

Variance quantiles are optional. They require `Qapprox` for
`quantile_method = "qapprox"`, or `CompQuadForm` for the Davies and Liu methods.

## Before a CRAN submission

Run:

```r
devtools::document()
devtools::test()
devtools::check()
```
