# PastMoments

`PastMoments` reconstructs empirical means and variances of continuous traits
through phylogenetic time, conditionally on observed tip values. It implements
Brownian and stationary Ornstein--Uhlenbeck reconstructions and includes
clade-specific graphical summaries.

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

The corresponding OU interface is obtained by adding the suffix `_ou`, for
example `reconstruct_empirical_moments_ou()`.

Variance quantiles are optional. They require `Qapprox` for
`quantile_method = "qapprox"`, or `CompQuadForm` for the Davies and Liu methods.

## Before a CRAN submission

Replace the placeholder maintainer email in `DESCRIPTION`:

```text
email = "gilles.didier@replace-me.invalid"
```

Then run:

```r
devtools::document()
devtools::test()
devtools::check()
```
