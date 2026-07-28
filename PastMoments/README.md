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

## Expected empirical standard deviation

For an empirical variance `V(t)`, variance reconstruction rows include:

- `expected_variance`: `E[V(t) | data]`;
- `sqrt_expected_variance`: the root expected empirical variance
  `sqrt(E[V(t) | data])`;
- `expected_sd`: the expected empirical standard deviation
  `E[sqrt(V(t)) | data]`;
- `jensen_ratio`: `expected_sd / sqrt_expected_variance`;
- `jensen_gap`: `sqrt_expected_variance - expected_sd`.

The ratio is defined as one when `V(t)` is identically zero. Because square root
is concave, Jensen's inequality gives
`E[sqrt(V(t)) | data] <= sqrt(E[V(t) | data])`. The gap between these quantities
is therefore a Jensen effect. In particular, `sqrt(E[V(t) | data])` is not the
expected standard deviation.

`expected_sd` is evaluated without simulation. Internally,
`Q = (n - 1) V` is represented as a weighted sum of independent noncentral
chi-square variables plus a nonnegative deterministic term. With `L(t)` its
Laplace transform, the computation uses

```text
E[sqrt(Q)] = 1/sqrt(pi) integral_0^infinity t^(-1/2) {-L'(t)} dt,
L(t) = exp(-c t) product_j (1 + 2 lambda_j t)^(-1/2)
       exp{-lambda_j b_j^2 t / (1 + 2 lambda_j t)}.
```

This fractional-moment identity is Proposition 5 of Cressie and Borkent
(1986), *The moment generating function has its moments*, Journal of
Statistical Planning and Inference 13:337--344. It is evaluated using
deterministic one-dimensional adaptive integration. The existing mean-spread
plot retains the root expected empirical variance by default. Select the new
quantity explicitly with:

```r
plot(
    result,
    panels = "mean",
    mean_envelope = "expected_sd",
    mean_envelope_legend = TRUE
)
```

This envelope describes expected empirical spread among contemporaneous
lineages. It is not an uncertainty interval for the empirical mean. Use
Use `mean_envelope = "none"` to suppress it. The central curve is controlled
independently with `mean_display = "expectation"` or `"none"`. Likewise,
`variance_display` selects `"both"`, `"expectation"`, `"median"`, or `"none"`.

All reconstruction graphics use the standard `plot()` method. Reconstruction
objects retain their tree, aligned tip trait and normalized clades, so plots
need no separate biological inputs:

```r
plot(result, panels = "variance")
plot(
    result,
    panels = c("tree", "mean", "variance")
)
```

Common moment-panel aesthetics are supplied through `common_style`; values in
`mean_style` and `variance_style` override them for one panel. Tree-specific
settings belong in `tree_style`.

## Unconditional Brownian variance reference

The optional Brownian reference compares two independent variables at exactly
the same active lineages:

1. the reconstructed empirical variance conditional on the observed tips;
2. the unconditional empirical variance under Brownian motion with the same
   `sigma2`.

Enable it during reconstruction and request its separate plot panel:

```r
result_reference <- reconstruct_empirical_moments(
    tree,
    trait,
    times = seq(0.1, 2, length.out = 50),
    sigma2 = 1,
    brownian_comparison = TRUE
)

plot(
    result_reference,
    panels = c("tree", "mean", "variance", "comparison")
)
```

Variance rows then contain `variance_superiority`, equal to
`P(reconstructed variance > Brownian variance)` for independent draws from the
conditional and unconditional distributions. The calculation uses Davies'
algorithm with Imhof's method as a deterministic fallback. It is a descriptive
probability of superiority, not a p-value, and its null distribution is not
generally uniform.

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
The Brownian reference requires `CompQuadForm`.

## Before a CRAN submission

Run:

```r
devtools::document()
devtools::test()
devtools::check()
```
