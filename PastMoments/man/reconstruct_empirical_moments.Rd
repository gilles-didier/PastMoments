\name{reconstruct_empirical_moments}
\alias{reconstruct_empirical_mean}
\alias{reconstruct_empirical_variance}
\alias{reconstruct_empirical_moments}
\title{Reconstruct Brownian Empirical Moments}
\description{Reconstruct conditional empirical moments through time under a Brownian model.}
\usage{
reconstruct_empirical_mean(
  tree, trait, clades = NULL, times = NULL, n_times = 2000L,
  sigma2 = NULL, probs = c(0.25, 0.5, 0.75), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10
)

reconstruct_empirical_variance(
  tree, trait, clades = NULL, times = NULL, n_times = 2000L,
  sigma2 = NULL, probs = NULL,
  quantile_method = c("qapprox", "davies", "liu"), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10, eigen_tol = 1e-12,
  brownian_comparison = FALSE
)

reconstruct_empirical_moments(
  tree, trait, clades = NULL, times = NULL, n_times = 2000L,
  sigma2 = NULL, mean_probs = c(0.25, 0.5, 0.75),
  variance_probs = NULL,
  quantile_method = c("qapprox", "davies", "liu"), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10, eigen_tol = 1e-12,
  brownian_comparison = FALSE
)
}
\arguments{
  \item{tree}{A rooted phylogenetic tree of class \code{"phylo"} with branch lengths.}
  \item{trait}{Numeric tip values, preferably named by \code{tree$tip.label}.}
  \item{clades}{\code{NULL} for all lineages, a character vector for one focal set, or a named list of character vectors.}
  \item{times}{Positive times measured from the original root. If \code{NULL}, a regular grid is used.}
  \item{n_times}{Number of grid points when \code{times} is \code{NULL}.}
  \item{sigma2}{Brownian diffusion variance. If \code{NULL}, it is estimated by REML.}
  \item{probs}{Quantile probabilities. For the empirical variance, \code{NULL} skips quantile calculation.}
  \item{mean_probs}{Quantile probabilities for the empirical mean.}
  \item{variance_probs}{Quantile probabilities for the empirical variance, or \code{NULL}.}
  \item{quantile_method}{Quadratic-form quantile method: \code{"qapprox"}, \code{"davies"}, or \code{"liu"}.}
  \item{verbose}{Whether to display a progress bar.}
  \item{check_psd}{Whether to diagnose conditional covariance matrices numerically.}
  \item{psd_tol}{Relative tolerance for the positive-semidefiniteness diagnostic.}
  \item{eigen_tol}{Relative tolerance used in the quadratic-form decomposition.}
  \item{brownian_comparison}{Logical. If \code{TRUE}, compute the probability
  that an independent draw from the reconstructed conditional empirical
  variance exceeds an independent draw from the unconditional Brownian
  variance distribution at the same active lineages. This is a descriptive
  probability of superiority, not a p-value.}
}
\details{
The unknown Brownian root value is integrated out using the equivalent
re-rooting representation. Empirical-mean quantiles are Gaussian. Empirical-
variance expectations and variances are analytic; requested quantiles require
\pkg{Qapprox} or \pkg{CompQuadForm}, depending on \code{quantile_method}.
The expected empirical standard deviation \code{expected_sd} is
\eqn{E[\sqrt{V}\mid data]}. Internally, \eqn{Q=(n-1)V} is represented as a
weighted sum of independent noncentral chi-square variables plus a nonnegative
deterministic term. If \eqn{L} is its Laplace transform, the computation uses
\eqn{E[\sqrt{Q}]=\pi^{-1/2}\int_0^\infty t^{-1/2}\{-L'(t)\}\,dt} and
deterministic one-dimensional adaptive integration.
It differs from the root expected empirical variance
\code{sqrt_expected_variance}, \eqn{\sqrt{E[V\mid data]}}. Jensen's inequality
gives \eqn{E[\sqrt{V}\mid data] \leq \sqrt{E[V\mid data]}}; the difference is a
Jensen effect.

With \code{brownian_comparison = TRUE}, the unconditional covariance is computed
at exactly the same active points as the conditional reconstruction. Its root
value can be fixed arbitrarily because empirical variance uses only contrasts.
The difference of the two independent quadratic forms is evaluated
deterministically by Davies' algorithm, with Imhof's method as a fallback.
The resulting probability is not a test statistic and its null distribution
is not generally uniform.
}
\references{
Cressie, N. and Borkent, M. (1986). The moment generating function has its
moments. \emph{Journal of Statistical Planning and Inference}, 13, 337--344.
Proposition 5.
}
\value{
An object of class \code{empirical_moment_reconstruction}. Its \code{data}
component has one row per time and clade. Common columns are \code{time},
\code{clade}, \code{n_lineages}, \code{quantity}, \code{expectation}, and
\code{variance}. The object also contains the tree, aligned tip trait,
normalized clades, model information, and reconstruction settings. Variance
rows additionally contain \code{expected_variance},
\code{sqrt_expected_variance}, \code{expected_sd}, \code{jensen_ratio}, and
\code{jensen_gap}. The ratio is one when the variance is identically zero.
When requested, variance rows also contain \code{variance_superiority}.
}
\examples{
tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
trait <- c(a = 1, b = 2, c = 3, d = 4)
res <- reconstruct_empirical_moments(
  tree, trait, times = seq(0.25, 2, length.out = 8), sigma2 = 1,
  variance_probs = NULL
)
res

res_reference <- reconstruct_empirical_variance(
  tree, trait, times = seq(0.25, 2, length.out = 8), sigma2 = 1,
  brownian_comparison = TRUE
)
plot(res_reference, panels = c("tree", "variance", "comparison"))
}
