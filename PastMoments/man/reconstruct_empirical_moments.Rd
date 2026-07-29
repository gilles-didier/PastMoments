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
  disparity_level = FALSE
)

reconstruct_empirical_moments(
  tree, trait, clades = NULL, times = NULL, n_times = 2000L,
  sigma2 = NULL, mean_probs = c(0.25, 0.5, 0.75),
  variance_probs = NULL,
  quantile_method = c("qapprox", "davies", "liu"), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10, eigen_tol = 1e-12,
  disparity_level = FALSE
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
  \item{disparity_level}{Logical. If \code{TRUE}, compute the probability
  that an independent draw from the reconstructed conditional empirical
  variance exceeds an independent draw from the unconditional Brownian
  variance distribution at the same active lineages. This is a descriptive
  probability of superiority, not a p-value.}
}
\details{
All three functions reconstruct conditional empirical quantities through time
under the same Brownian model. At each requested time and for each clade, they
identify the active lineages and condition their trait distribution on the
observed tip values. The unknown Brownian root value is integrated out. When
\code{sigma2} is not supplied, it is estimated once by REML.

\code{reconstruct_empirical_mean()} returns the expectation, variance, and
requested Gaussian quantiles of the empirical mean.
\code{reconstruct_empirical_variance()} returns the expectation and variance
of the empirical variance, together with the expected empirical standard
deviation \code{expected_sd}, equal to
\eqn{E[\sqrt{V}\mid data]}. Variance quantiles are optional because they require
numerical evaluation of a Gaussian quadratic-form distribution.
\code{reconstruct_empirical_moments()} computes both sets of quantities in one
traversal of the time grid.

When \code{disparity_level = TRUE}, variance rows additionally report the
probability that an independent draw from the conditional empirical-variance
distribution exceeds an independent draw from the corresponding unconditional
Brownian distribution. This is a descriptive probability, not a p-value.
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
rows additionally contain \code{expected_variance} and \code{expected_sd}.
When requested, variance rows also contain \code{disparity_level}.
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
  disparity_level = TRUE
)
plot(res_reference, panels = c("tree", "variance", "disparity"))
}
