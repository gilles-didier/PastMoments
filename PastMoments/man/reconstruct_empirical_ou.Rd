\name{reconstruct_empirical_ou}
\alias{reconstruct_empirical_mean_ou}
\alias{reconstruct_empirical_variance_ou}
\alias{reconstruct_empirical_moments_ou}
\title{Reconstruct Ornstein--Uhlenbeck Empirical Moments}
\description{Reconstruct conditional empirical moments through time under an Ornstein--Uhlenbeck model.}
\usage{
reconstruct_empirical_mean_ou(
  tree, trait, alpha = NULL, clades = NULL, times = NULL,
  n_times = 2000L, sigma2 = NULL, alpha_bounds = NULL,
  alpha_grid_size = 80L, probs = c(0.25, 0.5, 0.75),
  verbose = FALSE, check_psd = FALSE, psd_tol = 1e-10
)

reconstruct_empirical_variance_ou(
  tree, trait, alpha = NULL, clades = NULL, times = NULL,
  n_times = 2000L, sigma2 = NULL, alpha_bounds = NULL,
  alpha_grid_size = 80L, probs = NULL,
  quantile_method = c("qapprox", "davies", "liu"), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10, eigen_tol = 1e-12
)

reconstruct_empirical_moments_ou(
  tree, trait, alpha = NULL, clades = NULL, times = NULL,
  n_times = 2000L, sigma2 = NULL, alpha_bounds = NULL,
  alpha_grid_size = 80L, mean_probs = c(0.25, 0.5, 0.75),
  variance_probs = NULL,
  quantile_method = c("qapprox", "davies", "liu"), verbose = FALSE,
  check_psd = FALSE, psd_tol = 1e-10, eigen_tol = 1e-12
)
}
\arguments{
  \item{tree}{A rooted phylogenetic tree of class \code{"phylo"} with branch lengths.}
  \item{trait}{Numeric tip values, preferably named by \code{tree$tip.label}.}
  \item{alpha}{Strictly positive OU attraction parameter, or \code{NULL} to estimate it.}
  \item{clades}{\code{NULL}, a character vector, or a named list of focal tip sets.}
  \item{times}{Positive times measured from the original root.}
  \item{n_times}{Number of grid points when \code{times} is \code{NULL}.}
  \item{sigma2}{Strictly positive OU diffusion variance, or \code{NULL} to estimate it.}
  \item{alpha_bounds}{Two positive bounds for the profile-likelihood search when \code{alpha} is \code{NULL}.}
  \item{alpha_grid_size}{Number of logarithmically spaced values used before local refinement.}
  \item{probs}{Quantile probabilities, or \code{NULL} for variance reconstruction without quantiles.}
  \item{mean_probs}{Quantile probabilities for the empirical mean.}
  \item{variance_probs}{Quantile probabilities for the empirical variance, or \code{NULL}.}
  \item{quantile_method}{Quadratic-form quantile method.}
  \item{verbose}{Whether to display a progress bar.}
  \item{check_psd}{Whether to diagnose conditional covariance matrices numerically.}
  \item{psd_tol}{Relative tolerance for the covariance diagnostic.}
  \item{eigen_tol}{Relative tolerance for the quadratic-form decomposition.}
}
\details{
The model uses a flat prior on the unknown stationary mean. If \code{alpha} is
\code{NULL}, it is selected by profile restricted likelihood. If \code{sigma2}
is \code{NULL}, the stationary variance is profiled analytically and converted
to the OU diffusion variance. Estimates and the alpha profile are stored as
attributes of the returned object.
}
\value{A data frame of class \code{empirical_moment_reconstruction}.}
\examples{
tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,d:1):1);")
trait <- c(a = 1, b = 2, c = 3, d = 4)
res <- reconstruct_empirical_moments_ou(
  tree, trait, alpha = 0.5, sigma2 = 1,
  times = seq(0.25, 2, length.out = 8), variance_probs = NULL
)
res
}
