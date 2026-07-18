\name{empirical_moment_reconstruction}
\alias{print.empirical_moment_reconstruction}
\alias{plot.empirical_moment_reconstruction}
\title{Methods for Empirical-Moment Reconstructions}
\description{Print or plot an empirical-moment reconstruction object.}
\usage{
\method{print}{empirical_moment_reconstruction}(x, ..., n = 10L)

\method{plot}{empirical_moment_reconstruction}(x, ...)
}
\arguments{
  \item{x}{An object of class \code{empirical_moment_reconstruction}.}
  \item{...}{Additional arguments passed to the selected print or plotting method.}
  \item{n}{Maximum number of rows printed.}
}
\details{
The plot method dispatches to the mean, variance, or combined-panel plotting
function according to the quantities contained in \code{x}.
}
\value{The print method returns \code{x} invisibly. Plot methods return plotting metadata invisibly.}
