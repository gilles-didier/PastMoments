\name{plot_empirical_mean}
\alias{plot_empirical_mean}
\alias{plot_empirical_mean_with_empirical_sd}
\title{Plot the Reconstructed Empirical Mean}
\description{Plot a reconstructed empirical mean and its conditional uncertainty.}
\usage{
plot_empirical_mean(
  x, clades = NULL, colors = NULL, palette = "Dark 3",
  interval = c("ribbon", "lines", "both", "none"),
  interval_probs = NULL, interval_alpha = 0.14,
  halo_style = c("solid", "hatched"), hatch_density = 18,
  hatch_angle = 45, hatch_lwd = 0.7, hatched_outline = TRUE,
  hatched_outline_lty = 2, hatched_outline_lwd = 0.8,
  hatched_outline_alpha = 0.75, time_start = NULL, xlim = NULL,
  ylim = NULL, xlab = NULL, ylab = "Empirical mean",
  time_scale = c("from_root", "before_present"), present_time = NULL,
  draw_x_axis = TRUE, bands = NULL, n_bands = 0L,
  band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
  legend_pos = "topright", expectation_lwd = 2, cex.lab = 1.35,
  cex.axis = 1, cex.legend = 1, ...
)

plot_empirical_mean_with_empirical_sd(
  x, clades = NULL, colors = NULL, palette = "Dark 3",
  envelope = c("ribbon", "lines", "both", "none"),
  spread = c("sqrt_expected_variance", "expected_sd", "none"),
  envelope_alpha = 0.14, halo_style = c("hatched", "solid"),
  hatch_density = 18, hatch_angle = 45, hatch_lwd = 0.7,
  hatched_outline = TRUE, hatched_outline_lty = 2,
  hatched_outline_lwd = 0.8, hatched_outline_alpha = 0.75,
  envelope_lwd = 0.8, envelope_lty = 3, time_start = NULL,
  xlim = NULL, ylim = NULL, xlab = NULL, ylab = "Empirical mean",
  time_scale = c("from_root", "before_present"), present_time = NULL,
  draw_x_axis = TRUE, bands = NULL, n_bands = 0L,
  band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
  legend_pos = "topright", spread_legend = FALSE,
  spread_legend_pos = "topleft", expectation_lwd = 2, cex.lab = 1.35,
  cex.axis = 1, cex.legend = 1, ylim_expand = 0.06, ...
)
}
\arguments{
  \item{x}{A reconstruction object containing the empirical mean. The spread plot also requires the empirical variance.}
  \item{clades}{Optional clade names to display.}
  \item{colors, palette}{Clade colours or an HCL palette name.}
  \item{interval, envelope}{How to draw the conditional interval or empirical-spread envelope.}
  \item{spread}{Empirical-spread quantity: root expected empirical variance,
  expected empirical standard deviation, or no envelope.}
  \item{interval_probs}{Two available quantile probabilities defining the interval.}
  \item{interval_alpha, envelope_alpha}{Transparency of filled regions.}
  \item{halo_style}{Whether filled regions are solid or hatched.}
  \item{hatch_density, hatch_angle, hatch_lwd}{Hatching controls.}
  \item{hatched_outline, hatched_outline_lty, hatched_outline_lwd, hatched_outline_alpha}{Outline controls for hatched regions.}
  \item{envelope_lwd, envelope_lty}{Line width and type for envelope boundaries.}
  \item{time_start, xlim, ylim}{Displayed time and value ranges.}
  \item{xlab, ylab}{Axis labels.}
  \item{time_scale}{Whether the horizontal axis is measured from the root or before the present.}
  \item{present_time}{Present time used by the reverse time scale.}
  \item{draw_x_axis}{Whether to draw the horizontal axis.}
  \item{bands, n_bands, band_color}{Optional alternating time bands.}
  \item{legend_pos}{Legend position, or \code{FALSE}.}
  \item{spread_legend}{Whether to identify the empirical-spread envelope in a
  separate legend, explicitly as spread among lineages rather than uncertainty
  about the empirical mean.}
  \item{spread_legend_pos}{Position of the empirical-spread legend.}
  \item{expectation_lwd}{Width of the expectation curve.}
  \item{cex.lab, cex.axis, cex.legend}{Text scaling parameters.}
  \item{ylim_expand}{Relative expansion of an automatically computed vertical range.}
  \item{...}{Additional graphical arguments.}
}
\value{An invisible list containing plotting metadata.}
\details{
The envelope represents expected empirical spread among lineages and is not an
uncertainty interval for the empirical mean. The historical default uses the
root expected empirical variance, \eqn{\sqrt{E[V\mid data]}}. Setting
\code{spread = "expected_sd"} uses \eqn{E[\sqrt{V}\mid data]}, which is no
larger by Jensen's inequality.
}
