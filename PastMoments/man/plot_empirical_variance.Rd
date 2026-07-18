\name{plot_empirical_variance}
\alias{plot_empirical_variance}
\title{Plot the Reconstructed Empirical Variance}
\description{Plot a reconstructed empirical variance and its conditional uncertainty.}
\usage{
plot_empirical_variance(
  x, clades = NULL, colors = NULL, palette = "Dark 3",
  interval = c("ribbon", "lines", "both", "none"),
  interval_probs = NULL, interval_alpha = 0.14,
  halo_style = c("solid", "hatched"), hatch_density = 18,
  hatch_angle = 45, hatch_lwd = 0.7, hatched_outline = TRUE,
  hatched_outline_lty = 2, hatched_outline_lwd = 0.8,
  hatched_outline_alpha = 0.75, show_median = TRUE,
  time_start = NULL, xlim = NULL, ylim = NULL, xlab = NULL,
  ylab = "Empirical variance",
  time_scale = c("from_root", "before_present"), present_time = NULL,
  draw_x_axis = TRUE, bands = NULL, n_bands = 0L,
  band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
  legend_pos = "topright", summary_legend = TRUE,
  summary_legend_pos = "topleft", expectation_lwd = 2,
  median_lwd = 1.3, median_lty = 2, cex.lab = 1.35,
  cex.axis = 1, cex.legend = 1, ...
)
}
\arguments{
  \item{x}{A reconstruction object containing the empirical variance.}
  \item{clades}{Optional clade names to display.}
  \item{colors, palette}{Clade colours or an HCL palette name.}
  \item{interval, interval_probs, interval_alpha}{Controls for a quantile interval.}
  \item{halo_style, hatch_density, hatch_angle, hatch_lwd}{Filled-region and hatching controls.}
  \item{hatched_outline, hatched_outline_lty, hatched_outline_lwd, hatched_outline_alpha}{Outline controls for hatched regions.}
  \item{show_median}{Whether to draw an available median.}
  \item{time_start, xlim, ylim}{Displayed ranges.}
  \item{xlab, ylab}{Axis labels.}
  \item{time_scale, present_time}{Horizontal time convention and present time.}
  \item{draw_x_axis}{Whether to draw the horizontal axis.}
  \item{bands, n_bands, band_color}{Optional alternating time bands.}
  \item{legend_pos, summary_legend, summary_legend_pos}{Legend controls.}
  \item{expectation_lwd, median_lwd, median_lty}{Curve style controls.}
  \item{cex.lab, cex.axis, cex.legend}{Text scaling parameters.}
  \item{...}{Additional graphical arguments.}
}
\value{An invisible list containing plotting metadata.}
