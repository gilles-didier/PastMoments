\name{plot_empirical_moments}
\alias{plot_empirical_moments}
\title{Plot Empirical Mean and Variance in Aligned Panels}
\description{Plot reconstructed empirical means and variances in aligned panels.}
\usage{
plot_empirical_moments(
  x, clades = NULL, colors = NULL, palette = "Dark 3",
  mean_interval = c("ribbon", "lines", "both", "none"),
  variance_interval = c("ribbon", "lines", "both", "none"),
  mean_interval_probs = NULL, variance_interval_probs = NULL,
  mean_halo_style = c("solid", "hatched"),
  variance_halo_style = c("solid", "hatched"), halo_style = NULL,
  mean_halo_alpha = 0.14, variance_halo_alpha = 0.14,
  halo_alpha = NULL, hatch_density = 18, hatch_angle = 45,
  hatch_lwd = 0.7, hatched_outline = TRUE,
  hatched_outline_lty = 2, hatched_outline_lwd = 0.8,
  hatched_outline_alpha = 0.75, show_variance_median = TRUE,
  time_start = NULL, xlim = NULL, mean_ylim = NULL,
  variance_ylim = NULL,
  time_scale = c("from_root", "before_present"), present_time = NULL,
  bands = NULL, n_bands = 0L,
  band_color = grDevices::adjustcolor("grey", alpha.f = 0.1),
  legend_pos = "topright", cex.lab = 1.35, cex.axis = 1,
  cex.legend = 1, panel_heights = c(1, 1), ...
)
}
\arguments{
  \item{x}{A reconstruction object containing both empirical quantities.}
  \item{clades}{Optional clade names to display.}
  \item{colors, palette}{Clade colours or an HCL palette name.}
  \item{mean_interval, variance_interval}{Display modes for the two intervals.}
  \item{mean_interval_probs, variance_interval_probs}{Requested interval probabilities.}
  \item{halo_style}{Common solid or hatched style for both intervals.}
  \item{mean_halo_style, variance_halo_style}{Panel-specific styles; explicitly supplied values take priority over \code{halo_style}.}
  \item{halo_alpha}{Common transparency for both intervals.}
  \item{mean_halo_alpha, variance_halo_alpha}{Panel-specific transparencies; explicitly supplied values take priority over \code{halo_alpha}.}
  \item{hatch_density, hatch_angle, hatch_lwd}{Hatching controls.}
  \item{hatched_outline, hatched_outline_lty, hatched_outline_lwd, hatched_outline_alpha}{Outline controls.}
  \item{show_variance_median}{Whether to display the variance median when available.}
  \item{time_start, xlim, mean_ylim, variance_ylim}{Displayed ranges.}
  \item{time_scale, present_time}{Horizontal time convention and present time.}
  \item{bands, n_bands, band_color}{Optional alternating time bands.}
  \item{legend_pos}{Clade legend position.}
  \item{cex.lab, cex.axis, cex.legend}{Text scaling parameters.}
  \item{panel_heights}{Relative heights of the mean and variance panels.}
  \item{...}{Additional graphical arguments.}
}
\value{An invisible list containing plotting metadata for both panels.}
