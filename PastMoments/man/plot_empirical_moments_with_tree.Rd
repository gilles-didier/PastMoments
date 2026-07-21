\name{plot_empirical_moments_with_tree}
\alias{plot_empirical_moments_with_tree}
\title{Plot a Tree, Tip Traits, and Reconstructed Empirical Moments}
\description{Display a phylogenetic tree, tip traits, and reconstructed empirical moments together.}
\usage{
plot_empirical_moments_with_tree(
  x, tree, trait, clades = NULL, colors = NULL, palette = "Dark 3",
  include_stem = FALSE, other_edge_color = "grey80",
  other_tip_color = "grey50", overlap_color = "black",
  overlap_policy = c("mixed", "first", "last"),
  mean_display = c("conditional_quantiles", "empirical_sd"),
  mean_spread = c("sqrt_expected_variance", "expected_sd", "none"),
  mean_spread_legend = FALSE,
  show_variance_panel = TRUE,
  mean_interval = c("ribbon", "lines", "both", "none"),
  variance_interval = c("ribbon", "lines", "both", "none"),
  mean_interval_probs = NULL, variance_interval_probs = NULL,
  mean_halo_style = NULL,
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
  tree_lwd = 1, trait_lwd = 1, trait_axis = TRUE,
  trait_axis_label = "Trait value",
  legend_pos = "topright", cex.lab = 1.35, cex.axis = 1,
  cex.legend = 1, tree_fraction = NULL, tree_height = 1.2,
  moment_height = 1.1, left_margin = 4.2, right_margin = 0.6, ...
)
}
\arguments{
  \item{x}{A reconstruction object.}
  \item{tree}{The rooted phylogenetic tree used for reconstruction.}
  \item{trait}{Observed tip values.}
  \item{clades}{Clades to colour; by default, the clades stored in \code{x}.}
  \item{colors, palette}{Clade colours or an HCL palette name. When no clade is specified, black is used by default.}
  \item{include_stem}{Whether to colour the stem ancestral to a focal crown group.}
  \item{other_edge_color, other_tip_color}{Colours outside focal clades.}
  \item{overlap_color, overlap_policy}{How overlapping clade memberships are displayed.}
  \item{mean_display}{Conditional quantiles or expected empirical spread around the mean.}
  \item{mean_spread}{Empirical-spread quantity used around the mean. The default
  preserves the historical root expected empirical variance.}
  \item{mean_spread_legend}{Whether to identify the envelope explicitly as
  empirical spread among lineages rather than uncertainty about the mean.}
  \item{show_variance_panel}{Whether to include the variance panel.}
  \item{mean_interval, variance_interval}{Interval display modes.}
  \item{mean_interval_probs, variance_interval_probs}{Requested interval probabilities.}
  \item{halo_style}{Common solid or hatched style for both moment panels.}
  \item{mean_halo_style, variance_halo_style}{Panel-specific styles; explicitly supplied values take priority over \code{halo_style}.}
  \item{halo_alpha}{Common transparency for both moment panels.}
  \item{mean_halo_alpha, variance_halo_alpha}{Panel-specific transparencies; explicitly supplied values take priority over \code{halo_alpha}.}
  \item{hatch_density, hatch_angle, hatch_lwd}{Hatching controls.}
  \item{hatched_outline, hatched_outline_lty, hatched_outline_lwd, hatched_outline_alpha}{Outline controls.}
  \item{show_variance_median}{Whether to show an available variance median.}
  \item{time_start, xlim, mean_ylim, variance_ylim}{Displayed ranges.}
  \item{time_scale, present_time}{Horizontal time convention and present time.}
  \item{bands, n_bands, band_color}{Optional alternating time bands.}
  \item{tree_lwd, trait_lwd}{Widths of tree edges and terminal trait bars.}
  \item{trait_axis}{Whether to draw the trait-value axis.}
  \item{trait_axis_label}{Label for the trait-value axis, or \code{NULL} for none.}
  \item{legend_pos}{Clade legend position. The redundant \code{all} legend is omitted when no clade is specified.}
  \item{cex.lab, cex.axis, cex.legend}{Text scaling parameters.}
  \item{tree_fraction}{Optional fraction of figure height assigned to the tree row.}
  \item{tree_height, moment_height}{Relative layout heights when \code{tree_fraction} is \code{NULL}.}
  \item{left_margin, right_margin}{Panel margins.}
  \item{...}{Additional arguments forwarded to the moment-panel functions.}
}
\value{An invisible list containing plotting and layout metadata.}
