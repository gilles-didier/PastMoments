# PastMoments 0.0.0.9000

* Initial package structure.
* Brownian reconstruction of empirical means and variances.
* Added `make_tips_contemporaneous()` to align selected tips by changing only
  their terminal branches.
* Optional quadratic-form quantiles and clade-aware plotting functions.
* Added deterministic reconstruction of the expected empirical standard
  deviation, Jensen diagnostics, and selectable empirical-spread envelopes.
* Consolidated reconstruction graphics into the standard `plot()` method,
  with selectable tree, mean, and variance panels and shared or panel-specific
  style lists. Removed the redundant exported plotting functions.
* Reconstruction results are now self-contained list objects holding their
  data, tree, aligned trait, clades, model, and calculation settings. `plot()`
  reads these inputs directly from the result.
* Mean plotting now separates the central curve (`mean_display`), envelope
  quantity (`mean_envelope`), and envelope rendering
  (`mean_envelope_style`). Variance central curves are selected with
  `variance_display`; the former interval and median options were replaced by
  the corresponding envelope and display options.
* Renamed the plot argument `time_scale` to `time_orientation`.
* Added the exact unconditional Brownian empirical-variance reference,
  enabled with `brownian_comparison = TRUE`, optional time-dependent
  `variance_superiority` output, and an optional `"comparison"` entry in
  `plot()`'s `panels` argument.
