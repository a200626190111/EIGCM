# Sparse glare cross term

For each retained explicit source, the existing contrast is
`L_exp^2 * Omega / P^2`, using the old source mean and position index. The
optional correction adds `2 * L_exp * sum_i(L_res(dir_i) * omega_i) / P^2`.
The original samples and angular weights are reused. The corresponding
Reinhart bin is looked up for each window; the summed residual luminance is
clamped at zero without applying the glare-source threshold to it. The
lookup uses the same flux-to-luminance normalization as the background
estimator.

1. Run `ttsuncontrast` (clustered modes), `specularcontrast`, and/or
   `directlobecontrast` with their existing options plus
   `--cross-term-output <file>`. Continue to retain their scalar matrices.
2. Sum the desired scalar matrices as before and pass that sum as
   `dcglare2 -wSpecularContrast <matrix>`. Add one
   `-wCrossTermSamples <file>` per included estimator. Files must use the
   identical view order, solar-column order, and dimensions as the matrices.
   For `directlobecontrast`, the sample file corresponds to its primary
   output; use `--sun-only` or `--lobe-only` for a single component.

These options are off by default. No rays are added and source detection,
source grouping, and vertical eye illuminance stay unchanged. The batch
direct-sun calculation uses the solar center and its estimated visible solid
angle; the adaptive disk uses the retained directions of its visible cells.
The legacy `-wVisibleSun` contribution is not covered by a sample file.

This is a fixed-source background/explicit correction, not a recomputation
of glare sources from the combined luminance field. It does not add the
background squared term again or combine overlaps between independently
identified explicit sources.
