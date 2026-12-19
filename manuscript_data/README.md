# Source data for the revised EIGCM manuscript

The numerical files for the revised manuscript are in [revision/](revision/).
Download the [data archive](EIGCM_manuscript_source_data.zip) or browse the
[Excel index and summary tables](EIGCM_manuscript_data_summary.xlsx).
The [inventory](revision/inventory.csv) gives file sizes, row counts and SHA-256 checksums.
The ZIP contains the same revision files, this guide and the workbook.

| Manuscript item | Files and scope |
| --- | --- |
| Figs. 6–9 | [Annual paired DGP predictions](revision/figures/) for two representative views in each of C1–C4. Blank fields denote unavailable predictions. |
| Fig. 10 | [Two-view and multi-view errors](revision/figures/fig10_errors.csv). Panels a and b pool the hourly pairs in Figs. 6–9. Panels c and d use 520 position–direction combinations and 36 reference hours. |
| Figs. 11–13 | [Event scores](revision/figures/fig11/), [RMSE by reference DGP](revision/figures/fig12/) and [RMSE by viewpoint](revision/figures/fig13/). |
| Figs. 14–16 | [Contrast index and low-index diagnostics](revision/figures/fig14/), [C2 matched G, vertical eye illuminance and Z](revision/figures/fig15/) and [narrow-prism comparison](revision/figures/fig16/). The Fig. 15 cohort contains 5,046 matched pairs. Its G axis divides G by 10⁸. |
| Figs. 17–18 | [Illuminance diagnostics](revision/figures/fig17/) and [stage and total wall times](revision/figures/fig18/). The Fig. 18 comparison uses the revision runs of EIGCM and the archived Raytraverse runs. |
| Main tables | [Tables 1–5](revision/tables/) contain the values and labels as printed in the manuscript. |
| Appendix A | [C1 and C2 shell examples](revision/appendix_A/). Set EIGCM_CASE_ROOT to the production case input directory and, for C1, EIGCM_TDS_ROOT to the directory containing the precomputed south and west TDS matrices. The scripts use the revised Radiance tools on PATH. The [bundled case configurations](../cases/) provide separate scheduler examples. |
| Appendix C | [Sampling accuracy, repeated timings and the four parameter sweeps](revision/appendix_C/). For Fig. C.1a use figC1a_peak_accuracy.csv, normalized to the 1,024 × 1,024 explicit-BTDF quadrature. The exploratory narrow_peak_results.csv uses an earlier reference. Fig. C.1b uses the arithmetic mean of seven measured runs in bsdf_timing_means.csv. The C3 annual file contains all 4,399 solar columns at fixed vertical eye illuminance. |
| Appendix D | [Resolution checks](revision/appendix_D/) for the partially obscured disk, C1 reflection, C2 prismatic transmission and C3 transmission. [Table D.1](revision/tables/table_D_1.csv) retains manuscript rounding. |
| Appendix E and supplemental figures | [Scaling and accuracy–runtime measurements](revision/appendix_E/scaling_accuracy/) for E.1/S1 and E.2/S2, [BSDF evaluation](revision/appendix_E/bsdf_evaluation/), [solar-sampling profiles](revision/appendix_E/solar_sampling/) and [component errors and substitutions](revision/appendix_E/component_checks/). For the substitution tables use the G-method and Ev-method columns. The NPZ contains C2 arrays ordered by 520 views and 36 solar columns. |

DGP and Z are dimensionless. Vertical eye illuminance is in lux. Timing files
identify seconds and the measured stage or workflow. Annual and multi-view
comparisons use different time sets. The component-substitution tests also
apply their own paired-sample criteria. Use the sample counts reported in
each file. The figure directories contain numerical plotting data and
summary statistics; they do not constitute an archive of the rendered HDR images.

[Pre-revision CSVs](pre_revision/csv/) are retained for comparison. The
[September snapshot](https://github.com/a200626190111/EIGCM/tree/1d0d12490989352d6a8b202bfa5ff88e7b0ba3ec/manuscript_data)
contains the corresponding original workbook and ZIP.
