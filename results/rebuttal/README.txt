FLiPS — Additional experimental evidence from the revision
========================================================
The following directories contain archived results and derived summaries
supporting the final paper and supplementary materials. The release provides
execution commands for the original submission's FLiPS experiments.
Additional revision experiments are documented here by their saved evidence,
rather than by dedicated new runnable implementations.

Directory             Contents / location in the paper
--------------------  ---------------------------------------------------
ExactZero/            Exact attribute-only changes; Section 5.4.
CPDecision/           MLNM sensitivity and CP decision ablations; Section 6.6.
AttributeWise/        Attribute-wise real-data results; Section 6.8.
Noise_Std/            Standard-deviation-relative noise; Section 6.6.
Complexity/           Prefix and quarter counts; Section 6.7.
ClaSP_Comparison/     Additional physiological-data comparison; Section 6.8,
                      Figure 16 and Supplementary Figure S29.
LNNS_Transformed/     LNNS radius under observation changes; Section 6.6
                      and Supplementary Appendix H.1.
SeamAudit/            Effect of excluding ambiguous repetition seams;
                      Section 6.4.
Spikelet_Statistics/  Standard benchmark event-count statistics.

Notes on interpretation
-----------------------
* FLOSS = UTSA; UCR = TSSB. F1 and Coverage are reported on a 0–1 scale.
* ExactZero/alternative_distance_reported.csv records the saved reported
  aggregate results of the alternative amplitude-aware distance on 13
  amplitude-only datasets. The corresponding individual alternative-distance
  output was not recovered; this row is a reported aggregate rather than
  a recomputation from per-series alternative-distance results.
* Noise_Std uses Gaussian noise with sigma_noise = alpha * std(x),
  distinct from the magnitude-threshold-relative protocol documented in
  results/sensitivity/Noise. The nominal strengths are 1%, 2%, 5%, 10%.
  NN_diagnostics_summary.csv averages the per-series statistics.
* Complexity/prefix_all.csv contains measurements for 208 real-data series
  at 25%, 50%, 75% and 100% prefixes. In prefix_summary.csv the reported
  MIT-Arr ranges 0.0115–0.0116 (M/N) and 0.849–0.896 (sum(K_s)/N) are
  medians across series, separately at each prefix. Arithmetic means and
  pooled ratios are provided as distinct statistics.
* ClaSP_Comparison/summary.csv reports successful runs and failures.
  On MIT-BIH-Arr, 94 of 96 series were successful; two failed. The
  success-only means are not means over all 96 series.
* SeamAudit is reconstructed from archived CP outputs using the identified
  four ambiguous series. The original separate audit report was not
  recovered. summary_across_factors.csv averages the 2–5 repetition
  conditions; summary_by_factor.csv retains the individual factor results.
  The maximum FLiPS change rounded to 0.008 refers to factor-averaged
  precision/recall changes, not to every individual repetition factor.
* Spikelet_Statistics counts Representative Spikelets with a recorded
  nearest neighbor (one diagnostic record per such Spikelet); this is
  distinct from a count of all initially extracted Spikelets. The
  corresponding means are 1,124.9375 (UTSA) and 647.68 (TSSB).

The archived individual evaluation CSVs are the source evidence, and
derived summaries are labeled according to their aggregation protocol.
