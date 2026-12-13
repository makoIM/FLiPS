Signal-standard-deviation-relative Gaussian noise (additional evaluation)
=======================================================================
This directory contains archived evaluation outputs at nominal noise levels
1%, 2%, 5%, and 10%, with sigma_noise = alpha * std(x).
FLOSS denotes UTSA (32 series); UCR denotes TSSB (75 series).
The original submission's magnitude-threshold-relative noise experiment is
separate, under results/sensitivity/. Its evidence is unchanged.

The 32 per-series evaluation CSVs are copied byte-for-byte from the supplied
additional-evaluation archive. The 0% reference CSVs are already available
under results/baseline/each/{FLOSS,UCR}/ and are not duplicated here.
summary.csv uses arithmetic means; its source paths are relative to this
directory for nonzero noise and to results/ for 0% noise.

NN_diagnostics_per_series.csv reports, for each of the 535 series/level
combinations, the median NN shape distance and the percentage of NN
relations whose query and neighbor centers fall in the same GT segment.
CP positions are interpreted as the start of a new segment; segment indices
are obtained by counting CPs <= the center. NN_diagnostics_summary.csv
reports the unweighted means of these per-series statistics. The archived
diagnostics were used; no new segmentation runs were performed.
The evaluation CSV's alpha column is the evaluation parameter, not the
nominal noise strength. No source waveforms or perturbed signals were added.
