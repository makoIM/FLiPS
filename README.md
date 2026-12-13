# FLiPS

**Flexible-Length, Dimensionless Time Series Segmentation with Controllable Change Semantics**

Makoto Imamura (Tokai University), Hiroshi Dozono (Saga University),
Nobuaki Tanaka and Toshiyuki Kuriyama (Mitsubishi Electric).

ACM SIGKDD Conference on Knowledge Discovery and Data Mining (KDD 2027).
[Paper DOI](https://doi.org/10.1145/3862868.3871197) ·
[Supplementary materials](supplementary.pdf) · [Credits and licenses](CREDITS.txt)

FLiPS (Flexible Length and Invariant Pattern Segmentation) constructs a
Non-Change Evidence Curve (NCEC) by comparing variable-length Representative
Spikelets within event-relative Local Nearest-Neighbor Scopes (LNNSs).
It supports structural robustness to repetition and interpolation-based
upsampling and selectable change semantics through shape comparison and
feature-based reweighting of amplitude, duration and local complexity.

This repository provides the MATLAB implementation, data preparation
programs, the dual-ground-truth controllability benchmark, supporting
illustrations and experimental evidence. The original submission's FLiPS
experiments are supported by the execution guides linked in Section 5.
Additional experiments conducted
during revision are documented by the archived results in
[`results/rebuttal/`](results/rebuttal/README.txt); dedicated implementations
for rerunning those additional experiments are outside the scope of this release.
Baseline implementations are available from their respective sources (see
[CREDITS.txt](CREDITS.txt)).

## 1. Requirements

- MATLAB R2023b (original experiments: 23.2.0.2459199, Update 5).
- Statistics and Machine Learning Toolbox.
- MATLAB's standard JVM for the noise reconstruction (SHA-256 checks).
- Python 3.11 and an internet connection for acquisition of the physiological
  datasets only. The Python dependencies are listed in Section 3.4.

Allow sufficient local disk space for generated TXT files, particularly for
long physiological sequences and upsampling. Execute MATLAB commands from
the specified Current Folder; paths are relative to that folder.

## 2. Directory structure

```text
FLiPS/
    README.md
    LICENSE
    CREDITS.txt
    CITATION.cff
    LICENSES/                License texts and third-party notices
    supplementary.pdf       Supplementary materials accompanying the paper
    doc/                    Supporting illustrations and execution guides (PDF)
    src/                    MATLAB implementation and demonstration scripts
    src_prepareData/        Data preparation scripts and reference metadata
    noise_delta/            Additive differences and reconstruction manifest
    data/                   Included synthetic controllability datasets;
                            other datasets are generated locally
    results/                Archived experimental evidence
    original/               Local downloads (created by the user)
    output/                 Local execution results (created by the scripts)
```

The original third-party benchmark and physiological signal files, and
locally generated copies of these signals, are obtained/prepared separately.
The included controllability data are the six directories
`data/controllability_{Amp,Supp,Dynamics}_{shapeGT,attrGT}/`.
Keep their existing metadata and nested TXT layout.

The paper uses UTSA and TSSB; their dataset names in the implementation are
`FLOSS` and `UCR`, respectively. These names identify the datasets, not the
segmentation algorithms used to evaluate them.

## 3. Prepare the datasets

### 3.1 Standard benchmarks (UTSA and TSSB)

From the repository root, create `original/`. Download:

| Source | Local filename in `original/` |
| --- | --- |
| [UTSA / FLOSS supporting page](https://www.cs.ucr.edu/~eamonn/FLOSS/) (dataset ZIP) | `datasets_seg.zip` |
| [TSSB repository, archived commit](https://github.com/ermshaua/time-series-segmentation-benchmark/tree/e0c7a1f6cee6874e60cbacd3b8601f2de259606e) ([ZIP download](https://github.com/ermshaua/time-series-segmentation-benchmark/archive/e0c7a1f6cee6874e60cbacd3b8601f2de259606e.zip)) | `time-series-segmentation-benchmark-main.zip` |

Use the TSSB version matching the original experiments; rename the downloaded
archive to the local filename shown above. Reference archive checksums are
recorded in `noise_delta/source_archives_sha256.txt`. The noise reconstruction
also verifies the fingerprints of the numerical series, so a mismatch in
the input data is detected even if an archive has been repackaged.

In MATLAB, with the repository root as the Current Folder:

```matlab
cd ./src_prepareData
Prepare_Benchmarks('../original/datasets_seg.zip', ...
    '../original/time-series-segmentation-benchmark-main.zip','../data');
```

This prepares `data/FLOSS/` (32 series) and `data/UCR/` (75 series), with
one TXT per series and a `meta_data.csv` file in each directory. Metadata
row order defines the numeric DataId.

### 3.2 Noise, repetition and upsampling

From `src_prepareData/`, after preparing both standard benchmarks:

```matlab
Prepare_Noise('../data','../noise_delta','../data');
Prepare_Repetition('../data','../data');
Prepare_Upsampling('../data','../data');
```

Run only the preparation stages needed for the experiment of interest.
Existing output directories are protected; reuse prepared datasets or move
aside the relevant generated directories before preparing them again.

| Preparation | Generated names | Protocol |
| --- | --- | --- |
| Noise | `FLOSS_noise1`, `UCR_noise1`, etc. | Reconstruction using the supplied `noise_delta/manifest.json` and binary differences |
| Repetition | `FLOSS2`–`FLOSS5`, `UCR2`–`UCR5` | 2–5 concatenated copies; retain the original margin and Window_size |
| Upsampling | `FLOSS_up4`, `FLOSS_up9`, `FLOSS_up14`, `FLOSS_up19`, `FLOSS_up24` (and corresponding `UCR` names) | 5, 10, 15, 20, 25-fold linear interpolation |

For repetition, the original CPs are translated to each copy, and seams
are labeled when the original GT is nonempty; an empty GT remains empty.
For upsampling factor \(k\), the new length is \(k(N-1)+1\); a CP at \(p\)
maps to \(k(p-1)+1\). The suffix `up4` therefore denotes four inserted
samples per original interval, not fourfold upsampling. The upsampling
margin is computed from the new length.

To generate only one upsampling dataset:

```matlab
Prepare_Upsampling('../data','../data','FLOSS_up4');
```

**Noise protocols.** The original experiment uses Gaussian noise with
standard deviation relative to the characteristic magnitude threshold (MaT).
The supplied delta package reconstructs levels 1, 2, 3 and 5 of this protocol.
The `noise10` datasets use the separate, signal-standard-deviation-relative
10% experiment added during revision; they are not the 10% MaT condition.
The revision's 1%, 2%, 5% standard-deviation-relative conditions are distinct
from the original MaT conditions of the same names. Their archived evidence is
in `results/rebuttal/Noise_Std/`. The supplied manifest determines the
reconstructible conditions. A stored evidence file does not imply that its
corresponding perturbed signal is included or reconstructible (e.g. MaT
level 4 with the current delta package).

The noise preparation reconstructs the archived parsed numerical values
using the additive differences and, where required, a rounding correction.
It validates the numerical fingerprints and preserves the original input
files. See [CREDITS.txt](CREDITS.txt) for data-source terms.

### 3.3 Controllability benchmark

The synthetic benchmark contains 234 sequences for each attribute family
(amplitude, duration and local complexity). Each of the 702 distinct
sequences has two ground-truth definitions, stored in six dataset
directories (1,404 signal/GT entries). No preparation step is needed.
`Supp` denotes duration (support length), and `Dynamics` denotes local complexity.

### 3.4 Physiological datasets (optional)

Sources: [MHEALTH](https://archive.ics.uci.edu/dataset/319/mhealth+dataset),
[MIT-BIH Arrhythmia Database](https://physionet.org/content/mitdb/1.0.0/) and
[MIT-BIH Malignant Ventricular Ectopy Database](https://physionet.org/content/vfdb/1.0.0/).

The acquisition script follows the preprocessing protocol of the
[ClaSS supporting repository](https://github.com/ermshaua/classification-score-stream).
Download the MHEALTH archive and save it as `original/mhealth+dataset.zip`.
The script downloads the PhysioNet recordings and annotations from the
version 1.0.0 databases.

The following example uses Python 3.11 with a virtual environment on
Windows. In **PowerShell**, from the repository root:

```powershell
py -3.11 -m venv .venv_realdata
.\.venv_realdata\Scripts\python.exe -m pip install numpy==1.26.4 pandas==1.5.3 scipy==1.11.4 wfdb==3.4.1
.\.venv_realdata\Scripts\python.exe .\src_prepareData\Acquire_ClaSS_RealData.py
```

On Linux/WSL, with Python 3.11 available:

```bash
python3.11 -m venv .venv_realdata
source .venv_realdata/bin/activate
python -m pip install numpy==1.26.4 pandas==1.5.3 scipy==1.11.4 wfdb==3.4.1
python src_prepareData/Acquire_ClaSS_RealData.py
```

The same dependencies have been used in a Python 3.11 Conda environment.
For local PhysioNet downloads, use `--physionet-local original/physionet`
with `mitdb/` and `vfdb/` containing `RECORDS`, `.hea`, `.dat` and `.atr`
files. The acquisition script checks the series names and GT against the
reference metadata and writes `original/realData/datasets/`.

Then, in MATLAB from the repository root:

```matlab
cd ./src_prepareData
Prepare_RealData('../original/realData/datasets','../data');
```

The result comprises 90 mHealth, 96 MIT-BIH-Arr and 22 MIT-BIH-VE series.
MHEALTH uses nine ankle sensor channels of each of ten subjects after
removing activity-label-zero observations. The ECG datasets follow the
ClaSS rhythm-annotation protocol; repeated ECG keys in MIT-BIH-VE retain
the last channel, as in the original notebook. The reference metadata
preserve the benchmark GT indices and the historical unused Window_size
of zero. The real-data preparation converts the legacy margin-zero flag to
`floor(N/100)`.

## 4. Run FLiPS

In MATLAB, set the Current Folder to `src/` (from the repository root,
`cd ./src`; from `src_prepareData/`, `cd ../src`).

```matlab
Demo_FLiPS(1,"UCR");
Demo_FLiPS_K(1,"FLOSS");
```

A numeric DataId selects a series (or an array of IDs); `"all"` runs the
complete dataset without individual plots. FLiPS estimates the number of
CPs. FLiPS-K is an oracle variant given the GT number of CPs. FLiPS-P uses
the penalty-free NCEC and automatic CP-count selection on MIT-BIH-Arr.

The demos display a summary `(covering, f1)` and save CSV files under
`../output/`. The compatibility file `output/FLiPS.csv` is overwritten at
each execution. Dataset-specific output paths preserve the method;
single/subset runs append `_id_...` to the filename. Ablation and
internal-parameter sensitivity runs use dedicated experiment paths.

The output CSV contains `name`, `true_cps`, `found_cps`, `ts_length`,
`Window_size`, `margin`, `alpha`, `f1_score`, `covering_score`, and `RunTime`.
Here `alpha` is the evaluation parameter (0.5 for F1), not noise strength.
An explicit valid nonnegative integer margin in the prepared metadata takes
precedence; otherwise the default is `floor(N/100)`. `Window_size` is
benchmark metadata and is not a FLiPS window-size tuning parameter.

## 5. Supporting materials and experiment guides

The following PDF guides provide sample MATLAB commands, explanations
and references to the archived experimental evidence. Run the commands
from `src/` after preparing the required datasets as described in Section 3.
Figure and table numbers refer to the main paper and its supplementary
materials (prefix S).

| Supporting materials | Paper references |
| --- | --- |
| [How to Run FLiPS](doc/0_HowToRunFLiPS.pdf) | General execution instructions |
| [Supporting Illustrations](doc/1_keyFigures.pdf) | Figs. 1, 2 and 4 |
| [Accuracy on Standard Benchmarks](doc/2_Accuracy.pdf) | Figs. 7 and S24 |
| [Controllability across Change Semantics](doc/3_Controlability.pdf) | Figs. 8, 17 and S20; Tables 2 and S4 |
| [Robustness to Repetition and Upsampling](doc/4_RepetitionAndResampling.pdf) | Figs. 9, 10, S25 and S26 |
| [Ablation Study](doc/5_ablation.pdf) | Figs. 11 and S27 |
| [Sensitivity Study](doc/6_Sensitivity.pdf) | Figs. 12, S21–S23 and S28 |
| [Runtime and Scalability](doc/7_runtime.pdf) | Fig. 13 |
| [Accuracy on Real Data](doc/8_AccuracyOnRealData.pdf) | Figs. 16 and S29 |

The framework illustrations (Figs. 5 and 6) are provided in the main
paper. Global nearest-neighbor search on long sequences can be
computationally expensive.

**Sensitivity conventions.** The original internal-parameter sensitivity
experiments use `kGiven` (GT CP count). Preserve the order of signed PV
numbers when comparing archived results. For the standard FLOSS/UCR
polynomial sensitivity experiment, the historical argument and CSV label
`18` denote the degree pair `[16,18]` for PV = ±2 and ±4, respectively.
The corrected Figure S23 labels this condition as 16 (the degree for
PV = ±2).

The runtime plots use archived measurements; the `RunTime` column in new
execution results records local measurements.

Additional mathematical definitions, algorithmic details and evaluation
results are provided in [supplementary.pdf](supplementary.pdf).
For revision experiments, see [results/rebuttal/README.txt](results/rebuttal/README.txt).

## 6. Experimental evidence and reproducibility

The `results/` directory contains archived per-series results and aggregated
scores. `output/` contains newly computed results.
Preserve these directories separately. See [results/README.txt](results/README.txt)
and [results/rebuttal/README.txt](results/rebuttal/README.txt) for the
evidence index and additional evaluation scope.

The paper reports averages over the corresponding series. In some
archived files a final aggregate row is included; exclude such rows from
per-series comparisons and from a new arithmetic mean. Use the series
names and ground truths to align files. Compare runtime only in the
context of the measurement environment.

**Baseline execution failures.** PELT completed all 32 UTSA sequences under
5-fold upsampling and 26 of 32 sequences under 10-, 15-, 20-, and 25-fold
upsampling. The six remaining sequences (InsectEPG1, InsectEPG2, InsectEPG3,
InsectEPG4, TiltABP, and TiltECG) are treated as execution failures at each
of those four factors. The archived results are in
[`results/upsampling/FLOSS/`](results/upsampling/FLOSS/).
The PELT scores plotted in Figure S26 are averaged over the successful runs
at each upsampling factor.

ClaSP completed 94 of the 96 MIT-BIH-Arr sequences, with two execution
failures (`MIT-BIH-Arr_MLII_Subject221` and `MIT-BIH-Arr_V1_Subject208`).
The archived ClaSP mean F1 and Coverage for MIT-BIH-Arr are calculated over
the 94 successful runs. The execution status and evaluation results are
provided in [`results/rebuttal/ClaSP_Comparison/`](results/rebuttal/ClaSP_Comparison/).

**Real-data CD diagram ranks (Figures 16 and S29).** The archived mean ranks
are reproduced by assigning the minimum rank to tied scores (higher scores
rank first) within each series, using available scores only. Mean ranks are
then calculated over the available ranks for each method. For MIT-BIH-Arr,
this uses 94 successful series for ClaSP and 96 series for each other method;
missing scores are not replaced by zeros. For MIT-BIH-VE, identical repeated
records are counted once per series. This describes the mean-rank calculation;
it does not establish the missing-data or tie handling of the significance
test used to draw the horizontal bars.

The public implementation supports rerunning the original FLiPS
experiments. Repeated executions can produce different CP locations and
scores due to stochastic choices and floating-point effects. The revised
data preparation preserves the intended benchmark protocol; exact
agreement of every historical output is not a requirement of the format.
The archived evidence remains the basis for the reported paper results.

## 7. Citation and credits

If you use FLiPS, please cite:

Makoto Imamura, Hiroshi Dozono, Nobuaki Tanaka, and Toshiyuki Kuriyama.
2027. *Flexible-Length, Dimensionless Time Series Segmentation with
Controllable Change Semantics*. Proceedings of the 33rd ACM SIGKDD
Conference on Knowledge Discovery and Data Mining (KDD 2027).
https://doi.org/10.1145/3862868.3871197

See [CITATION.cff](CITATION.cff) for machine-readable citation metadata.
The version-specific Zenodo archive DOI should also be cited when using
a deposited release.

This work was supported by JSPS KAKENHI Grant Number 26K02919.

The original FLiPS software is released under the [MIT License](LICENSE).
The author-generated controllability benchmark, original experimental
results and original supporting documentation are released under
[CC BY 4.0](LICENSES/CC-BY-4.0.txt), to the extent of rights held by the
FLiPS copyright holders.

Third-party materials and data-derived materials, including the supplied
noise differences and rounding corrections, remain subject to their
respective licenses and applicable source-data terms. The paper and
supplementary materials retain their own license notices.

See [CREDITS.txt](CREDITS.txt) for details and attribution.
