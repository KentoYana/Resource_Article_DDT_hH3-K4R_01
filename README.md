# Resource_Article_DDT_hH3-K4R_01

This repository provides the input data, analysis scripts, and output files
needed to inspect and reproduce the analyses reported in the article.

## Citation

Yanagisawa K, Tomoda Y, Yoshihara R, Hatakeyama S, and Tanaka S. 2026.
Histone H3K4 methylation-related chromatin regulation modulates UV-induced
mutagenic outcomes and RecQ-associated DNA damage tolerance in *Neurospora
crassa*. *G3: Genes, Genomes, Genetics*, jkag326.
[doi:10.1093/g3journal/jkag326](https://doi.org/10.1093/g3journal/jkag326).

The citable resource release for the updated documentation and figure artwork is
Yanagisawa K, Tomoda Y, Yoshihara R, Hatakeyama S, and Tanaka S. 2026.
*Resource_Article_DDT_hH3-K4R_01*. Version 1.1.8. GitHub.
[Release v1.1.8](https://github.com/KentoYana/Resource_Article_DDT_hH3-K4R_01/releases/tag/v1.1.8).

The analyses and the statistical files reproduced in Supplementary File S2 are
archived in [v1.1.7](https://github.com/KentoYana/Resource_Article_DDT_hH3-K4R_01/releases/tag/v1.1.7). Version 1.1.8 carries the same
analysis inputs, scripts, and outputs. It adds source citations and the
author-provided figure corrections. Dataset citations and accession numbers are
listed in [the H3K4 ChIP-seq README](05_public_H3K4/README.md#source-references).

Version v1.1.7 added the race-tube workflow in `07_race_tube`, the original images in
`08_source_images`, and the qSpot representative-image and strain-ID guide.

### Corrected figure artwork

- [Figure 2 (TIFF, 600 dpi)](https://github.com/KentoYana/Resource_Article_DDT_hH3-K4R_01/releases/download/v1.1.8/jkag326_Figure_2.tif) includes the corrected horizontal-axis unit and increased spacing in the vertical-axis label.
- [Figure 3 (TIFF, 1200 dpi)](https://github.com/KentoYana/Resource_Article_DDT_hH3-K4R_01/releases/download/v1.1.8/jkag326_Figure_3.tif) uses circles for insertion endpoints and squares for deletion endpoints, with larger headings and labels.
- [Figure 6 (TIFF, 1200 dpi)](https://github.com/KentoYana/Resource_Article_DDT_hH3-K4R_01/releases/download/v1.1.8/jkag326_Figure_6.tif) identifies wild type and *hH3-K4R* by filled and open triangular arrowheads, respectively.

The TIFFs are the authors' revised artwork for the article cited above.

## Repository structure

```text
.
├── 01_killing_test
├── 02_reversion_assay
├── 03_seq_analysis
├── 04_quantitative_spot_test
├── 05_public_H3K4
├── 06_hH3_sequence_validation
├── 07_race_tube
├── 08_source_images
├── 91_cross_information
└── 99_pan-2_identification
```

## Contents

### `01_killing_test`

This directory provides the data and R script for the UV killing-test analysis.

Main files:

- `dataset/killing_data.csv`: raw killing-test data.
- `dataset/strain_list.csv`: strain and genotype annotation table.
- `script_killing_test.R`: R script for data processing, within-biological-replicate normalization, AUC analysis, paired Holm-adjusted comparisons, and figure generation.
- `output/`: processed data, replicate-level AUC values, statistical summaries, comparison results, session information, and TikZ figure output.

In `killing_data.csv`, `Date` identifies the biological replicate. The four biological replicates were initiated independently from the strain stocks. The three rows for each strain and ultraviolet dose within a biological replicate are technical replicates; the script averages them before normalization and AUC calculation.

Run from the repository root:

```sh
Rscript 01_killing_test/script_killing_test.R
```

### `02_reversion_assay`

This directory provides the data and R script for the reversion-frequency analysis.

Main files:

- `dataset/reversion_data.csv`: raw reversion-assay data.
- `dataset/strain_list.csv`: strain annotation table.
- `dataset/genotype_list.csv`: genotype annotation table.
- `script_reversion_frequency_AUC.R`: R script for reversion-frequency calculation, baseline-corrected AUC analysis, Holm-adjusted Welch comparisons, and figure generation.
- `output/`: processed data, AUC data, pairwise comparison results, Welch-test summaries, session information, and TikZ figure output.

In `reversion_data.csv`, `Date` identifies the biological replicate. Technical replicates are averaged within each biological replicate, strain, and ultraviolet dose before the reversion frequency and baseline-corrected AUC are calculated.

Run from the repository root:

```sh
Rscript 02_reversion_assay/script_reversion_frequency_AUC.R
```

### `03_seq_analysis`

This directory provides the data and scripts for sequence-based analysis of `pan-2` revertants.

Main files:

- `dataset/reversion_sequence.csv`: revertant sequence information.
- `dataset/pan-2_genomic.fasta`: reference genomic sequence for `pan-2`.
- `dataset/strain_list.csv`: strain annotation table.
- `run_palindrome_OGW1.zsh`: shell script that runs EMBOSS `palindrome` and extracts inverted-repeat candidates from the first 80 bp of the analyzed sequence.
- `script_rev_seq_analysis.R`: R script for indel extraction, positional summaries, indel-size analysis, negative-binomial GLM analysis, and figure generation.
- `run_clustalo_B36.zsh`: shell script for generating a Clustal-format alignment using Clustal Omega.
- `output/`: generated EMBOSS output, inverted-repeat tables, processed sequence data, indel summaries, statistical results, FASTA files, alignment files, and TikZ figure output.

The inverted-repeat files used by the R analysis are generated by `run_palindrome_OGW1.zsh`, including:

- `output/palindrome.txt`
- `output/ir_candidates.csv`
- `output/ir_pairs.csv`

Run the sequence-analysis workflow from the repository root in the following order:

```sh
zsh 03_seq_analysis/run_palindrome_OGW1.zsh
Rscript 03_seq_analysis/script_rev_seq_analysis.R
zsh 03_seq_analysis/run_clustalo_B36.zsh
```

Run the first step before the R script because `script_rev_seq_analysis.R` reads `output/ir_pairs.csv`.

### `04_quantitative_spot_test`

This directory provides the original plate images, SpotScanner measurements, strain annotations, and R script for quantitative spot-test analysis.

Main files and directories:

- `dataset/exp_list.csv`: experiment list and image-suspension code used to select the source-image series for each analysis.
- `dataset/qSpot-*`: target-specific datasets containing original JPEG plate images, the corresponding SpotScanner result CSV files, and strain annotation tables.
- `script_qSpot_test.R`: R script for importing SpotScanner results, fitting beta-regression response curves, normalizing model predictions to 0 J within each biological replicate, calculating pairwise and interaction AUC contrasts with delta-method uncertainty, testing AUC equivalence, applying BH correction, and generating figures.
- `output/`: processed data, model summaries, standardized response curves with pointwise confidence intervals, target-specific pairwise, interaction, and equivalence AUC results, session information, and TikZ figure output.

The target-specific dataset directories are:

- `qSpot-mei-3`
- `qSpot-mus-11`
- `qSpot-mus-26-polh`
- `qSpot-mus-9`
- `qSpot-recQ`
- `qSpot-uvs-2`

Within each target-specific directory, every `SpotYYMMDD` subdirectory corresponds to one biological replicate and records its plate-imaging date. Cultures for different biological replicates were initiated independently from the corresponding strain stocks. Directories named `results_YYYY-MM-DD_HH-MM-SS` record when SpotScanner analyzed the corresponding images. The imaging and analysis dates can differ; for example, plates imaged on 2023-06-01 were processed on 2024-02-08.

The `exp_ID` field used internally by `script_qSpot_test.R` is the identifier for the biological replicate.

Each archived source image has a corresponding `*_results.csv` file, and each archived result CSV has a corresponding source image. `script_qSpot_test.R` uses these CSV files as its direct quantitative inputs.

Each target-specific `strain_list.csv` records the initial conidial concentration used for every strain. The image-suspension code in an image filename identifies the source-image series and is not assumed to be the actual starting concentration of every strain on that plate. For each strain, the analysis calculates the concentration at dilution column $d$ as `initial_conidia_per_ml / 5^(d - 1)`.

For every biological replicate and ultraviolet dose, the two plates prepared from the same conidial suspension are technical replicates. Their available spot measurements are averaged within genotype and dilution step and rounded to two decimal places. Observations with a corresponding 0 J/m² control mean of zero are excluded before calculation of the spot-coverage ratio. Each target's `output/<target>/excluded_zero_control.csv` lists these observations; a header-only file indicates that none were excluded.

Ratios above one are capped at one. The endpoint adjustment `(x * (n - 1) + 0.5) / n` uses the number of observations retained for that target, as does the transformation of relative conidial input. Four zero-control observations are excluded from the mus-9 set, leaving 380 observations. Each of the other five sets retains 288 observations.

#### SpotScanner image analysis

Plate images were quantified using SpotScanner version 7.0.0. The software is available at <https://github.com/KentoYana/spotscanner>.

Most images were processed in batch mode:

```sh
spotscanner -a pipette -m
```

The `pipette` analysis mode used the default threshold of 7. Batch mode (`-m`) applies the single-image routine invoked by `-s` to each input image.

A small number of images required individual processing with an explicit threshold:

```sh
spotscanner -a pipette -s <image-file> -t <threshold>
```

SpotScanner reports the fraction of each predefined grid-based region of interest covered by the detected spot, calculated from the covered pixels. It records the threshold used for each image in the corresponding output CSV file. The archived CSV files also contain the analysis timestamp, image identifier, row and column coordinates, and measured spot coverage. These records identify any image-specific threshold adjustment.

Run the downstream statistical analysis from the repository root:

```sh
Rscript 04_quantitative_spot_test/script_qSpot_test.R
```

### `05_public_H3K4`

This directory contains the public wild-type H3K4me1, H3K4me2, and H3K4me3
ChIP-seq data selected for locus-level inspection.

Main files:

- `README.md`: dataset identification, experimental metadata, primary sources,
  control status, and interpretation limits.
- `dataset/accessions.tsv`: machine-readable GEO, SRA, BioSample, antibody,
  sequencing, genome-build, and publication metadata.
- `scripts/reprocess_selected_h3k4_chipseq.sh`: resumable raw-read download,
  QC, alignment, duplicate marking, and CPM bigWig workflow.
- `scripts/analyze_reporter_loci.R`: R analysis of H3K4 signal at `pan-2` and
  alternative reporter loci, including TikZ figure generation.
- `output/reporter_loci/`: locus definitions, long-form signal summaries,
  analysis parameters, checksums, and `tikzpicture` figure fragments.

Run the reporter-locus analysis from the repository root:

```sh
Rscript 05_public_H3K4/scripts/analyze_reporter_loci.R
```

The same script can be sourced in RStudio. Open this repository as the working
project and use **Source** on
`05_public_H3K4/scripts/analyze_reporter_loci.R`. The directory README documents
the external-SSD input path and environment-variable overrides.

### `06_hH3_sequence_validation`

This directory contains the four original AB1 chromatograms and matching PHD
exports used to validate the wild-type AAG and `hH3-K4R` AGA codons shown in
Supplementary Figure S1. The R script checks the bidirectional calls against
the instrument exports. It also regenerates the editable TikZ trace panel and
machine-readable verification outputs.

Run from the repository root:

```sh
Rscript 06_hH3_sequence_validation/script_hH3_sequence_validation.R
```

The script can also be sourced in RStudio. The raw AB1 metadata contain an
author surname in the instrument plate identifier. Publication of the
unmodified files was explicitly approved as a documented exception. The
directory README records the interpretation limits and provenance.

### `07_race_tube`

This directory contains the original author-supplied CSV and a portable adaptation
of the race-tube script for Figure S1e. It exports descriptive means and SEs,
per-time sample counts, endpoint average rates, and PDF/TikZ growth curves.
The directory README documents provenance, missing observations and the distinction
between numerical reproduction and the manuscript presentation copy.

```sh
Rscript --vanilla 07_race_tube/script_race_tube.R
```

### `08_source_images`

This directory contains 20 original images for Figure 1a/b (qualitative spot
assays), Figure S1b (genomic PCR gel) and Figure S1d (conidial development).
The README maps filenames to figure panels, treatment conditions, and rows or
lanes. Images are preserved as supplied; `SHA256SUMS` verifies file integrity.
The [qSpot representative-image guide](08_source_images/qspot_representatives.md)
also maps Figures 4a and 5a to 24 existing original images and their SpotScanner
CSV files in `04_quantitative_spot_test/dataset/`, including Table S4 strain IDs,
row order, and initial concentrations. These qSpot files are linked, not duplicated.

### `91_cross_information`

This directory contains the dataset and R script for segregation analysis related to `hH3-K4R`.

Main files:

- `dataset/cross_data.csv`: cross and progeny dataset.
- `script_segregation_hH3-K4R.R`: R script for processing the cross data and generating summary output.
- `output/`: processed data and summary tables.

Run from the repository root:

```sh
Rscript 91_cross_information/script_segregation_hH3-K4R.R
```

### `99_pan-2_identification`

This directory contains sequence files and a shell script used for `pan-2` identification and comparative sequence alignment.

Main files:

- `dataset/pan-2_genomic.fasta`: genomic sequence file for `pan-2`.
- `dataset/PTHR20881.fasta`: externally derived protein-family sequence dataset used for comparative alignment.
- `run_clustalo_pan-2_analysis.zsh`: shell script for generating Clustal-format alignments using Clustal Omega.
- `output/`: Clustal-format alignment files.

Run from the repository root:

```sh
zsh 99_pan-2_identification/run_clustalo_pan-2_analysis.zsh
```

## Requirements

The analyses use R scripts and zsh shell scripts. Software and package versions used for the manuscript are recorded in the supplemental tables and, where applicable, in `package_versions.csv`.

### R

The following R packages are required:

```r
install.packages(c(
  "tidyverse",
  "ggfortify",
  "betareg",
  "emmeans",
  "patchwork",
  "ggh4x",
  "MASS",
  "seqinr",
  "tikzDevice",
  "here"
))
```

The public H3K4 analysis additionally requires Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install(c("IRanges", "rtracklayer"))
install.packages(c("digest", "jsonlite"))
```

Most scripts use the `here` package to locate files relative to the repository root.
Run the commands below from the repository root. The race-tube script resolves
paths relative to its own location and also supports an unrelated working directory.

### EMBOSS

The inverted-repeat analysis in `03_seq_analysis` requires EMBOSS `palindrome`.

On macOS with Homebrew:

```sh
brew install emboss
```

On Debian/Ubuntu-based systems:

```sh
sudo apt-get install emboss
```

Check that the command is available:

```sh
palindrome -help
```

### Clustal Omega

The alignment scripts require Clustal Omega.

On macOS with Homebrew:

```sh
brew install clustal-omega
```

On Debian/Ubuntu-based systems:

```sh
sudo apt-get install clustalo
```

Check that the command is available:

```sh
clustalo --version
```

### zsh

The shell workflows are written for zsh. On macOS, zsh is included with the operating system. On Linux, install it using the package manager if necessary.

## Reproducing the analyses

After cloning the repository and installing the required software, run these commands from the repository root:

```sh
Rscript 01_killing_test/script_killing_test.R
Rscript 02_reversion_assay/script_reversion_frequency_AUC.R
zsh 03_seq_analysis/run_palindrome_OGW1.zsh
Rscript 03_seq_analysis/script_rev_seq_analysis.R
zsh 03_seq_analysis/run_clustalo_B36.zsh
Rscript 04_quantitative_spot_test/script_qSpot_test.R
Rscript 06_hH3_sequence_validation/script_hH3_sequence_validation.R
Rscript --vanilla 07_race_tube/script_race_tube.R
Rscript 91_cross_information/script_segregation_hH3-K4R.R
zsh 99_pan-2_identification/run_clustalo_pan-2_analysis.zsh
```

Each workflow reads from its `dataset/` directory and writes generated files to its `output/` directory.

The 2026-09-15 G3 revision reproducibility run, including clean-clone results,
qSpot source correspondence, deterministic-output repairs, and the boundary
between generated Resource plots and manuscript presentation copies, is
recorded in [`docs/g3_issue_64_reproducibility_validation.md`](docs/g3_issue_64_reproducibility_validation.md).

## Output files

The `output/` directories contain processed tables, statistical summaries, model outputs, sequence-analysis products, and figure sources.

Common output file types include:

- `.csv`: processed data, summary tables, model outputs, and pairwise comparison results.
- `.txt`: human-readable summaries of model fits, statistical tests, and sequence-tool output.
- `.tex`: TikZ/PGFPlots figure source files.
- `.fasta`: sequence files generated during sequence analysis.
- `.aln`: Clustal-format alignment files.

## Notes on TikZ figure files

Some plots are exported as TikZ/PGFPlots `.tex` files using the R package `tikzDevice`.

These files are editable figure sources. Axis labels, legend labels, panel labels, text placement, and other presentation-level details may be adjusted directly in the generated TeX source before inclusion in the manuscript or figure-assembly workflow.

Rerunning an analysis script may overwrite manual TeX-level edits. Keep a separate copy of edited TeX files or reapply the edits after regeneration.

The killing-test script assigns compact-letter groups from Holm-adjusted AUC comparisons, whereas the qSpot script uses BH-adjusted pairwise AUC comparisons. For every qSpot target, the script also calculates the AUC interaction contrast and a two-one-sided equivalence test for the background-mutant versus background-mutant-plus-`hH3-K4R` contrast. Equivalence is defined using an author-selected margin of +/-0.10 on dose-range-standardized AUC, corresponding to 10 percentage points in mean normalized spot coverage. When the background mutant and its hH3-K4R combination share the same AUC-group letter, the qSpot figure displays the equivalence-test p-value; when their letters differ, it displays the pairwise AUC-comparison p-value that determines the letter separation. The formal AUC-interaction analysis remains unchanged and is retained in the output tables. The tracked presentation copies retain the established figure layout.

Some presentation details require manual correction after regeneration. `tikzDevice` emits an oversized outer drawing region, can place endpoint group letters too close together, and does not preserve all gene-name italics. The corrected details include bounding boxes, clip regions, unit typography, overlapping letter coordinates, and gene-name typography.

## Repository hygiene

Files specific to a local operating system or interactive R session are not required for reproducibility and are excluded through `.gitignore`. Examples include:

- `.DS_Store`
- `._*`
- `__MACOSX/`
- `.RData`
- `.Rhistory`
- `.Rproj.user/`
- local cache and environment files

The published repository should remain free of these files.

## License

Material created for this repository uses the following licenses:

- Analysis scripts and shell scripts: MIT License; see `LICENSE-MIT`.
- Original datasets, processed outputs, figure source files, and documentation: Creative Commons Attribution 4.0 International License (CC BY 4.0); see `LICENSE-CC-BY-4.0`.

### Third-party sequence data

The following externally sourced sequence files retain the licensing and attribution conditions of their respective sources:

- `03_seq_analysis/dataset/pan-2_genomic.fasta`
- `99_pan-2_identification/dataset/pan-2_genomic.fasta`

  These files contain the original `pan-2` genomic sequence obtained from FungiDB, a VEuPathDB resource. This repository includes them for reproducibility but does not relicense them. Reuse remains subject to the applicable FungiDB/VEuPathDB terms, attribution requirements, and any conditions imposed by the original genome-sequence provider.

- `99_pan-2_identification/dataset/PTHR20881.fasta`

  This file contains the PANTHER protein-family sequence dataset for family PTHR20881. PANTHER data and data products use the Creative Commons Attribution 4.0 International License (CC BY 4.0), so this file is redistributed under CC BY 4.0 with attribution to PANTHER. Copyright and other intellectual-property rights remain with the respective rights holder under the PANTHER website terms and conditions.

Users redistributing or reusing these files should retain the source attribution and comply with the current terms of the relevant source database.

## Citation

If you use the datasets, analysis scripts, or generated output files from this repository, please cite the associated manuscript:

> Yanagisawa K, Tomoda Y, Yoshihara R, Hatakeyama S, and Tanaka S.
> **Histone H3K4 methylation-related chromatin regulation modulates UV-induced mutagenic outcomes and RecQ-associated DNA damage tolerance in *Neurospora crassa***

The journal citation and DOI will be added after publication or preprint release.

## Contact

For questions about the datasets, scripts, or generated outputs, please contact the corresponding author of the associated manuscript or submit an issue through this GitHub repository.

- GitHub: [KentoYana](https://github.com/KentoYana)
- ORCID: [Kento Yanagisawa](https://orcid.org/0009-0004-7481-1364)
