# AneufinderCopyNumberCounter – publication version

> This branch contains the exact version of AneufinderCopyNumberCounter that was used for the analyses in a manuscript that is currently under revision. The reference will be added here after publication.
>
> The code in this branch is kept unchanged on purpose, so the published results can be reproduced. For the latest version of the script, see the [main branch](https://github.com/TWvR/AneufinderCopyNumberCounter).

AneufinderCopyNumberCounter counts whole-chromosome and partial copy number alterations (CNAs) in single cells from [AneuFinder](https://bioconductor.org/packages/release/bioc/html/AneuFinder.html) model files, per chromosome or per chromosome arm. Counting is based on the deviation from a user-defined copy number baseline. For a general description of the script, see the README on the main branch.


## Authors

* __Thomas van Ravesteyn__ (Kops Group, Hubrecht Institute): original script
* __Joana F. Marques__: changes in this version compared with v8 on the main branch (see below)


## Files

| File | Purpose |
|---|---|
| `RUN_AneufinderCopyNumberCounter.R` | Settings used for the analyses; starts the counting |
| `FUNC_AneufinderCopyNumberCounter.R` | Function that counts the alterations and writes the output files |
| `hg38_chromosomebands.csv` | hg38 chromosome band coordinates from the [UCSC Table Browser](http://genome.ucsc.edu/cgi-bin/hgTables) (group: Mapping and Sequencing, track: Chromosome Band), used to split chromosomes into p- and q-arms |

The function file is identical to the one used for the analyses. In the RUN file, only lines that do not affect the results were changed: the local working directory was replaced by a placeholder, the `source()` line now points to the function file name used in this repository, and old commented-out folder paths were removed.


## Changes compared with v8 (main branch)

The counting of alterations is identical to v8. This version adds the following:

* __CNA matrix per sample__ (`_CNA_chr_matrix_`): one row per cell, one column per chromosome or arm, with −1 (loss), 0 (no alteration) or +1 (gain).
* __Copy number matrix per sample__ (`_CN_chr_matrix_`): one row per cell, one column per chromosome or arm, with the copy number of that chromosome or arm.
* The per-sample `.Rdata` export of the alterations per cell is included.
* The resolution (`chromosome` or `arm`) is added to the names of the per-cell output files.
* Several output files use the names of the earlier (2022) version, e.g. `CNA-overview` instead of `CNA-counts-per-Chr`.


## Settings used

| Setting | Value |
|---|---|
| `analysis.type` | `"relative"` |
| `selected.model` | `"edivisive"` |
| `resolution` | `"arm"` |
| `chr_n` (autosome baseline) | 2 |
| `chrX_n` (X chromosome baseline) | 1 |
| Chromosome- or arm-specific baselines | none |
| `segment_min_size` | 10 Mb (`10e6`) |

__File source:__ both file-collection blocks in the RUN script are active, as in the original analysis. Because the AneufinderFileFilter block runs second, model files are taken from the output of [AneufinderFileFilter](https://github.com/TWvR/AneufinderFileFilter) (`<sample>/QC_FILES_edivisive/selected_model-files/`).


## Required R packages

* [AneuFinder](https://bioconductor.org/packages/release/bioc/html/AneuFinder.html) (Bioconductor)
* [tidyr](https://tidyr.tidyverse.org/)
* [ggplot2](https://ggplot2.tidyverse.org/)
* [openxlsx](https://ycphs.github.io/openxlsx/)


## Input

A folder (`input_dir`) with one subfolder per sample, each containing the AneufinderFileFilter output for that sample. Each model file represents one cell. Chromosome names in the model files are expected without the `chr` prefix (`1`, `2`, … `X`).


## Output

`<date>` is the date of the run; all files end with `rel` (relative analysis).

__Per sample__

| File | Content |
|---|---|
| `<date>_<sample>_CNA_chr_matrix_resolution=arm_rel.xlsx` | −1 / 0 / +1 per cell and arm (see below) |
| `<date>_<sample>_CN_chr_matrix_resolution=arm_rel.xlsx` | Copy number per cell and arm (see below) |
| `<date>_<sample>_CNA-counts per cell_resolution=arm_rel.xlsx` | Total whole and partial gains and losses per cell |
| `<date>_<sample>_CNA-overview_rel.xlsx` | Whole and partial gains and losses per arm, summed over all cells |
| `<date>_<sample>_alterations per cell_rel.Rdata` | The alterations per cell as an R object |

__All samples__

| File | Content |
|---|---|
| `<date>_All_CNA-overview_rel.xlsx` | Fraction of cells with each alteration type per arm, one row per sample |
| `<date>_All_whole_gains_rel.xlsx`, `_All_whole_losses_`, `_All_partial_gains_`, `_All_partial_losses_` | The same table, split by alteration type |
| `<date>_CNA_plots_rel.pdf` | Stacked bar graph of alterations per arm, one page per sample |
| `_CNA-Counting-parameters_rel.txt` | Input/output folders, baselines and minimum segment size (saved without a date; it is placed inside the output folder when `output_dir` ends with `/`, as in the RUN script) |

__How the two matrices are defined__

* `CNA_chr_matrix`: a chromosome or arm with a whole or partial loss is scored −1; otherwise, one with a whole or partial gain is scored +1; all others are 0. When an arm carries both a loss and a gain, it is scored −1. The matrix is designed for `analysis.type = "relative"`, as used here.
* `CN_chr_matrix`: the copy number of the first segment (counting from the start of the chromosome or arm) that is longer than `segment_min_size`; other segments on the same chromosome or arm are not shown. If no segment passes this size, the value is `NA`.


## Instructions for use

1. Place the two R scripts and `hg38_chromosomebands.csv` in one folder, together with the input folder.
2. In `RUN_AneufinderCopyNumberCounter.R`, set the working directory to that folder, and set `input_dir` and `output_dir`.
3. Run the RUN script. The counting starts with `AneufinderCopyNumberCounter(sampleIDs)` at the end.


## License

GNU General Public License v3.0, see [LICENSE](LICENSE).


## Questions

For questions or problems, please open an [issue](https://github.com/TWvR/AneufinderCopyNumberCounter/issues) on GitHub.
