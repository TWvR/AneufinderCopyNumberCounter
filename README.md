# AneufinderCopyNumberCounter

AneufinderCopyNumberCounter counts whole-chromosome and partial copy number alterations (CNAs) in single cells from [AneuFinder](https://bioconductor.org/packages/release/bioc/html/AneuFinder.html) model files. It exports the counts per cell, per chromosome and per sample to .xlsx files and plots the results per sample in a PDF.

Counting is based on the deviation from a user-defined copy number baseline, e.g. n = 2 for diploid cells and n = 1 for haploid cells. Baselines can be set separately for the X chromosome and for individual chromosomes or chromosome arms. If a chromosome contains multiple segments, the copy number of each segment is considered separately. Small partial alterations can be excluded by setting a minimum segment size.

CNAs can be counted per whole chromosome or per chromosome arm.


## Files

| File | Purpose |
|---|---|
| `RUN_AneufinderCopyNumberCounter.R` | Set input/output folders and analysis settings, then start the counting |
| `FUNC_AneufinderCopyNumberCounter.R` | Contains the function that counts the alterations and writes the output files |
| `hg38_chromosomebands.csv` | Chromosome band coordinates for hg38, used to split chromosomes into p- and q-arms (only needed at arm resolution) |


## Required R packages

* [AneuFinder](https://bioconductor.org/packages/release/bioc/html/AneuFinder.html) (Bioconductor)
* [tidyr](https://tidyr.tidyverse.org/)
* [ggplot2](https://ggplot2.tidyverse.org/)
* [openxlsx](https://ycphs.github.io/openxlsx/)


## Input

A folder (`input_dir`) with one subfolder per sample. Each sample folder contains either:

* the unfiltered AneuFinder output, with model files in `MODELS/method-dnacopy/`, `MODELS/method-HMM/` and `MODELS/method-edivisive/`, **or**
* the output of [AneufinderFileFilter](https://github.com/TWvR/AneufinderFileFilter), with model files in `QC_FILES_dnaCopy/selected_model-files/`, `QC_FILES_hmm/selected_model-files/` and `QC_FILES_edivisive/selected_model-files/`.

Each model file represents one cell.

Chromosome names in the model files are expected without the `chr` prefix (`1`, `2`, … `X`). The script adds the prefix itself to look up chromosome-specific baselines (e.g. `chrX_n`) and chromosome bands.


## Output

All file names start with the date of the run and end with `rel` or `abs`, depending on the analysis type.

__Per sample__
* `<date>_<sample>_CNA-counts-per-Cell_<rel|abs>.xlsx`: total whole and partial gains and losses for each cell
* `<date>_<sample>_CNA-counts-per-Chr_<rel|abs>.xlsx`: whole and partial gains and losses for each chromosome (or arm), summed over all cells

__All samples__
* `<date>_All-CNA-freq_<rel|abs>.xlsx`: all alteration types per chromosome (or arm), one row per sample
* `<date>_Whole-gains-freq_`, `Whole-losses-freq_`, `Partial-gains-freq_` and `Partial-losses-freq_<rel|abs>.xlsx`: the same table split by alteration type
* `<date>_CNA_plots_<rel|abs>.pdf`: stacked bar graph of alterations per chromosome, one page per sample
* `<date>_CNA-Counting-parameters_<rel|abs>.txt`: the input/output folders, baselines and minimum segment size used

With `analysis.type = "relative"`, the values in the all-sample tables are the fraction of cells in a sample that carry the alteration. With `"absolute"`, they are the summed number of copies gained or lost over all cells.


## Settings

All settings are made in the RUN script.

| Setting | Options | Description |
|---|---|---|
| `analysis.type` | `"relative"` / `"absolute"` | `relative`: scores presence or absence of an alteration per chromosome. `absolute`: counts how many copies are gained or lost relative to the baseline |
| `selected.model` | `"dnaCopy"` / `"hmm"` / `"edivisive"` | AneuFinder model to analyse (case-sensitive) |
| `resolution` | `"chromosome"` / `"arm"` | Count per whole chromosome or per chromosome arm |
| `chromosomebands` | csv file | Chromosome bands of the reference genome (see below) |
| `chr_n` | number | Copy number baseline for all autosomes (e.g. 2 for diploid cells) |
| `chrX_n` | number | Baseline for the X chromosome (e.g. 1 for male-derived, 2 for female-derived cells) |
| `chr<N>_n`, `chr<N>_p_n`, `chr<N>_q_n` | number | Optional: a different baseline for a chromosome (e.g. `chr1_n <- 3`) or, at arm resolution, for one arm (e.g. `chr8_p_n <- 4`) |
| `segment_min_size` | number of bp | Segments shorter than this are ignored |

__File source:__ the RUN script contains two blocks to collect model files, one for unfiltered AneuFinder output and one for AneufinderFileFilter output. Run only the block that matches your input. If you run both, the second overwrites the first.


## Analysis at chromosome-arm resolution

At arm resolution, bins are assigned to the p- or q-arm using the chromosome band file: all bins that end before the end of the last p-band (the centromere) are counted as p-arm. Notes:

* The included `hg38_chromosomebands.csv` was downloaded from the [UCSC Table Browser](http://genome.ucsc.edu/cgi-bin/hgTables) (group: Mapping and Sequencing, track: Chromosome Band). For another genome build, download the matching table and set `chromosomebands` accordingly.
* Keep `segment_min_size` smaller than the smallest chromosome arm in your data; a segment is only counted if it is longer than this size. The script prints a warning for every arm that is shorter. The shortest arms in hg38 are Yp (10.4 Mb), 21p (12.0 Mb) and 22p (15.0 Mb).


## Instructions for use

1. Create a new project in RStudio (e.g. 'AneufinderCopyNumberCounter') and place the three files from this repository in the project folder.
2. Open `RUN_AneufinderCopyNumberCounter.R`, set `input_dir` and `output_dir`, and check the settings.
3. Choose the file-source block that matches your input (see above).
4. Run the script line by line. The counting starts with `AneufinderCopyNumberCounter(sampleIDs)` at the end of the RUN script.

There is normally no need to open the FUNC script, unless you want to change how alterations are counted or how the output is written.


## Version history

* __v8 (December 2026)__: counting at chromosome-arm resolution; per-arm copy number baselines; new per-cell output file; renamed output files; plot styling fixed (theme was not applied) and chromosome labels rotated. The per-sample `.Rdata` export of per-cell alterations was removed (replaced by the per-cell .xlsx file).
* __Earlier versions (2021–2022)__: counting of whole-chromosome and partial alterations per chromosome.


## License

GNU General Public License v3.0, see [LICENSE](LICENSE).


## Questions

For questions or problems, please open an [issue](https://github.com/TWvR/AneufinderCopyNumberCounter/issues) on GitHub.

Thomas van Ravesteyn, Kops Group, Hubrecht Institute
