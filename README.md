# GM_IBD_analysis

Bash and R scripts supporting the analyses reported in **â€œPropionate Fermentative Genes of the Gut Microbiome Decrease in Inflammatory Bowel Disease.â€** The repository contains code for gene-centric metagenomic analysis, together with metataxonomic and metabolomic analyses associated with the study.

**Associated publication**

Medina JM, FernÃ¡ndez-LÃ³pez R, Crespo J, de la Cruz F. Propionate Fermentative Genes of the Gut Microbiome Decrease in Inflammatory Bowel Disease. *Journal of Clinical Medicine*. 2021;10(10):2176. [https://doi.org/10.3390/jcm10102176](https://doi.org/10.3390/jcm10102176)

> This repository contains analysis scripts, not a fully automated end-to-end reproduction of every result in the article. The original input datasets, reference databases and several external helper tools are not included. Some scripts also retain paths and filenames from the original analysis environment; review the configuration notes below before running them.

## Repository contents

| File | Purpose |
|---|---|
| `HGM_MG_sample_analyzer.sh` | Converts a compressed FASTQ sample to FASTA with SeqKit and searches translated reads against a protein-family DIAMOND database (`blastx`). Produces a DIAMOND tabular match file. |
| `FG_reader.R` | Reads DIAMOND match files, associates them with metagenomic sample metadata, counts gene- and genus-level matches, and normalizes counts by the number of metagenomic reads. |
| `mg_sample_analyzer.R` | Performs gene-level abundance summaries, group comparisons and visualisation for selected fermentative genes; also contains genus-level comparison/plotting functions. |
| `seq_extractor_mwpi_calc.sh` | Extracts protein sequences from UHGG-style species proteomes using a list of sequence headers obtained upstream (for example, from HMMER), then calculates predicted isoelectric point and molecular weight and creates a plot using IPC. |
| `metataxonomics_IBD.R` | Processes taxonomic profiles, cleans taxonomy labels, aggregates abundances at genus level and summarises profiles by disease status. |
| `metabolomics_IBD_v2.R` | Selects lactate, butyrate and propionate measurements from the HMP2 metabolomics table and generates exploratory plots by disease status. |
| `LICENSE` | MIT License. |

## Analysis overview

The scripts cover several related but partly independent analysis tasks:

1. **Gene-family sequence preparation.** `seq_extractor_mwpi_calc.sh` retrieves sequences from the supplied proteome collection using a header list generated upstream. The final FASTA can be used to prepare a protein database for downstream searches.
2. **Metagenomic read searches.** `HGM_MG_sample_analyzer.sh` converts each FASTQ sample to FASTA and runs DIAMOND `blastx` against a user-provided `.dmnd` database.
3. **Match processing and gene-level analysis.** `FG_reader.R` imports match tables and sample metadata to calculate normalized gene/genus counts. `mg_sample_analyzer.R` analyses prepared per-gene tables and generates group-level summaries and plots.
4. **Complementary multi-omic analyses.** `metataxonomics_IBD.R` and `metabolomics_IBD_v2.R` process taxonomic and metabolomic data, respectively.

The repository does not currently provide a single workflow manager or a top-level command that runs all these steps. The scripts should therefore be configured and run individually.

## Requirements

### Command-line tools

- Bash on Linux or another Unix-like system.
- [SeqKit](https://bioinf.shenwei.me/seqkit/) for FASTQ-to-FASTA conversion (`seqkit fq2fa`).
- [DIAMOND](https://github.com/bbuchfink/diamond) for translated nucleotide-to-protein searches (`diamond blastx`) and a pre-built protein database (`.dmnd`).
- A UHGG-style collection of protein FASTA files for the sequence-extraction step.
- HMMER output containing the sequence headers to be extracted (generated upstream; HMMER is not invoked by `seq_extractor_mwpi_calc.sh` itself).

### R packages

The R scripts use:

- `tidyverse`
- `dunn.test` (used by `mg_sample_analyzer.R`)

Install the packages in R with:

```r
install.packages(c("tidyverse", "dunn.test"))
```

### Legacy Python dependencies

`seq_extractor_mwpi_calc.sh` currently activates a Conda environment named `py2` and expects:

- Python 2;
- `faSomeRecords.py` (external helper; it is not included in this repository);
- IPC 1.0 (`ipc-1.0/ipc/ipc.py`), with its Python dependencies, including NumPy, SciPy and Matplotlib.

This is a legacy part of the workflow. The helper script and IPC installation must be obtained and configured separately. The current script assumes particular paths for the Conda installation and IPC files.

## Inputs and configuration

The scripts expect data files and reference resources that are not distributed in this repository. Depending on the analysis, these include:

- UHGG protein FASTA files and a HMMER-derived sequence-header list;
- a curated protein-family DIAMOND database (`.dmnd`);
- quality-controlled metagenomic FASTQ files;
- DIAMOND match tables;
- sample metadata tables (including the metagenomic read-count metadata);
- taxonomic profile tables;
- the HMP2 metabolomics table.

The study used public resources including the [Integrative Human Microbiome Project / IBDMDB](https://ibdmdb.org/) and [UHGG](https://www.ebi.ac.uk/metagenomics/). Use the dataset versions and sample definitions appropriate to the analysis being reproduced; the scripts do not download or validate these inputs automatically.

### Important path settings

Several scripts contain hard-coded or analysis-environment-specific paths. Before execution, inspect and update at least the following:

- `FG_reader.R`: the working directory, metadata path and output paths;
- `metataxonomics_IBD.R`: the working directory and metadata/taxonomic-profile filenames;
- `metabolomics_IBD_v2.R`: the working directory and metadata/metabolomics filenames;
- `mg_sample_analyzer.R`: the working directory and the expected per-gene input tables;
- `HGM_MG_sample_analyzer.sh`: the DIAMOND executable path (`~/diamond/diamond`);
- `seq_extractor_mwpi_calc.sh`: the Conda initialisation path, environment name, helper-script location and IPC path.

Do not assume that the paths shown in the scripts exist on another computer.

## Running the scripts

### 1. Extract candidate protein sequences

After preparing the UHGG-style proteome directory and the HMMER-derived header list, run:

```bash
bash seq_extractor_mwpi_calc.sh \
  <proteome_directory> \
  <hmmer_header_list> \
  <output_sequences.faa> \
  <temporary_pi_mw_table> \
  <pi_mw_plot.png>
```

The script removes its temporary per-proteome FASTA files and also removes the intermediate pI/molecular-weight table after generating the plot. Check the script before running it if those intermediate files need to be retained.

### 2. Search metagenomic reads

For one sample:

```bash
bash HGM_MG_sample_analyzer.sh sample_R1.fastq.gz gene_family.dmnd
```

The script creates a temporary FASTA file, runs DIAMOND `blastx`, and removes the FASTA intermediate when the search finishes. The DIAMOND output is written to the current working directory. The DIAMOND executable is currently referenced as `~/diamond/diamond` inside the script.

### 3. Run the R analyses

Once the relevant input tables are in place and the working-directory settings have been updated, the scripts can be run individually, for example:

```bash
Rscript metataxonomics_IBD.R
Rscript metabolomics_IBD_v2.R
Rscript FG_reader.R
Rscript mg_sample_analyzer.R
```

These commands are examples of how to launch the scripts; they do not remove the need to configure the paths and input filenames inside each script.

## Reproducibility notes

A few details should be checked before treating the scripts as a directly executable workflow:

- `HGM_MG_sample_analyzer.sh` currently asks DIAMOND to write **eight** output columns, whereas `FG_reader.R` assigns **six** column names to each imported match file. Confirm which match-file format is intended and make the producer and consumer agree before chaining these scripts.
- `FG_reader.R` currently writes files named `rpob_all.tsv` and `rpob_genus.tsv`, while `mg_sample_analyzer.R` reads gene-specific files such as `tdcd_all.tsv`, `pduw_all.tsv`, `pct_all.tsv`, `prpe_all.tsv` and `acka_all.tsv`. These names and the intended intermediate-generation step need to be reconciled for a fully reproducible metagenomic workflow.
- `seq_extractor_mwpi_calc.sh` relies on Python 2 and external helper/software paths. These dependencies are not vendored or version-pinned here.
- Input paths, database releases, software versions and several analysis parameters are not centrally specified. Record the exact versions and settings used when reproducing or extending the analysis.

The scripts are published as research code associated with the article. Review the input assumptions and intermediate formats before using them with a different cohort or dataset.

## Citation

Please cite the associated publication when using or adapting these scripts:

Medina JM, FernÃ¡ndez-LÃ³pez R, Crespo J, de la Cruz F. *Propionate Fermentative Genes of the Gut Microbiome Decrease in Inflammatory Bowel Disease*. Journal of Clinical Medicine. 2021;10(10):2176. [https://doi.org/10.3390/jcm10102176](https://doi.org/10.3390/jcm10102176)

## License

This repository is distributed under the MIT License. See [`LICENSE`](LICENSE) for details.

