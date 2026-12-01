# H. pylori / IGF2BP1 RNA-seq analysis

University mentored pipeline analysis that ran nf-core/rnaseq on raw sequencing files from GEO, then wrote a python script that finds the differentially expressed genes, makes the plots, and finds the pathways.

Data: GEO GSE338493 (human GES-1 cells). Paper: https://pmc.ncbi.nlm.nih.gov/articles/PMC13564185/

9 paired-end samples, 3 replicates each: IGF2BP1 overexpression, pCDH vector control, and H. pylori infected 6 hours. The two negative controls (GSM9875641, GSM9875642) were dropped on the instructor's advice to save Expanse computing allocation.

Main comparison is IGF2BP1 vs pCDH. Inputs are not hardcoded to this dataset.

## Repo Guide

- `scripts/` = the python analysis (`main.py` runs everything)
- `data/metadata.csv` = which sample is in which group. `data/paper_expected.csv` = what the paper found for some genes (used by the check at the end). The rest of `data/` and `results/` are excluded, due to size constraints.
- `run_local.sh` = runs the python analysis
- `requirements.txt` = python packages

## Part 1: Expanse (raw data to counts file)

Ran on SDSC Expanse in the online shell. Software: Java 17 (conda), Nextflow 25.04.8, SRA Toolkit 2.10.9, nf-core/rnaseq 3.26.0 with `--genome GRCh38` (STAR + Salmon).

The nf-core/rnaseq pipeline was chosen to match reproducibility with the PubMed publication. 

The Expanse scripts are not in this repo. The general steps were:

1. `bash setup_env.sh` (one time: folders, Java 17, Nextflow)
2. Put `srr_list.txt` and `mapping.txt` in the project folder (`mapping.txt` is `sample_name SRR_number`)
3. `sbatch download.sh` (prefetch + fasterq-dump, then gzip). Check that `ls fastq/*_1.fastq.gz | wc -l` gives 9.
4. `bash make_samplesheet.sh`
5. Copy `rnaseq.config` here, then `sbatch run_rnaseq.sh`
6. Download `salmon.merged.gene_counts.tsv` from `results/star_salmon/` into `data/` in this repo

Problems in utilizing the HPC:
- Expanse, specifically, needs both `--nodes` and `--ntasks-per-node` in every job, including nextflow's child jobs (that is why it is in `rnaseq.config`).
- `--skip_biotype_qc` is needed because the iGenomes annotation has no `gene_biotype`.
- No `set -u` in the scripts, conda crashes with it.

## Part 2: Python analysis

Version: Python 3.12.10.

```
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
./run_local.sh
```

`run_local.sh` runs `main.py` on this project's files: IGF2BP1 vs pCDH, plus H. pylori vs pCDH as a second comparison.

`main.py` runs these steps in order: load and check the counts and metadata, PCA of all samples, keep the two groups and drop low-count genes, pydeseq2, pick up and down DEGs (padj < 0.05, |log2FC| > 1), volcano plot and heatmap, Enrichr pathways on up and down genes, GSEA (gseapy prerank on all genes ranked by the DESeq2 stat), a lookup of single genes, the overlap of the DEGs of a second comparison, and an automatic check against the paper.

Output in `results/`: PCA, volcano plot, heatmap, the DESeq2 table, up and down gene lists, pathway tables (Enrichr and GSEA), the gene lookup, the second comparison files and `paper_check.csv`.

### Reproducibility 

What is needed:
- A salmon counts file from nf-core/rnaseq (tab separated, with `gene_id` and `gene_name` columns) 
- a csv with one row per sample, with columns called `sample` and `condition` (the group of each sample)

Give `main.py` the counts file, the metadata file, the group to test and the control group:

```
python scripts/main.py my_counts.tsv my_meta.csv drugA control
```

Two more groups at the end add a second comparison and the overlap of the DEGs:

```
python scripts/main.py my_counts.tsv my_meta.csv drugA control drugB control
```

The other settings (cutoffs, output folder, genes to look up, pathway libraries, GSEA permutations, paper file) are variables at the top of `scripts/main.py`.

## Comparison with the Published Figures 

The paper (Ning et al., Advanced Science 2026) deposited its raw RNA-seq data in GEO, but its own results, such as the DEG lists, are not public (they are available from the authors on request). So I compared my results with the paper's figures instead, and only qualitatively.

To do this, an automated check was created. At the end `main.py` reads `data/paper_expected.csv` (gene, comparison, up or down in the paper) and compares it to the DESeq2 results. Each gene gets a status: agrees, disagrees, same or opposite direction but not significant, not tested, or comparison not run. The table is printed and saved as `results/paper_check.csv`. If `data/paper_expected.csv` is missing the check is skipped.

The expected directions were read from the paper's figures and captions, so they are not exact and should be checked against the figures. Most of them come from qPCR and western blots, which are not RNA-seq. Only Fig 5A (SLC7A11 in infected cells) is a transcriptomic result.

Because the two negative controls were dropped (limited Expanse allocation), the paper's H. pylori vs control comparison and its 245 overlapping DEGs can not be reproduced. H. pylori vs pCDH is only a rough stand-in: pCDH is a vector cell line, and both comparisons share the same pCDH reference, so they are not independent.

On this data, IGF2BP1 vs pCDH does not agree with the paper for SLC7A11 (lower here, not higher), while H. pylori vs pCDH goes the same direction as the paper's infection result. See `results/paper_check.csv` after a run.

## Limits

- Compares two groups at a time (no batch or other factors), each group needs at least 2 samples.
- Needs the nf-core salmon counts format, and the samples in the counts and metadata must match.
- Enrichr and GSEA need internet (the run stops with an error without it), and the default libraries are with human reference data.
- Only 3 replicates per group.
- The paper used R (DESeq2, clusterProfiler), this uses python (pydeseq2, gseapy), so numbers will not match exactly.
