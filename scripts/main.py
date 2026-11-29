### main.py = Runs the whole analysis in order, from the counts file to the figures and tables.
### Run it from the repo folder, with the files and the groups to compare:
###   python scripts/main.py counts_file meta_file test_group ref_group
import os
import sys

from load import load_data, filter_samples
from de import run_deseq2, pick_degs
from plots import make_pca_plot, make_volcano_plot, make_heatmap, make_gene_plot, make_gsea_plot
from enrichment import run_enrichment, run_gsea
from compare import intersect_degs, check_genes, check_paper

# Settings
### Folder for the output
outdir = "results"

### DEG cutoffs (lfc_cut = 1 is a 2 fold change)
padj_cut = 0.05
lfc_cut = 1.0

### Genes with fewer total counts than 10 are removed
min_counts = 10

### Number of genes in the heatmap
top_n = 25

### Names of the columns in the metadata file.
sample_col = "sample"
condition_col = "condition"

### Genes to look up and plot
genes = ["SLC7A11", "GPX4", "NFE2L2", "TGFBR1", "CHAC1", "IGF2BP1"]

### Gene set libraries for Enrichr and GSEA
libraries = ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"]

### Random shuffles for the GSEA p values
gsea_permutations = 1000

### Csv with the direction the paper shows for each gene
paper_file = "data/paper_expected.csv"

# Command line input
### sys.argv[0] is the script name. 5 = 4 inputs, 7 = 4 inputs + the second comparison
if len(sys.argv) not in (5, 7):
    print("Usage: python scripts/main.py counts_file meta_file test_group ref_group [test_group2 ref_group2]")
    sys.exit(1)

counts_file = sys.argv[1]
meta_file = sys.argv[2]
test_group = sys.argv[3]
ref_group = sys.argv[4]
test_group2 = None
ref_group2 = None
if len(sys.argv) == 7:
    test_group2 = sys.argv[5]
    ref_group2 = sys.argv[6]

### Name of each comparison
label1 = test_group + " vs " + ref_group
label2 = None
if test_group2 is not None:
    label2 = test_group2 + " vs " + ref_group2

os.makedirs(outdir, exist_ok=True)

# 1. Load
for path in [counts_file, meta_file]:
    if not os.path.exists(path):
        print("Cannot find file:", path)
        sys.exit(1)
counts, meta, gene_names = load_data(counts_file, meta_file, sample_col, condition_col)
print("Loaded", counts.shape[0], "genes and", counts.shape[1], "samples")

# 2. QC with all the samples
### Groups that are not part of the comparison, like H. pylori
make_pca_plot(counts, meta, outdir + "/pca_all_samples.png")

# 3. Select the two groups, filter and transpose
counts_T, sub_meta = filter_samples(counts, meta, [test_group, ref_group], min_counts)

# 4. Differential expression
### Saves every tested gene
results, dds = run_deseq2(counts_T, sub_meta, gene_names, test_group, ref_group)
results.to_csv(outdir + "/deseq2_results_all.csv")

# 5. Pick the DEGs
up, down = pick_degs(results, padj_cut, lfc_cut)
up.to_csv(outdir + "/degs_up.csv")
down.to_csv(outdir + "/degs_down.csv")

# 6. Plots
make_volcano_plot(results, padj_cut, lfc_cut, outdir + "/volcano.png")
make_heatmap(dds, results, outdir + "/heatmap_top_genes.png", top_n)

# 7. Pathways
### Up and down are tested separately, with all the tested genes as the background
background = results["gene_name"]
run_enrichment(up["gene_name"], background, libraries, outdir + "/enrichment_up.csv")
run_enrichment(down["gene_name"], background, libraries, outdir + "/enrichment_down.csv")

# 8. GSEA
### Uses all the tested genes ranked by the DESeq2 stat
gsea = run_gsea(results, libraries, gsea_permutations, outdir + "/gsea_results.csv")
make_gsea_plot(gsea, outdir + "/gsea_top_pathways.png")

# 9. Look up single genes
if len(genes) > 0:
    check_genes(genes, results, up, down, outdir + "/genes_check.csv")
    make_gene_plot(counts, meta, gene_names, genes, outdir + "/genes_expression.png")

# 10. Second comparison and the overlap of the DEGs
### The paper did this to get its 245 genes. It repeats steps 3 to 5 for the second pair.
if test_group2 is not None:
    print("\nSecond comparison:", test_group2, "vs", ref_group2)
    counts_T2, sub_meta2 = filter_samples(counts, meta, [test_group2, ref_group2], min_counts)
    results2, dds2 = run_deseq2(counts_T2, sub_meta2, gene_names, test_group2, ref_group2)
    results2.to_csv(outdir + "/deseq2_results_all_2.csv")
    up2, down2 = pick_degs(results2, padj_cut, lfc_cut)
    up2.to_csv(outdir + "/degs_up_2.csv")
    down2.to_csv(outdir + "/degs_down_2.csv")
    make_volcano_plot(results2, padj_cut, lfc_cut, outdir + "/volcano_2.png")

    both = intersect_degs(up, down, up2, down2, label1, label2,
                          outdir + "/venn_two_comparisons.png",
                          outdir + "/degs_overlap.csv")

    ### Pathways of the overlapping genes (background = genes tested in both)
    background2 = list(set(results["gene_name"]) & set(results2["gene_name"]))
    run_enrichment(both["gene_name"], background2, libraries, outdir + "/enrichment_overlap.csv")

# 11. Automated check against the paper
### Compares the direction results with the paper
if os.path.exists(paper_file):
    results_by_label = {label1: results}
    if test_group2 is not None:
        results_by_label[label2] = results2
    check_paper(paper_file, results_by_label, padj_cut, outdir + "/paper_check.csv")
else:
    print("Could not find", paper_file, "so the paper check was skipped")

print("Done", outdir)
