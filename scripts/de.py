### de.py = Differential expression with pydeseq2
### Two functions: run_deseq2 (fit the model and test) and pick_degs (choose the significant genes)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


# Run DESeq2 for test_group vs ref_group
### counts_T = Counts with samples as rows and genes as columns (from load.filter_samples)
### meta = Metadata for the same samples, with a "condition" column
### gene_names = Dictionary of gene_id to gene_name
def run_deseq2(counts_T, meta, gene_names, test_group, ref_group):
    dds = DeseqDataSet(counts=counts_T, metadata=meta, design="~condition")
    ### deseq2() corrects for sequencing depth, estimates the variation of each gene and fits the fold changes
    dds.deseq2()

    stats = DeseqStats(dds, contrast=["condition", test_group, ref_group])
    ### summary() runs the Wald test and the Benjamini-Hochberg correction
    stats.summary()

    results = stats.results_df.copy()
    results["gene_name"] = results.index.map(gene_names)

    ### Genes DESeq2 could not test have padj = NaN, so they are removed
    ### Returns the results table (one row per gene) and the fitted dds object
    results = results.dropna(subset=["padj"])
    return results, dds


# Pick the differentially expressed genes (DEG)
### Returns the up genes and the down genes as two separate tables.
def pick_degs(results, padj_cut, lfc_cut):
    sig = results[results["padj"] < padj_cut]
    up = sig[sig["log2FoldChange"] > lfc_cut]
    down = sig[sig["log2FoldChange"] < -lfc_cut]
    print("Genes tested:", len(results))
    print("Up genes:", len(up))
    print("Down genes:", len(down))
    return up, down
