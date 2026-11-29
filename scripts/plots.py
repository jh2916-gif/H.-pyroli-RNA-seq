### plots.py = All the figures: PCA, volcano plot, heatmap, single gene plot and GSEA plot
### pyplot draws the plots, seaborn draws the heatmap, sklearn does the PCA
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA


# PCA of all the samples
### counts = Genes in rows and samples in columns
### meta = Metadata with the "condition" column as the key
def make_pca_plot(counts, meta, filename):
    # Transpose so rows are samples, then log transform
    ### The log2 stops a few very high genes from dominating, and the +1 avoids log(0)
    expression = np.log2(counts.T + 1)

    ### Remove genes with the same value in every sample (no information)
    expression = expression.loc[:, expression.var(axis=0) > 0]

    ### n_components=2 keeps PC1 and PC2, the two axes with the most variation
    pca = PCA(n_components=2)
    pca_results = pca.fit_transform(expression)
    pca_df = pd.DataFrame(data=pca_results, columns=["PC1", "PC2"])
    pca_df["Sample"] = expression.index
    pca_df["Group"] = meta.loc[expression.index, "condition"].values

    ### Percentage of the variation that each PC explains
    pc1_variance = pca.explained_variance_ratio_[0] * 100
    pc2_variance = pca.explained_variance_ratio_[1] * 100

    # Plot, one color per group
    ### i % len(colors) starts over at the first color if there are more groups than colors
    colors = ["blue", "red", "green", "orange", "purple", "brown", "pink", "cyan"]
    plt.figure(figsize=(8, 6))
    i = 0
    for group in pca_df["Group"].unique():
        group_data = pca_df[pca_df["Group"] == group]
        plt.scatter(group_data["PC1"], group_data["PC2"],
                    label=group, color=colors[i % len(colors)], s=100)
        for _, row in group_data.iterrows():
            plt.annotate(row["Sample"], (row["PC1"], row["PC2"]), fontsize=8)
        i = i + 1

    plt.xlabel(f"PC1 ({pc1_variance:.2f}% variance explained)")
    plt.ylabel(f"PC2 ({pc2_variance:.2f}% variance explained)")
    plt.title("PCA of all samples")
    plt.legend(title="Groups")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
    print("PC1 explains", round(pc1_variance, 2), "% and PC2 explains", round(pc2_variance, 2), "%")


# Volcano plot
### Each dot is a gene. x = log2 fold change, y = -log10 adjusted p value
### results = The full results table from run_deseq2
def make_volcano_plot(results, padj_cut, lfc_cut, filename):
    ### The tiny number avoids log10(0) if a padj is exactly 0.
    y = -np.log10(results["padj"] + 1e-300)
    x = results["log2FoldChange"]

    ### Same cutoffs as pick_degs.
    is_up = (results["padj"] < padj_cut) & (x > lfc_cut)
    is_down = (results["padj"] < padj_cut) & (x < -lfc_cut)
    not_sig = ~(is_up | is_down)

    plt.figure(figsize=(8, 6))
    plt.scatter(x[not_sig], y[not_sig], color="grey", s=5, label="not significant")
    plt.scatter(x[is_up], y[is_up], color="red", s=8, label="up")
    plt.scatter(x[is_down], y[is_down], color="blue", s=8, label="down")
    plt.axhline(-np.log10(padj_cut), linestyle="--", color="black", linewidth=0.8)
    plt.axvline(lfc_cut, linestyle="--", color="black", linewidth=0.8)
    plt.axvline(-lfc_cut, linestyle="--", color="black", linewidth=0.8)
    plt.xlabel("log2 fold change")
    plt.ylabel("-log10 adjusted p value")
    plt.title("Volcano plot")
    plt.legend()
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()


# Heatmap of the top genes (lowest padj)
### Rows are genes and columns are samples.
### dds = The fitted DESeq2 object
### top_n = Amount of genes
def make_heatmap(dds, results, filename, top_n):
    top = results.sort_values("padj").head(top_n)

    ### normed_counts = Counts corrected for sequencing depth (samples x genes)
    normed = pd.DataFrame(dds.layers["normed_counts"],
                          index=dds.obs_names, columns=dds.var_names)
    normed = np.log2(normed + 1)

    ### Keep the top genes and flip the table so genes are rows, labeled with gene names
    table = normed[top.index].T
    table.index = top["gene_name"].values

    ### z_score=0 scales each gene on its own so all genes can share one color scale
    ### clustermap also orders the rows and columns so similar ones are next to each other
    g = sns.clustermap(table, z_score=0, cmap="vlag", figsize=(8, 10))
    g.savefig(filename, dpi=300)
    plt.close()


# Expression of single genes in all samples
### genes = List of gene names to plot
def make_gene_plot(counts, meta, gene_names, genes, filename):
    ### Simple counts per million, only for looking at the genes
    cpm = counts / counts.sum(axis=0) * 1000000

    ### Gene name (upper case) -> gene_id
    #### Uses the first one if a name is repeated
    name_to_id = {}
    for gene_id, name in gene_names.items():
        name_to_id.setdefault(str(name).upper(), gene_id)

    found = []
    for gene in genes:
        if gene.upper() in name_to_id:
            found.append(gene)
        else:
            print("Gene not in the counts file:", gene)
    if len(found) == 0:
        return

    colors = ["blue", "red", "green", "orange", "purple", "brown", "pink", "cyan"]
    groups = list(meta["condition"].unique())
    fig, axes = plt.subplots(1, len(found), figsize=(3 * len(found), 4), squeeze=False)
    for ax, gene in zip(axes[0], found):
        values = np.log2(cpm.loc[name_to_id[gene.upper()]] + 1)
        for i, group in enumerate(groups):
            samples = meta.index[meta["condition"] == group]
            ### One dot per sample
            ### the black line is the group mean
            ax.scatter([i] * len(samples), values[samples], color=colors[i % len(colors)], s=60)
            ax.hlines(values[samples].mean(), i - 0.25, i + 0.25, color="black")
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels(groups, rotation=45, ha="right")
        ax.set_title(gene)
        ax.set_ylabel("log2(CPM + 1)")
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()


# Bar plot of the top GSEA pathways
### NES (normalized enrichment score): positive (red) = higher in the test group, negative (blue) = lower
### The top_n most positive and top_n most negative pathways are shown
### gsea = The significant pathways from run_gsea
def make_gsea_plot(gsea, filename, top_n=10):
    if len(gsea) == 0:
        print("No significant GSEA pathways, skipping", filename)
        return

    ### gsea is sorted from the highest NES to the lowest, so head() is up and tail() is down
    top = pd.concat([gsea.head(top_n), gsea.tail(top_n)]).drop_duplicates("Term")
    top = top.sort_values("NES")

    colors = []
    for nes in top["NES"]:
        if nes > 0:
            colors.append("red")
        else:
            colors.append("blue")

    ### Cut long pathway names so they fit.
    labels = [term[:60] for term in top["Term"]]
    plt.figure(figsize=(10, 0.35 * len(top) + 2))
    plt.barh(labels, top["NES"], color=colors)
    plt.axvline(0, color="black", linewidth=0.8)
    plt.xlabel("Normalized enrichment score (NES)")
    plt.title("Top GSEA pathways")
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
