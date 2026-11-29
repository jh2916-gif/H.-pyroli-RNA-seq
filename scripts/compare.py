### compare.py = Compare gene lists: two comparisons and single genes
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Circle


# Draw a Venn diagram of two sets of genes
### set_a and set_b = Python sets of gene names, label_a and label_b = names written above the circles
def draw_venn(set_a, set_b, label_a, label_b, filename):
    both = set_a & set_b
    plt.figure(figsize=(6, 5))
    ax = plt.gca()
    ax.add_patch(Circle((-0.6, 0), 1, color="red", alpha=0.4))
    ax.add_patch(Circle((0.6, 0), 1, color="blue", alpha=0.4))
    ### The numbers go in the left (only a), the middle (both), and the right section (only b)
    ax.text(-1.1, 0, str(len(set_a - set_b)), ha="center")
    ax.text(0, 0, str(len(both)), ha="center")
    ax.text(1.1, 0, str(len(set_b - set_a)), ha="center")
    ax.text(-0.6, 1.15, label_a, ha="center", fontsize=8)
    ax.text(0.6, 1.15, label_b, ha="center", fontsize=8)
    ax.set_xlim(-2, 2)
    ax.set_ylim(-1.5, 1.5)
    ax.set_aspect("equal")
    ax.axis("off")
    plt.title("Overlap of DEGs")
    plt.savefig(filename, dpi=300)
    plt.close()


# Overlap of the DEGs from two comparisons
### The paper did this to get its 245 genes (IGF2BP1 overexpression and H. pylori infection).
### up1 and down1 = DEGs of comparison 1, up2 and down2 = DEGs of comparison 2.
### Saves a table of the shared genes and returns it.
def intersect_degs(up1, down1, up2, down2, label1, label2, filename, out_csv):
    deg1 = pd.concat([up1, down1]).drop_duplicates("gene_name")
    deg2 = pd.concat([up2, down2]).drop_duplicates("gene_name")
    deg1 = deg1[["gene_name", "log2FoldChange", "padj"]]
    deg2 = deg2[["gene_name", "log2FoldChange", "padj"]]

    both = pd.merge(deg1, deg2, on="gene_name", suffixes=("_1", "_2"))
    ### Same direction if the two fold changes multiply to a positive number.
    both["same_direction"] = (both["log2FoldChange_1"] * both["log2FoldChange_2"]) > 0
    both.to_csv(out_csv, index=False)

    print("DEGs in", label1, ":", len(deg1))
    print("DEGs in", label2, ":", len(deg2))
    print("Overlap:", len(both), "genes, same direction:", both["same_direction"].sum())

    draw_venn(set(deg1["gene_name"]), set(deg2["gene_name"]), label1, label2, filename)
    return both


# Look up single genes (for example the genes named in the paper)
### For each gene it gives the fold change, padj and if it is an up DEG, a down DEG or not a DEG.
### "not tested" means the gene is missing or was removed by the low count filter.
def check_genes(genes, results, up, down, out_csv):
    rows = []
    for gene in genes:
        hit = results[results["gene_name"].str.upper() == gene.upper()]
        if len(hit) == 0:
            rows.append([gene, None, None, "not tested"])
            continue
        gene_id = hit.index[0]
        if gene_id in up.index:
            status = "up DEG"
        elif gene_id in down.index:
            status = "down DEG"
        else:
            status = "not a DEG"
        rows.append([gene, hit.iloc[0]["log2FoldChange"], hit.iloc[0]["padj"], status])

    table = pd.DataFrame(rows, columns=["gene", "log2FoldChange", "padj", "status"])
    table.to_csv(out_csv, index=False)
    print(table.to_string(index=False))
    return table


# Automated check against the paper to compare results
### The publication only lists figures as public RNA seq results
def check_paper(expected_file, results_by_label, padj_cut, out_csv):
    ### expected_file = Csv with the direction the paper shows for each gene
    expected = pd.read_csv(expected_file)
    rows = []
    for _, row in expected.iterrows():
        label = row["comparison"]
        if label not in results_by_label:
            rows.append([row["gene"], label, row["expected"], None, None, "comparison not run", row["source"], row["note"]])
            continue
        ### results_by_label = Dictionary of comparison label -> results table from run_deseq2
        results = results_by_label[label]
        hit = results[results["gene_name"].str.upper() == row["gene"].upper()]
        if len(hit) == 0:
            rows.append([row["gene"], label, row["expected"], None, None, "not tested", row["source"], row["note"]])
            continue

        lfc = hit.iloc[0]["log2FoldChange"]
        padj = hit.iloc[0]["padj"]
        if lfc > 0:
            ours = "up"
        else:
            ours = "down"

        if ours == row["expected"] and padj < padj_cut:
            status = "agrees"
        elif ours == row["expected"]:
            status = "same direction, not significant"
        elif padj < padj_cut:
            status = "disagrees"
        else:
            status = "opposite direction, not significant"
        rows.append([row["gene"], label, row["expected"], lfc, padj, status, row["source"], row["note"]])

    columns = ["gene", "comparison", "paper_expected", "our_log2FC", "our_padj", "status", "paper_source", "note"]
    table = pd.DataFrame(rows, columns=columns)
    table.to_csv(out_csv, index=False)

    print(table[["gene", "comparison", "paper_expected", "our_log2FC", "our_padj", "status"]].to_string(index=False))
    ### Rows that were not run or not tested are not counted as checked.
    checked = table[~table["status"].isin(["comparison not run", "not tested"])]
    print("Genes that agree with the paper:", (checked["status"] == "agrees").sum(), "out of", len(checked))
    return table
