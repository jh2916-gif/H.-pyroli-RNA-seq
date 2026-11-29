### enrichment.py = Pathway analysis with gseapy: enrichr (run_enrichment) and GSEA with prerank (run_gsea)
### Enrichr checks if a gene list has more genes from a pathway than expected by chance
import pandas as pd
import gseapy as gp


# Run enrichment on one gene list
### gene_list = The genes to test
### background = All the genes that were tested
### libraries = Names of the Enrichr gene set libraries (GO, KEGG, Reactome)
def run_enrichment(gene_list, background, libraries, out_csv):
    if len(gene_list) < 5:
        print("Fewer than 5 genes, skipping", out_csv)
        return

    enr = gp.enrichr(gene_list=list(gene_list),
                     gene_sets=libraries,
                     background=list(background),
                     outdir=None)

    results = enr.results
    results = results[results["Adjusted P-value"] < 0.05]
    results.to_csv(out_csv, index=False)
    print("Significant pathways:", len(results), "saved to", out_csv)


# Run GSEA (gene set enrichment analysis) with gseapy.prerank
### results = The full results table from run_deseq2
### permutations = How many random shuffles are used for the p values
### Returns the pathways with FDR q value below 0.05
def run_gsea(results, libraries, permutations, out_csv):
    ### The score is the DESeq2 stat (log2 fold change divided by its error)
    ranking = results.dropna(subset=["stat"])
    ### If a gene name is repeated, keep the row with the biggest score.
    ranking = ranking.loc[ranking["stat"].abs().sort_values(ascending=False).index]
    ranking = ranking.drop_duplicates("gene_name")
    ranking = ranking.set_index("gene_name")["stat"].sort_values(ascending=False)

    tables = []
    for library in libraries:
        pre = gp.prerank(rnk=ranking, gene_sets=library, permutation_num=permutations,
                         min_size=15, max_size=500, seed=6, threads=4, outdir=None)
        table = pre.res2d.copy()
        table["Gene_set"] = library
        tables.append(table)

    all_results = pd.concat(tables)
    ### The numbers can come back as text.
    all_results["NES"] = pd.to_numeric(all_results["NES"], errors="coerce")
    all_results["FDR q-val"] = pd.to_numeric(all_results["FDR q-val"], errors="coerce")
    ### NES > 0 = pathway genes are mostly higher in the test group, NES < 0 = mostly lower.
    significant = all_results[all_results["FDR q-val"] < 0.05].sort_values("NES", ascending=False)
    significant.to_csv(out_csv, index=False)
    print("GSEA significant pathways:", len(significant), "saved to", out_csv)
    return significant
