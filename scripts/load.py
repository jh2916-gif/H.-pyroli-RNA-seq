### load.py = Reads the salmon counts file and the metadata file
### Two functions: load_data (read and check) and filter_samples (pick the two groups and remove low count genes)
import sys
import pandas as pd


# Load the counts and the metadata
### counts_file = Salmon counts table from nf-core/rnaseq (one row per gene, one column per sample)
### meta_file = Csv with one row per sample and a column that says which group it belongs to
### sample_col and condition_col are the names of those two metadata columns
def load_data(counts_file, meta_file, sample_col, condition_col):
    data = pd.read_csv(counts_file, sep="\t")

    for col in ["gene_id", "gene_name"]:
        if col not in data.columns:
            print("The counts file needs a column called", col)
            sys.exit(1)

    ### The gene names are not numbers, so they are kept in a dictionary
    gene_names = dict(zip(data["gene_id"], data["gene_name"]))

    counts = data.drop(columns=["gene_name"])
    counts = counts.set_index("gene_id")

    if counts.index.duplicated().any():
        print("Repeated gene_id found in", counts_file)
        sys.exit(1)

    ### Forces salmon counts to be whole numbers
    counts = counts.round().astype(int)

    meta = pd.read_csv(meta_file)
    for col in [sample_col, condition_col]:
        if col not in meta.columns:
            print("The metadata needs a column called", col, "- columns found:", list(meta.columns))
            sys.exit(1)
    ### The rest of the code calls the group column "condition", so other column names work too
    meta = meta.rename(columns={condition_col: "condition"})
    meta = meta.set_index(sample_col)

    ### The samples in both files must match
    if set(counts.columns) != set(meta.index):
        print("Samples in the counts file and the metadata do not match")
        print("counts:", list(counts.columns))
        print("metadata:", list(meta.index))
        sys.exit(1)

    counts = counts[meta.index]
    ### Returns the counts (genes x samples), the metadata, and a dictionary of gene_id -> gene_name
    return counts, meta, gene_names


# Keep only the two groups being compared and remove low count genes
### groups = list of the two group names
### min_counts = a gene is kept only if its total count across the kept samples is at least this
### Returns the filtered counts with samples as rows and the matching metadata
def filter_samples(counts, meta, groups, min_counts):
    sub_meta = meta[meta["condition"].isin(groups)]

    if sub_meta["condition"].nunique() != len(groups):
        print("Could not find all of these groups in the metadata:", groups)
        sys.exit(1)

    ### DESeq2 needs at least 2 samples per group to estimate the variation
    if sub_meta["condition"].value_counts().min() < 2:
        print("Each group needs at least 2 samples")
        print(sub_meta["condition"].value_counts())
        sys.exit(1)

    sub_counts = counts[sub_meta.index]
    print("Samples kept:", list(sub_counts.columns))

    # Drop low count genes
    totals = sub_counts.sum(axis=1)
    before = len(sub_counts)
    sub_counts = sub_counts[totals >= min_counts]
    print("Genes before filtering:", before)
    print("Genes after filtering:", len(sub_counts))

    # Transpose so rows are samples
    sub_counts = sub_counts.T
    return sub_counts, sub_meta
