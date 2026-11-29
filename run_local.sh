#!/bin/bash
# run_local.sh = runs the python analysis on my own computer
# usage: ./run_local.sh
# It runs IGF2BP1 vs pCDH, plus H. pylori vs pCDH as the second comparison.
# For other data, call python directly (see the README): python scripts/main.py counts_file meta_file test_group ref_group
# main.py checks that the input files exist, so the paths are not checked here
set -eo pipefail

# go to the folder this script is in
cd "$(dirname "$0")"

# turn on the python environment if there is one
if [ -f .venv/bin/activate ]; then
    source .venv/bin/activate
fi

python scripts/main.py data/salmon.merged.gene_counts.tsv data/metadata.csv IGF2BP1 pCDH hpylori pCDH
