#!/usr/bin/env bash
# =============================================================================
# run_all.sh — Master pipeline for Nostocales Nif Pangenomics
# Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
# Author: Bipul Bhattarai, University of South Dakota
#
# Usage:
#   chmod +x run_all.sh
#   ./run_all.sh
#
# Prerequisites:
#   conda activate pangenome   (env with ppanggolin + ncbi-datasets-cli)
#   ~10 GB free disk space
#   Internet access (NCBI)
# =============================================================================
set -euo pipefail

export PATH="/Users/bipul/miniconda3/bin:$PATH"

echo "=============================================="
echo "Nostocales Nif Pangenomics Pipeline"
echo "=============================================="
echo "Start: $(date)"
echo ""

# Activate conda env
conda activate pangenome 2>/dev/null || true

# Step 1: Download genomes
echo ">>> Step 1: Download genomes"
bash scripts/01_download_genomes.sh
echo ""

# Step 2 is called from within Step 1 (02_select_genomes.py)

# Step 3: QC and normalize
echo ">>> Step 3: QC and normalize FASTA"
python3 scripts/03_qc_normalize.py
echo ""

# Step 4: PPanGGOLiN
echo ">>> Step 4: PPanGGOLiN pangenome analysis"
bash scripts/04_run_ppanggolin.sh
echo ""

# Step 5: Download GFF files
echo ">>> Step 5: Download NCBI GFF3 annotations"
bash scripts/05_download_gff.sh
echo ""

# Step 6: Nif gene partition mapping
echo ">>> Step 6: Map nif genes to partitions"
python3 scripts/06_nif_partition_mapping.py
echo ""

# Step 7: Generate figures
echo ">>> Step 7: Generate publication figures"
python3 scripts/07_generate_figures.py
echo ""

echo "=============================================="
echo "Pipeline complete: $(date)"
echo "Key output: ~/cyano_nif_pangenome/nif_search/nif_genes_partition_mapping.tsv"
echo "Figures:    ~/cyano_nif_pangenome/figures/"
echo "Paper:      paper/main.tex"
echo "=============================================="
