#!/usr/bin/env bash
# =============================================================================
# Script 01: Download Nostocales RefSeq genomes from NCBI
# Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
# Author: Bipul Bhattarai, University of South Dakota
# =============================================================================
set -euo pipefail

export PATH="/Users/bipul/miniconda3/bin:$PATH"

PROJECT="$HOME/cyano_nif_pangenome"
META="$PROJECT/data/metadata"

echo "========================================"
echo "Step 1: Download Nostocales genomes"
echo "========================================"

# Create project directory tree
mkdir -p "$PROJECT/data/genomes/raw"
mkdir -p "$PROJECT/data/genomes/fasta"
mkdir -p "$PROJECT/data/genomes/fasta_clean"
mkdir -p "$PROJECT/data/genomes/fasta_final"
mkdir -p "$PROJECT/data/genomes/ncbi_gff_flat"
mkdir -p "$META"
mkdir -p "$PROJECT/data/qc"
mkdir -p "$PROJECT/annotations"
mkdir -p "$PROJECT/pangenome"
mkdir -p "$PROJECT/nif_search"
mkdir -p "$PROJECT/figures"
mkdir -p "$PROJECT/paper"

echo "[1/5] Checking datasets CLI..."
datasets --version

echo ""
echo "[2/5] Fetching Nostocales RefSeq metadata (taxon 40501)..."
datasets summary genome taxon "Nostocales" \
  --assembly-source refseq \
  --as-json-lines \
  > "$META/nostocales_refseq_all.jl"
echo "Records fetched: $(wc -l < $META/nostocales_refseq_all.jl)"

echo ""
echo "[3/5] Selecting best 80 genomes..."
python3 scripts/02_select_genomes.py

echo ""
echo "[4/5] DRY RUN — testing 3 genomes..."
TEST=$(head -3 "$META/accessions.txt" | tr '\n' ',' | sed 's/,$//')
echo "Test accessions: $TEST"
datasets download genome accession $TEST \
  --include genome \
  --filename "$PROJECT/data/genomes/raw/test_3.zip" \
  --no-progressbar
unzip -o "$PROJECT/data/genomes/raw/test_3.zip" \
  -d "$PROJECT/data/genomes/raw/test_unzip/" > /dev/null
N_TEST=$(find "$PROJECT/data/genomes/raw/test_unzip/" -name "*.fna" | wc -l | tr -d ' ')
echo "Test FASTA files: $N_TEST"
if [ "$N_TEST" -eq 0 ]; then
  echo "ERROR: Dry run failed. Check network." && exit 1
fi
echo "[OK] Dry run passed"

echo ""
echo "[5/5] FULL DOWNLOAD — all 80 genomes..."
datasets download genome accession \
  --inputfile "$META/accessions.txt" \
  --include genome \
  --filename "$PROJECT/data/genomes/raw/nostocales_80.zip" \
  --no-progressbar

unzip -o "$PROJECT/data/genomes/raw/nostocales_80.zip" \
  -d "$PROJECT/data/genomes/raw/unzipped/" > /dev/null

find "$PROJECT/data/genomes/raw/unzipped/" -name "*.fna" \
  -exec cp -f {} "$PROJECT/data/genomes/fasta/" \;

N=$(ls "$PROJECT/data/genomes/fasta/"*.fna 2>/dev/null | wc -l | tr -d ' ')
echo ""
echo "Total FASTA files downloaded: $N"
test "$N" -ge 10 && echo "[OK] Step 1 complete" || { echo "ERROR: Too few genomes"; exit 1; }
