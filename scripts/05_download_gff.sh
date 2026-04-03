#!/usr/bin/env bash
# =============================================================================
# Script 05: Download NCBI RefSeq GFF3 annotation files
# Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
# Author: Bipul Bhattarai, University of South Dakota
# =============================================================================
set -euo pipefail

export PATH="/Users/bipul/miniconda3/bin:$PATH"

PROJECT="$HOME/cyano_nif_pangenome"
META="$PROJECT/data/metadata"
GFF_FLAT="$PROJECT/data/genomes/ncbi_gff_flat"
GFF_RAW="$PROJECT/data/genomes/raw/ncbi_gff"

echo "========================================"
echo "Step 5: Download NCBI GFF3 annotations"
echo "========================================"

echo "[1/3] Downloading GFF3 files for all 80 genomes..."
datasets download genome accession \
  --inputfile "$META/accessions.txt" \
  --include gff3 \
  --filename "$PROJECT/data/genomes/raw/nostocales_gff.zip" \
  --no-progressbar

echo "Downloaded: $(ls -lh $PROJECT/data/genomes/raw/nostocales_gff.zip | awk '{print $5}')"

echo ""
echo "[2/3] Unzipping..."
unzip -o "$PROJECT/data/genomes/raw/nostocales_gff.zip" \
  -d "$GFF_RAW/" > /dev/null

echo "[3/3] Flattening GFF files with accession prefix..."
mkdir -p "$GFF_FLAT"

find "$GFF_RAW/ncbi_dataset/data/" -name "genomic.gff" | while read f; do
    ACC=$(basename $(dirname "$f"))
    cp "$f" "$GFF_FLAT/${ACC}.gff"
done

N=$(ls "$GFF_FLAT/"*.gff 2>/dev/null | wc -l | tr -d ' ')
echo ""
echo "GFF files collected: $N"
test "$N" -ge 10 && echo "✅ Step 5 complete" || { echo "ERROR: Too few GFF files"; exit 1; }

echo ""
echo "Sample nif annotations (verify):"
grep -i "nitrogenase\|nifH\|nifD\|nifK" \
  "$GFF_FLAT/"*.gff 2>/dev/null | head -5
