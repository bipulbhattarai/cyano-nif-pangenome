#!/usr/bin/env bash
# =============================================================================
# Script 04: Build PPanGGOLiN input list and run pangenome analysis
# Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
# Author: Bipul Bhattarai, University of South Dakota
# =============================================================================
set -euo pipefail

export PATH="/Users/bipul/miniconda3/bin:$PATH"
conda activate pangenome 2>/dev/null || true

PROJECT="$HOME/cyano_nif_pangenome"
FASTA_DIR="$PROJECT/data/genomes/fasta_final"
META="$PROJECT/data/metadata"
PAN_OUT="$PROJECT/pangenome"
CPU=${CPU:-4}

echo "========================================"
echo "Step 4: PPanGGOLiN Pangenome Analysis"
echo "========================================"

# Check ppanggolin is available
ppanggolin --version

echo ""
echo "[1/3] Building genome input list..."
python3 - << 'EOF'
import pathlib

FASTA_DIR = pathlib.Path.home() / "cyano_nif_pangenome/data/genomes/fasta_final"
OUT       = pathlib.Path.home() / "cyano_nif_pangenome/data/metadata/ppanggolin_genomes.tsv"

lines = []
for fa in sorted(FASTA_DIR.glob("*.fna")):
    genome_id = fa.stem   # e.g. GCF_000009705.1
    lines.append(f"{genome_id}\t{fa.resolve()}")

with open(OUT, "w") as f:
    f.write("\n".join(lines) + "\n")

print(f"Written {len(lines)} genomes to {OUT}")
for l in lines[:3]:
    print(f"  {l}")
EOF

echo ""
echo "[2/3] Running PPanGGOLiN all workflow..."
echo "  CPUs: $CPU"
echo "  Output: $PAN_OUT"
echo "  (This takes 30-90 min for 80 genomes)"
echo ""

ppanggolin all \
    --fasta "$META/ppanggolin_genomes.tsv" \
    --output "$PAN_OUT" \
    --cpu $CPU \
    --verbose 1

echo ""
echo "[3/3] Verifying output..."
ls -lh "$PAN_OUT/"

# Check pangenome.h5 exists
if [ -f "$PAN_OUT/pangenome.h5" ]; then
    echo ""
    echo "✅ PPanGGOLiN complete!"
    echo "   pangenome.h5: $(ls -lh $PAN_OUT/pangenome.h5 | awk '{print $5}')"
else
    echo "ERROR: pangenome.h5 not found" && exit 1
fi

# Quick summary
echo ""
echo "=== Partition file sizes ==="
for f in "$PAN_OUT/partitions/"*.txt; do
    echo "  $(basename $f): $(wc -l < $f | tr -d ' ') families"
done
