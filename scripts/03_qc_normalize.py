#!/usr/bin/env python3
"""
Script 03: FASTA QC, header normalization, and short contig filtering
Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
Author: Bipul Bhattarai, University of South Dakota
"""

import pathlib, re

FASTA_DIR = pathlib.Path.home() / "cyano_nif_pangenome/data/genomes/fasta"
CLEAN_DIR = pathlib.Path.home() / "cyano_nif_pangenome/data/genomes/fasta_clean"
FINAL_DIR = pathlib.Path.home() / "cyano_nif_pangenome/data/genomes/fasta_final"
MIN_LEN   = 500

CLEAN_DIR.mkdir(exist_ok=True)
FINAL_DIR.mkdir(exist_ok=True)

# ── Step 1: Check short contigs ───────────────────────────────────────────────
print("Step 1: Checking for short contigs (<500 bp)...")
short_report = []

for fa in sorted(FASTA_DIR.glob("*.fna")):
    short = total = 0
    with open(fa) as f:
        seq_len = 0
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq_len > 0 and seq_len < MIN_LEN:
                    short += 1
                total += 1
                seq_len = 0
            else:
                seq_len += len(line)
        if seq_len > 0 and seq_len < MIN_LEN:
            short += 1
    if short > 0:
        short_report.append((fa.name, short, total))

if short_report:
    print(f"  Genomes with short contigs:")
    for name, s, t in short_report:
        print(f"    {name}: {s}/{t} contigs <{MIN_LEN}bp")
else:
    print("  No short contigs found")

# ── Step 2: Normalize headers ─────────────────────────────────────────────────
print("\nStep 2: Normalizing FASTA headers...")
problems = []

for fa in sorted(FASTA_DIR.glob("*.fna")):
    parts     = fa.name.split("_")
    short_id  = f"{parts[0]}_{parts[1]}"
    out_fa    = CLEAN_DIR / f"{short_id}.fna"
    seen_ids  = set()
    new_lines = []
    contig_num = 0

    with open(fa) as f:
        for line in f:
            if line.startswith(">"):
                contig_num += 1
                new_header = f">{short_id}_c{contig_num}"
                if new_header in seen_ids:
                    problems.append(f"DUPLICATE: {new_header} in {fa.name}")
                seen_ids.add(new_header)
                new_lines.append(new_header + "\n")
            else:
                new_lines.append(line)

    with open(out_fa, "w") as f:
        f.writelines(new_lines)

print(f"  Cleaned {len(list(CLEAN_DIR.glob('*.fna')))} genomes → {CLEAN_DIR}")
if problems:
    print(f"  Issues: {problems}")
else:
    print("  All headers normalized — no duplicates")

# ── Step 3: Filter short contigs ─────────────────────────────────────────────
print(f"\nStep 3: Filtering contigs <{MIN_LEN}bp...")
stats = []

for fa in sorted(CLEAN_DIR.glob("*.fna")):
    records, kept, removed = [], 0, 0
    with open(fa) as f:
        header = ""
        seq_lines = []
        for line in f:
            if line.startswith(">"):
                if header:
                    seq = "".join(seq_lines)
                    if len(seq) >= MIN_LEN:
                        records.append((header, seq))
                        kept += 1
                    else:
                        removed += 1
                header = line.strip()
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if header:
            seq = "".join(seq_lines)
            if len(seq) >= MIN_LEN:
                records.append((header, seq))
                kept += 1
            else:
                removed += 1

    out = FINAL_DIR / fa.name
    with open(out, "w") as f:
        for h, s in records:
            f.write(h + "\n")
            for i in range(0, len(s), 60):
                f.write(s[i:i+60] + "\n")

    stats.append((fa.name, kept, removed))
    if removed > 0:
        print(f"  {fa.name}: kept={kept}, removed={removed}")

total_removed = sum(s[2] for s in stats)
print(f"\n  Total contigs removed: {total_removed}")
print(f"  Final genomes: {len(list(FINAL_DIR.glob('*.fna')))}")

# ── Step 4: Size check ────────────────────────────────────────────────────────
print("\nStep 4: Final genome size check...")
too_small = []
for fa in sorted(FINAL_DIR.glob("*.fna")):
    total_bp = sum(len(l.strip()) for l in open(fa) if not l.startswith(">"))
    if total_bp < 3_000_000:
        too_small.append((fa.name, total_bp/1e6))

if too_small:
    print(f"  WARNING: Genomes under 3Mb:")
    for name, size in too_small:
        print(f"    {name}: {size:.1f} Mb")
else:
    print(f"  All {len(list(FINAL_DIR.glob('*.fna')))} genomes >3Mb ✅")

print("\n✅ Step 3 complete — genomes ready for PPanGGOLiN")
