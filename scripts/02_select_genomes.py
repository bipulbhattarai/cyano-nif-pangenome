#!/usr/bin/env python3
"""
Script 02: Parse NCBI metadata and select best 80 Nostocales genomes
Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
Author: Bipul Bhattarai, University of South Dakota
"""

import json, pathlib
from collections import Counter

META     = pathlib.Path.home() / "cyano_nif_pangenome/data/metadata"
N_TARGET = 80

# Target N2-fixing heterocystous genera
TARGET_GENERA = [
    "Nostoc", "Anabaena", "Calothrix", "Fischerella",
    "Nodularia", "Cylindrospermum", "Tolypothrix",
    "Scytonema", "Trichormus", "Dolichospermum",
    "Aphanizomenon", "Rivularia", "Chlorogloeopsis",
    "Cylindrospermopsis", "Sphaerospermopsis",
]

def load_jsonl(path):
    recs = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                try: recs.append(json.loads(line))
                except: pass
    return recs

def parse_rec(r):
    asm_info  = r.get("assembly_info", {}) or {}
    asm_stats = r.get("assembly_stats", {}) or {}
    org       = r.get("organism", {}) or {}
    infra     = (org.get("infraspecific_names") or {})
    checkm    = r.get("checkm_info", {}) or {}

    acc  = r.get("accession", "")
    name = org.get("organism_name", "")
    return {
        "accession"      : acc,
        "organism_name"  : name,
        "genus"          : name.split()[0] if name else "",
        "strain"         : infra.get("strain", ""),
        "assembly_level" : asm_info.get("assembly_level", ""),
        "source"         : r.get("source_database", ""),
        "genome_size_bp" : int(asm_stats.get("total_sequence_length") or 0),
        "n_contigs"      : int(asm_stats.get("number_of_contigs") or 0),
        "completeness"   : float(checkm.get("completeness") or 0),
        "contamination"  : float(checkm.get("contamination") or 999),
    }

# Load records
recs = load_jsonl(META / "nostocales_refseq_all.jl")
print(f"Total Nostocales records loaded: {len(recs)}")

rows = [parse_rec(r) for r in recs]
rows = [r for r in rows if r["accession"]]

print(f"\nAll genera found (top 25):")
for g, n in Counter(r["genus"] for r in rows).most_common(25):
    print(f"  {g:<30} {n}")

# QC filter
filtered = [r for r in rows if
            r["completeness"] > 80 and
            r["contamination"] < 5 and
            r["genome_size_bp"] > 3_000_000]
print(f"\nAfter QC filter: {len(filtered)}")

# Priority scoring
lvl = {"Complete Genome":0, "Chromosome":1, "Scaffold":2, "Contig":3}
for r in filtered:
    r["score"] = lvl.get(r["assembly_level"], 4)
filtered.sort(key=lambda x: (x["score"], -x["completeness"], x["contamination"]))

# Select top 80 prioritising target genera
selected, seen = [], set()
for r in filtered:
    if r["genus"] in TARGET_GENERA and r["accession"] not in seen:
        selected.append(r)
        seen.add(r["accession"])
        if len(selected) >= N_TARGET: break

for r in filtered:
    if r["accession"] not in seen and len(selected) < N_TARGET:
        selected.append(r)
        seen.add(r["accession"])

print(f"\n✅ Selected: {len(selected)} genomes")
print("\nGenus breakdown:")
for g, n in Counter(r["genus"] for r in selected).most_common():
    print(f"  {g:<30} {n}")
print("\nAssembly level breakdown:")
for l, n in Counter(r["assembly_level"] for r in selected).most_common():
    print(f"  {l:<25} {n}")
sizes = [r["genome_size_bp"] for r in selected if r["genome_size_bp"] > 0]
if sizes:
    print(f"\nGenome size: {min(sizes)/1e6:.1f} – {max(sizes)/1e6:.1f} Mb")

# Save
with open(META / "accessions.txt", "w") as f:
    f.write("\n".join(r["accession"] for r in selected) + "\n")

with open(META / "selected_genomes.tsv", "w") as f:
    f.write("accession\torganism_name\tgenus\tassembly_level\t"
            "genome_size_bp\tcompleteness\tcontamination\tn_contigs\n")
    for r in selected:
        f.write(f"{r['accession']}\t{r['organism_name']}\t{r['genus']}\t"
                f"{r['assembly_level']}\t{r['genome_size_bp']}\t"
                f"{r['completeness']}\t{r['contamination']}\t{r['n_contigs']}\n")

print(f"\nSaved: {META}/accessions.txt")
print(f"Saved: {META}/selected_genomes.tsv")
