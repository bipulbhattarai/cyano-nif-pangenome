#!/usr/bin/env python3
"""
Script 06: Map nif genes from NCBI GFF3 to PPanGGOLiN partition assignments
Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
Author: Bipul Bhattarai, University of South Dakota

Key output: nif_genes_partition_mapping.tsv
Central finding: All 6 core nif genes (nifH/D/K/E/N/B) have exactly
one persistent gene family each.
"""

import pathlib, re
from collections import defaultdict, Counter

PAN      = pathlib.Path.home() / "cyano_nif_pangenome/pangenome"
NCBI_GFF = pathlib.Path.home() / "cyano_nif_pangenome/data/genomes/ncbi_gff_flat"
OUT      = pathlib.Path.home() / "cyano_nif_pangenome/nif_search"
OUT.mkdir(exist_ok=True)

# ── Nif gene patterns ─────────────────────────────────────────────────────────
NIF_GENES = {
    "nifH","nifD","nifK","nifE","nifN","nifB",
    "nifU","nifS","nifV","nifW","nifX","nifZ","nifQ",
    "vnfH","vnfD","vnfK","vnfG","anfH","anfD","anfK",
    "nifA","nifL",
}

nif_product_patterns = {
    "nifH": re.compile(r'nitrogenase iron protein|nitrogenase reductase|dinitrogenase reductase|nifH', re.I),
    "nifD": re.compile(r'nitrogenase.*alpha|dinitrogenase.*alpha|nitrogenase molybdenum.iron.*alpha|nifD', re.I),
    "nifK": re.compile(r'nitrogenase.*beta|dinitrogenase.*beta|nitrogenase molybdenum.iron.*beta|nifK', re.I),
    "nifE": re.compile(r'nitrogenase.*NifE|FeMo.cofactor.*biosyn.*E|nifE', re.I),
    "nifN": re.compile(r'nitrogenase.*NifN|FeMo.cofactor.*biosyn.*N|iron.molybdenum cofactor biosynthesis.*NifN|nifN', re.I),
    "nifB": re.compile(r'nitrogenase.*NifB|FeMo.cofactor.*nifB|nifB.*radical SAM|nifB', re.I),
    "nifU": re.compile(r'\bnifU\b|nitrogen fixation protein NifU', re.I),
    "nifS": re.compile(r'\bnifS\b|nitrogen fixation protein NifS', re.I),
    "nifV": re.compile(r'\bnifV\b|homocitrate synthase NifV', re.I),
    "nifW": re.compile(r'\bnifW\b|nitrogenase.stabiliz|NifW', re.I),
    "nifX": re.compile(r'\bnifX\b|NifX', re.I),
    "general": re.compile(r'nitrogenase|nitrogen.fix', re.I),
}

# ── A: Index PPanGGOLiN GFFs by coordinate ───────────────────────────────────
print("A: Indexing PPanGGOLiN GFFs by coordinate...")
coord_index = defaultdict(dict)

for gff in sorted((PAN / "gff").glob("*.gff")):
    genome_id = gff.stem
    with open(gff) as f:
        for line in f:
            if line.startswith("#") or "\t" not in line:
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            start  = fields[3]
            end    = fields[4]
            strand = fields[6]
            attrs  = {a.split("=")[0]: a.split("=",1)[1]
                      for a in fields[8].split(";") if "=" in a}
            gene_id   = attrs.get("ID","")
            family    = attrs.get("family","")
            partition = attrs.get("partition","")
            if gene_id:
                coord_index[genome_id][(start, end, strand)] = (gene_id, family, partition)

total = sum(len(v) for v in coord_index.values())
print(f"  Indexed {total:,} CDS entries across {len(coord_index)} genomes")

# ── B: Search NCBI GFFs for nif genes ────────────────────────────────────────
print("\nB: Searching NCBI GFF3 files for nif annotations...")
ncbi_files = sorted(NCBI_GFF.glob("*.gff"))
print(f"  NCBI GFF files: {len(ncbi_files)}")

nif_results = []
unmatched   = []
method_counter = Counter()

for ncbi_gff in ncbi_files:
    genome_acc = ncbi_gff.stem

    with open(ncbi_gff) as f:
        for line in f:
            if line.startswith("#") or "\t" not in line:
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue

            start  = fields[3]
            end    = fields[4]
            strand = fields[6]
            attrs  = {a.split("=")[0]: a.split("=",1)[1]
                      for a in fields[8].split(";") if "=" in a}

            product   = attrs.get("product","")
            locus_tag = attrs.get("locus_tag","")
            gene_attr = attrs.get("gene","").strip()

            # Method 1: direct gene= attribute
            matched_nif = None
            method = ""
            if gene_attr.lower() in {g.lower() for g in NIF_GENES}:
                for ng in NIF_GENES:
                    if ng.lower() == gene_attr.lower():
                        matched_nif = ng
                        break
                method = "gene_attr"

            # Method 2: product pattern
            if not matched_nif and product:
                for nif_name, pat in nif_product_patterns.items():
                    if pat.search(product):
                        matched_nif = nif_name
                        method = "product_pattern"
                        break

            if not matched_nif:
                continue

            method_counter[method] += 1

            # Match to PPanGGOLiN by coordinate
            ppan_entry = coord_index.get(genome_acc, {}).get((start, end, strand))

            if ppan_entry:
                gene_id, family, partition = ppan_entry
                nif_results.append({
                    "genome_id" : genome_acc,
                    "locus_tag" : locus_tag,
                    "product"   : product,
                    "nif_gene"  : matched_nif,
                    "gene_id"   : gene_id,
                    "family"    : family,
                    "partition" : partition,
                    "method"    : method,
                })
            else:
                unmatched.append((genome_acc, start, end, strand, product, matched_nif))

print(f"\n  Nif annotations found       : {len(nif_results) + len(unmatched)}")
print(f"  Matched to PPanGGOLiN       : {len(nif_results)}")
print(f"  Unmatched                   : {len(unmatched)}")
print(f"  Match methods               : {dict(method_counter)}")

# ── C: KEY RESULT TABLE ───────────────────────────────────────────────────────
print("\n" + "="*72)
print("NIF GENE → PANGENOME PARTITION  *** KEY RESULT ***")
print("="*72)

families_per = defaultdict(lambda: defaultdict(set))
genomes_per  = defaultdict(lambda: defaultdict(set))
for r in nif_results:
    families_per[r["nif_gene"]][r["partition"]].add(r["family"])
    genomes_per[r["nif_gene"]][r["partition"]].add(r["genome_id"])

CORE    = ["nifH","nifD","nifK","nifE","nifN","nifB"]
ALL_NIF = CORE + ["nifU","nifS","nifV","nifW","nifX","nifZ","vnfH","vnfD","vnfK","general"]

interp = {
    "nifH"   : "Fe protein — universal N2-fixation marker",
    "nifD"   : "MoFe protein alpha subunit",
    "nifK"   : "MoFe protein beta subunit",
    "nifE"   : "FeMo-cofactor biosynthesis scaffold",
    "nifN"   : "FeMo-cofactor biosynthesis scaffold",
    "nifB"   : "FeMo-cofactor radical SAM enzyme",
    "nifU"   : "Fe-S cluster assembly scaffold",
    "nifS"   : "Cysteine desulfurase",
    "nifV"   : "Homocitrate synthase",
    "nifW"   : "Nitrogenase stabilizing/protective",
    "nifX"   : "NifX chaperone",
    "vnfH"   : "Vanadium nitrogenase Fe protein",
    "vnfD"   : "Vanadium nitrogenase alpha",
    "vnfK"   : "Vanadium nitrogenase beta",
    "general": "Other nitrogenase-related",
}

print(f"\n{'Gene':<10} {'Persist':>8} {'Shell':>8} {'Cloud':>8} {'Genomes':>8}  Biological role")
print("-"*78)
for ng in ALL_NIF:
    hits = [r for r in nif_results if r["nif_gene"] == ng]
    if not hits:
        continue
    p = len(families_per[ng].get("persistent",set()))
    s = len(families_per[ng].get("shell",set()))
    c = len(families_per[ng].get("cloud",set()))
    g = len(set(r["genome_id"] for r in hits))
    print(f"{ng:<10} {p:>8} {s:>8} {c:>8} {g:>8}  {interp.get(ng,'')}")

# ── D: Per-genome presence ────────────────────────────────────────────────────
print("\nCORE NIF GENE PRESENCE:")
print("-"*50)
for ng in CORE:
    hits    = [r for r in nif_results if r["nif_gene"] == ng]
    genomes = set(r["genome_id"] for r in hits)
    pct     = len(genomes)/80*100
    p = len(families_per[ng].get("persistent",set()))
    s = len(families_per[ng].get("shell",set()))
    c = len(families_per[ng].get("cloud",set()))
    print(f"  {ng}: {len(genomes)}/80 ({pct:.0f}%) — "
          f"persistent:{p} shell:{s} cloud:{c}")

# ── E: Save ───────────────────────────────────────────────────────────────────
out_tsv = OUT / "nif_genes_partition_mapping.tsv"
with open(out_tsv, "w") as f:
    f.write("genome_id\tlocus_tag\tproduct\tnif_gene\tgene_id\tfamily\tpartition\tmethod\n")
    for r in nif_results:
        f.write(f"{r['genome_id']}\t{r['locus_tag']}\t{r['product']}\t"
                f"{r['nif_gene']}\t{r['gene_id']}\t{r['family']}\t"
                f"{r['partition']}\t{r['method']}\n")

print(f"\n✅ Saved: {out_tsv}  ({len(nif_results)} entries)")
