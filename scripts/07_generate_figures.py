#!/usr/bin/env python3
"""
Script 07: Generate all publication figures
Paper: Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria
Author: Bipul Bhattarai, University of South Dakota

Figures generated:
  Fig1 - Pangenome overview (persistent/shell/cloud bar chart)
  Fig2 - Nif gene families by partition (stacked bar)
  Fig3 - Nif gene presence heatmap across 80 genomes
  Fig4 - Per-gene partition composition (pie charts)
  Fig5 - Nif gene prevalence (horizontal bar)
"""

import pathlib
from collections import defaultdict, Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.colors
import numpy as np

OUT  = pathlib.Path.home() / "cyano_nif_pangenome/nif_search"
FIGS = pathlib.Path.home() / "cyano_nif_pangenome/figures"
META = pathlib.Path.home() / "cyano_nif_pangenome/data/metadata"
FIGS.mkdir(exist_ok=True)

# ── Load data ─────────────────────────────────────────────────────────────────
results = []
with open(OUT / "nif_genes_partition_mapping.tsv") as f:
    header = f.readline().strip().split("\t")
    for line in f:
        vals = line.strip().split("\t")
        results.append(dict(zip(header, vals)))

print(f"Loaded {len(results)} nif gene entries")

families_per = defaultdict(lambda: defaultdict(set))
genomes_per  = defaultdict(lambda: defaultdict(set))
for r in results:
    families_per[r["nif_gene"]][r["partition"]].add(r["family"])
    genomes_per[r["nif_gene"]][r["partition"]].add(r["genome_id"])

# Load genus map
genus_map = {}
with open(META / "selected_genomes.tsv") as f:
    hdr = f.readline().strip().split("\t")
    for line in f:
        vals = line.strip().split("\t")
        d = dict(zip(hdr, vals))
        genus_map[d["accession"]] = d["genus"]

CORE    = ["nifH","nifD","nifK","nifE","nifN","nifB"]
ALL_NIF = CORE + ["nifU","nifS","nifV","nifW","nifX"]
COLORS  = {"persistent":"#2166ac","shell":"#f4a582","cloud":"#d1e5f0"}

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 1: Pangenome overview
# ══════════════════════════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(7, 5))
pan_data   = {"Persistent\n(core)":1870,"Shell\n(intermediate)":3189,"Cloud\n(rare/unique)":107389}
bar_colors = ["#2166ac","#f4a582","#d1e5f0"]
bars = ax.bar(pan_data.keys(), pan_data.values(), color=bar_colors,
              edgecolor="black", linewidth=0.8, width=0.5)
for bar, val in zip(bars, pan_data.values()):
    ax.text(bar.get_x()+bar.get_width()/2, bar.get_height()*1.15,
            f"{val:,}", ha='center', fontsize=11, fontweight='bold')
ax.set_yscale('log')
ax.set_ylabel("Number of gene families (log scale)", fontsize=12)
ax.set_title("Nostocales Pangenome Partitioning\n(80 genomes, PPanGGOLiN)",
             fontsize=13, fontweight='bold')
ax.text(0.02, 0.97, "Total families: 112,448 | Genomes: 80",
        transform=ax.transAxes, ha='left', va='top', fontsize=9,
        bbox=dict(boxstyle='round', facecolor='white', edgecolor='gray', alpha=0.8))
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(FIGS/"Fig1_pangenome_overview.png", dpi=300, bbox_inches='tight')
plt.close()
print("✅ Fig1: Pangenome overview")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 2: Nif partition stacked bar
# ══════════════════════════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(10, 5))
genes    = [g for g in ALL_NIF if any(r["nif_gene"]==g for r in results)]
x        = np.arange(len(genes))
parts    = ["persistent","shell","cloud"]
p_cols   = ["#2166ac","#f4a582","#d1e5f0"]
bottom   = np.zeros(len(genes))

for part, col in zip(parts, p_cols):
    vals = [len(families_per[g].get(part,set())) for g in genes]
    ax.bar(x, vals, bottom=bottom, color=col, label=part.capitalize(),
           edgecolor='black', linewidth=0.5)
    bottom += np.array(vals)

ax.set_xticks(x)
ax.set_xticklabels([f"${g}$" for g in genes], fontsize=11, style='italic')
ax.set_ylabel("Number of gene families", fontsize=12)
ax.set_title("Nif Gene Families by Pangenome Partition\n(Nostocales, n=80 genomes)",
             fontsize=13, fontweight='bold')
ax.legend(title="Partition", fontsize=10)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
for i, g in enumerate(genes):
    if g in CORE:
        ax.get_xticklabels()[i].set_color('#2166ac')
        ax.get_xticklabels()[i].set_fontweight('bold')
plt.tight_layout()
plt.savefig(FIGS/"Fig2_nif_partition_stacked.png", dpi=300, bbox_inches='tight')
plt.close()
print("✅ Fig2: Nif partition stacked bar")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 3: Presence heatmap
# ══════════════════════════════════════════════════════════════════════════════
all_genomes = sorted(set(r["genome_id"] for r in results))
part_map    = {"persistent":2,"shell":1,"cloud":0}

presence = np.full((len(CORE), len(all_genomes)), np.nan)
for i, ng in enumerate(CORE):
    for j, gid in enumerate(all_genomes):
        hits = [r for r in results if r["nif_gene"]==ng and r["genome_id"]==gid]
        if hits:
            pc  = Counter(r["partition"] for r in hits)
            dom = pc.most_common(1)[0][0]
            presence[i,j] = part_map.get(dom, 0)

fig, ax = plt.subplots(figsize=(16, 4))
cmap   = matplotlib.colors.ListedColormap(['#8B0000','#f7e089','#2166ac'])
bounds = [-0.5, 0.5, 1.5, 2.5]
norm   = matplotlib.colors.BoundaryNorm(bounds, cmap.N)
masked = np.ma.masked_where(np.isnan(presence), presence)
ax.imshow(masked, aspect='auto', cmap=cmap, norm=norm, interpolation='none')

xlabels = [f"{genus_map.get(g,'?')}\n{g[4:13]}" for g in all_genomes]
ax.set_xticks(range(len(all_genomes)))
ax.set_xticklabels(xlabels, rotation=90, fontsize=6.5)
ax.set_yticks(range(len(CORE)))
ax.set_yticklabels([f"$\\it{{{g}}}$" for g in CORE], fontsize=12)
ax.set_xlabel("Genome (genus + accession)", fontsize=11)
ax.set_title("Core Nif Gene Distribution Across 80 Nostocales Genomes",
             fontsize=13, fontweight='bold')

for i, ng in enumerate(CORE):
    pct = np.sum(~np.isnan(presence[i,:]))/len(all_genomes)*100
    ax.text(len(all_genomes)+0.3, i, f"{pct:.0f}%", va='center', fontsize=9)
ax.text(len(all_genomes)+0.3, -0.7, "Prev.", fontsize=8)

patches = [
    mpatches.Patch(color='#2166ac', label='Persistent'),
    mpatches.Patch(color='#f7e089', label='Shell'),
    mpatches.Patch(color='#8B0000', label='Cloud'),
    mpatches.Patch(color='white', label='Absent', ec='gray'),
]
ax.legend(handles=patches, loc='lower left', bbox_to_anchor=(0,-0.55), ncol=4, fontsize=9)
plt.tight_layout()
plt.savefig(FIGS/"Fig3_nif_presence_heatmap.png", dpi=300, bbox_inches='tight')
plt.close()
print("✅ Fig3: Presence heatmap")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 4: Donut/pie charts per core gene
# ══════════════════════════════════════════════════════════════════════════════
fig, axes = plt.subplots(2, 3, figsize=(12, 7))
axes = axes.flatten()

for idx, ng in enumerate(CORE):
    ax = axes[idx]
    p = len(families_per[ng].get("persistent",set()))
    s = len(families_per[ng].get("shell",set()))
    c = len(families_per[ng].get("cloud",set()))
    total = p + s + c
    if total == 0:
        ax.text(0.5, 0.5, "Not found", ha='center', va='center')
        continue
    nonzero = [(sz, lb, co) for sz, lb, co in
               zip([p,s,c], [f"Persistent\n({p})",f"Shell\n({s})",f"Cloud\n({c})"],
                   ["#2166ac","#f4a582","#d1e5f0"]) if sz > 0]
    sz, lb, co = zip(*nonzero)
    ax.pie(sz, labels=lb, colors=co, autopct='%1.0f%%', startangle=90,
           wedgeprops=dict(edgecolor='black', linewidth=0.5),
           textprops=dict(fontsize=8))
    g = len(set(r["genome_id"] for r in results if r["nif_gene"]==ng))
    ax.set_title(f"$\\it{{{ng}}}$\n({g}/80 genomes)", fontsize=11, fontweight='bold')

fig.suptitle("Core Nif Gene Family Partition Distribution\n(Nostocales Pangenome, n=80)",
             fontsize=13, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig(FIGS/"Fig4_nif_donut_charts.png", dpi=300, bbox_inches='tight')
plt.close()
print("✅ Fig4: Pie charts")

# ══════════════════════════════════════════════════════════════════════════════
# FIGURE 5: Prevalence bar chart
# ══════════════════════════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(10, 6))
gene_list  = [g for g in ALL_NIF if any(r["nif_gene"]==g for r in results)]
prevalence = [len(set(r["genome_id"] for r in results if r["nif_gene"]==g))/80*100
              for g in gene_list]

def bar_color(ng):
    p = len(families_per[ng].get("persistent",set()))
    s = len(families_per[ng].get("shell",set()))
    c = len(families_per[ng].get("cloud",set()))
    if p > 0 and s == 0 and c == 0: return "#2166ac"
    if p > 0 and (s > 0 or c > 0):  return "#4393c3"
    if s > 0:                        return "#f4a582"
    return "#d1e5f0"

bar_colors = [bar_color(g) for g in gene_list]
bars = ax.barh(gene_list[::-1], prevalence[::-1],
               color=bar_colors[::-1], edgecolor='black', linewidth=0.6)

ax.axvline(x=80,  color='red',     linestyle='--', linewidth=1.2, alpha=0.7)
ax.axvline(x=95,  color='darkred', linestyle=':',  linewidth=1.2, alpha=0.7)
ax.set_xlabel("Prevalence (% of 80 genomes)", fontsize=12)
ax.set_title("Nif Gene Prevalence Across 80 Nostocales Genomes",
             fontsize=13, fontweight='bold')
ax.set_xlim(0, 115)

for bar, val in zip(bars, prevalence[::-1]):
    ax.text(val + 0.8, bar.get_y()+bar.get_height()/2,
            f"{val:.0f}%", va='center', fontsize=10)

legend_patches = [
    mpatches.Patch(color="#2166ac", label='Persistent only'),
    mpatches.Patch(color="#4393c3", label='Persistent + cloud variants'),
    mpatches.Patch(color="#f4a582", label='Shell dominant'),
    plt.Line2D([0],[0], color='red',     linestyle='--', label='80% threshold'),
    plt.Line2D([0],[0], color='darkred', linestyle=':',  label='95% threshold'),
]
ax.legend(handles=legend_patches, fontsize=9,
          loc='upper center', bbox_to_anchor=(0.5,-0.12), ncol=3, frameon=True)
ax.spines['top'].set_visible(False)
ax.spines['right'].set_visible(False)
plt.tight_layout()
plt.savefig(FIGS/"Fig5_nif_prevalence.png", dpi=300, bbox_inches='tight')
plt.close()
print("✅ Fig5: Prevalence bar chart")

print(f"\n✅ All figures saved to: {FIGS}")
for f in sorted(FIGS.glob("*.png")):
    print(f"  {f.name}  ({f.stat().st_size//1024} KB)")
