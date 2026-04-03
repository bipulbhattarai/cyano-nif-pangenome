# Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria

[![Python 3.10+](https://img.shields.io/badge/Python-3.10+-green)](https://python.org)
[![PPanGGOLiN](https://img.shields.io/badge/PPanGGOLiN-v2.2-blue)](https://github.com/labgem/PPanGGOLiN)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Paper:** "Pangenomic Partitioning of Nitrogen Fixation Genes in Cyanobacteria:
> Are *nifH*, *nifD*, and *nifK* Persistent, Shell, or Cloud?"
>
> Bipul Bhattarai, Dept. of Biomedical Engineering, University of South Dakota

---

## Overview

This repository provides the complete reproducible pipeline for:

1. Downloading 80 Nostocales RefSeq genomes from NCBI
2. FASTA quality control and header normalization
3. PPanGGOLiN partitioned pangenome analysis (persistent/shell/cloud)
4. Mapping nif genes to pangenome partitions via NCBI GFF3 annotations
5. Generating all 5 publication figures

**Central finding:** All 6 core nitrogen fixation genes (*nifH*, *nifD*, *nifK*,
*nifE*, *nifN*, *nifB*) occupy exactly **one persistent gene family** each in the
Nostocales pangenome — establishing them as evolutionarily stable core genes,
not shell or cloud.

---

## Key Results

| Gene | Persistent families | Shell families | Cloud families | Genomes (%) |
|------|--------------------:|---------------:|---------------:|------------:|
| *nifH* | **1** | 0 | 2 | 65/80 (81%) |
| *nifD* | **1** | 0 | 1 | 63/80 (79%) |
| *nifK* | **1** | 0 | 2 | 78/80 (98%) |
| *nifE* | **1** | 1 | 8 | 74/80 (92%) |
| *nifN* | **1** | 1 | 7 | 75/80 (94%) |
| *nifB* | **1** | 0 | 3 | 76/80 (95%) |

**Pangenome summary:** 112,448 total gene families | 1,870 persistent (1.7%) |
3,189 shell (2.8%) | 107,389 cloud (95.5%) → **Open pangenome**

---

## Repository Structure

```
cyano-nif-pangenome/
├── scripts/
│   ├── 01_download_genomes.sh       # Download 80 Nostocales genomes
│   ├── 02_select_genomes.py         # Parse metadata & select best 80
│   ├── 03_qc_normalize.py           # FASTA QC & header normalization
│   ├── 04_run_ppanggolin.sh         # PPanGGOLiN pangenome analysis
│   ├── 05_download_gff.sh           # Download NCBI GFF3 annotations
│   ├── 06_nif_partition_mapping.py  # Map nif genes → partitions ★
│   └── 07_generate_figures.py       # Generate all 5 figures
├── paper/
│   └── main.tex                     # IEEE LaTeX manuscript
├── data/
│   └── metadata/
│       └── accessions.txt           # 80 genome accessions used
├── figures/                         # Publication figures (PNG, 300 dpi)
├── run_all.sh                       # One-command pipeline
├── environment.yml                  # Conda environment
└── README.md
```

---

## Quick Start

```bash
# 1. Clone
git clone https://github.com/YOUR_USERNAME/cyano-nif-pangenome.git
cd cyano-nif-pangenome

# 2. Create conda environment
conda env create -f environment.yml
conda activate pangenome

# 3. Run full pipeline
chmod +x run_all.sh scripts/*.sh
./run_all.sh
```

**Expected runtime:** ~2 hours (dominated by PPanGGOLiN clustering)  
**Disk space required:** ~15 GB

---

## Step-by-Step

If you prefer to run steps individually:

```bash
# Step 1-2: Download & select genomes
bash scripts/01_download_genomes.sh

# Step 3: QC & normalize
python3 scripts/03_qc_normalize.py

# Step 4: Run PPanGGOLiN (~90 min)
bash scripts/04_run_ppanggolin.sh

# Step 5: Get NCBI annotations
bash scripts/05_download_gff.sh

# Step 6: Map nif genes → partitions (KEY STEP)
python3 scripts/06_nif_partition_mapping.py

# Step 7: Generate figures
python3 scripts/07_generate_figures.py
```

---

## Dataset

| Parameter | Value |
|-----------|-------|
| Taxon | Nostocales (NCBI Taxonomy ID 40501) |
| Source | NCBI RefSeq |
| Total available | 653 assemblies |
| After QC filter | 569 assemblies |
| Used in study | **80 genomes** |
| Assembly levels | Complete (50), Scaffold (26), Chromosome (4) |
| Genome size range | 4.7 – 10.2 Mb |
| CheckM completeness | 84.8 – 99.7% |
| Genera represented | 11 |

**Primary genera:** *Nostoc* (34), *Dolichospermum* (9), *Nodularia* (9),
*Anabaena* (9), *Trichormus* (6), *Fischerella* (4), *Chlorogloeopsis* (3),
*Tolypothrix* (2), *Calothrix* (2), *Rivularia* (1), *Cylindrospermum* (1)

The 80 accessions used are listed in `data/metadata/accessions.txt`.

---

## Dependencies

All tools are installed via the provided `environment.yml`:

| Tool | Version | Purpose |
|------|---------|---------|
| PPanGGOLiN | 2.2 | Partitioned pangenome analysis |
| ncbi-datasets-cli | 18.22 | Genome download |
| Python | 3.10+ | Analysis scripts |
| matplotlib | 3.7+ | Figure generation |
| numpy | 1.24+ | Numerical arrays |

---

## Citation

If you use this pipeline, please cite:

```bibtex
@article{bhattarai2025nif,
  author  = {Bhattarai, Bipul},
  title   = {Pangenomic Partitioning of Nitrogen Fixation Genes in
             Cyanobacteria: Are nifH, nifD, and nifK Persistent, Shell, or Cloud?},
  journal = {[Target Journal]},
  year    = {2025}
}
```

Also cite PPanGGOLiN:
```bibtex
@article{gautreau2020ppanggolin,
  author  = {Gautreau, Guillaume and others},
  title   = {PPanGGOLiN: Depicting microbial diversity via a partitioned pangenome graph},
  journal = {PLOS Computational Biology},
  volume  = {16},
  number  = {3},
  pages   = {e1007732},
  year    = {2020}
}
```

---

## Related Papers

- **Paper 1 (IEEE BIBM 2025, published):** Digital Twin Forecasting of QS Biofilm
  Microorganisms — DOI: [10.1109/BIBM66473.2025.11356769](https://doi.org/10.1109/BIBM66473.2025.11356769)
- **Paper 2 (in submission):** Community-level QS Digital Twin with LSTM
- **Paper 3 (this work):** Nostocales nif gene pangenomics

---

## License

MIT — see [LICENSE](LICENSE) for details.
