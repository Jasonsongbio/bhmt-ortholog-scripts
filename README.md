# BHMT Ortholog Identification and Phylogenetic Analysis

Custom scripts for genome-wide identification of BHMT (betaine-homocysteine S-methyltransferase) orthologs across arthropods, and construction of species phylogenetic trees with BHMT presence/absence annotation.

## Pipeline Overview

```
01_download_genomes/    → Batch download genome assemblies from NCBI
02_identify_bhmt/      → TBLASTN + miniprot ortholog identification
03_phylogeny/          → Species tree construction and visualization
```

### 01_download_genomes

- **get_ftp_links.py** — Resolve GCA/GCF accessions to NCBI FTP download URLs via E-utilities API
- **auto_download_genome_from_NCBI.sh** — Automated batch download using aria2c (multi-threaded)
- **auto_wget_genome_from_NCBI.sh** — Alternative download script using wget (single-threaded, more stable)

### 02_identify_bhmt

- **identify_bhmt.py** — Main pipeline: for each genome, build BLAST database → TBLASTN (E-value ≤ 1e-5) → parse hits → run miniprot to assess gene structure integrity
- **batch_identify_supplement.py** — Extended pipeline for supplementary species (download + identify in one pass)

### 03_phylogeny

- **01_compile_species_table.py** — Compile species metadata and BHMT status into master table
- **02_build_species_tree.py** — Construct Newick species tree with divergence times (Misof et al. 2014 topology)
- **query_timetree.py** — Query TimeTree database for divergence time estimates
- **03_plot_tree.py** — Plot cladogram with bilingual labels (Latin + Chinese)
- **04_plot_proportional_tree.py** — Plot phylogram with branch lengths proportional to divergence times
- **05_simplified_tree.py** — Generate simplified trees (F1–F4) with one representative species per order

## Dependencies

- BLAST+ (makeblastdb, tblastn)
- [miniprot](https://github.com/lh3/miniprot)
- Python ≥ 3.10
- Biopython
- Matplotlib
- pandas

## Citation

If you use these scripts, please cite:

> Zhang T, Yuan D, Xie J, Lei Y, Li J, Fang G, Tian L, Liu J, Cui Y, Zhang M, Xiao Y, Xu Y, Zhang J, Zhu M, Zhan S\*, Li S\* (2019). Evolution of the Cholesterol Biosynthesis Pathway in Animals. *Molecular Biology and Evolution*, 36(11):2498–2514. doi:10.1093/molbev/msz167

## License

MIT
