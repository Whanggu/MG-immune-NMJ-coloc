# MG immune–NMJ colocalization

Code for **"Cell-Type Mapping of Myasthenia Gravis Risk Loci Across Immune Cells and the Neuromuscular Junction"** (Jong Seok Bae, Kangdong Sacred Heart Hospital, Hallym University).

Fourteen non-HLA myasthenia gravis (MG) GWAS loci are colocalized (coloc ABF), tested by SMR, and fine-mapped with SuSiE-coloc against cis-eQTL from 23 datasets: GTEx v8 skeletal muscle, tibial nerve and whole blood; OneK1K single-cell PBMC (12 cell types); and Schmiedel 2018 sorted immune cells (8 cell types). The analysis is repeated in an AChR-antibody-positive MG GWAS.

## Data (all public)

| Source | Accession |
|---|---|
| MG GWAS, Braun et al. 2024 (overall / EOMG / LOMG) | GWAS Catalog GCST90432156, GCST90432157, GCST90432158 |
| AChR+ MG GWAS, Chia et al. 2022 (replication) | GWAS Catalog GCST90093061 |
| GTEx v8 eQTL | eQTL Catalogue QTD000281, QTD000286, QTD000356 |
| OneK1K | eQTL Catalogue QTD000606–QTD000629 |
| Schmiedel 2018 (DICE) | eQTL Catalogue QTD000439–QTD000509 |
| LD reference | 1000 Genomes phase 3, GRCh38 biallelic SNV/INDEL release (EUR, n = 503) |

## Pipeline

```bash
pip install -r requirements.txt

# 1. Download GWAS, define windows, fetch eQTL windows by tabix range request, LD, slim files
python scripts/MG_fetch.py gwas windows eqtl ld slim        # writes data/ (data/windows_v2.json is included)

# 2. coloc ABF + SMR, discovery (24,303 tests)
MG_DATA=data python scripts/run_coloc.py --gwas MG EOMG LOMG --out results/MG_all_datasets_coloc_SMR.csv

# 3. Replication in AChR+ MG (8,129 tests)
MG_DATA=data python scripts/run_coloc.py --gwas MG_Chia2022 --min-eaf 0.01 --out results/MG_Chia2022_replication_coloc_SMR.csv

# 4. SuSiE-coloc: inputs (1000G EUR genotypes), then R (coloc >= 5.2.3, susieR)
MG_DATA=data MG_CACHE=.cache/mg python scripts/prep_susie.py
MG_CACHE=.cache/mg Rscript scripts/susie_mg.R
```

`scripts/mg_core.py` holds the shared functions (coloc ABF, SMR, harmonisation). Priors: p1 = p2 = 1e-4, p12 = 1e-5; prior effect SD 0.2 (GWAS), 0.15 (eQTL). PP.H4 > 0.8 = colocalization.

`scripts/figures/` contains the code used to draw Figures 1 and 2. It ran in an interactive session after the steps above and expects their result tables in memory; it is kept as a record of how the figures were made.

`data/gene_symbols.tsv` maps Ensembl gene IDs to symbols for the genes tested.

## License

MIT (code). Input data remain under the terms of their original providers.

## Revision (v1.1.0)

- `scripts/revision_analyses.py`: exact prior sensitivity (p12 = 1e-6 to 5e-5), window sensitivity (±250 kb, ±500 kb, ±1 Mb), per-dataset power, EOMG vs LOMG heterogeneity, CHRNA1 promoter LD and cross-GWAS consistency.
- `scripts/prep_susie.py MG_Chia2022` and `MG_SUSIE_TAG=_Chia2022 Rscript scripts/susie_mg.R`: SuSiE-coloc in the second GWAS; both runs also write credible-set diagnostics (size, lead, lead PIP, purity, convergence).
- `results_r1/`: tables behind eTables 7–12 of the revised manuscript.
