# CTS nerve vs connective-tissue colocalization

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25366205.svg)](https://doi.org/10.5281/zenodo.25366205)

Code and results for **"Carpal tunnel syndrome risk loci act through gene expression in connective tissue rather than sensory neurons: a two-cohort colocalization study"** (Jong Seok Bae, Kangdong Sacred Heart Hospital, Hallym University).

Sixty-six non-MHC carpal tunnel syndrome (CTS) GWAS loci from FinnGen release 12 are colocalized (coloc ABF) and tested by SMR against cis-eQTL from 13 eQTL Catalogue datasets (tibial nerve, iPSC-derived sensory neurons, two fibroblast panels, synovium, cartilage, skin, adipose, artery, muscle, thyroid, blood). Colocalizing pairs are replicated in an independent UK Biobank GWAS and selected pairs are fine-mapped with SuSiE-coloc.

## Data (all public)

| Source | Accession |
|---|---|
| CTS GWAS, FinnGen release 12 (discovery) | endpoint G6_CARPTU (31,181 cases / 435,371 controls) |
| CTS GWAS, Wiberg et al. 2019, UK Biobank (replication) | GWAS Catalog GCST007581 (12,312 cases / 389,344 controls) |
| GTEx v8 eQTL | eQTL Catalogue QTD000286, QTD000216, QTD000316, QTD000311, QTD000116, QTD000141, QTD000281, QTD000341, QTD000356 |
| iPSC sensory neurons (Schwartzentruber 2018) | QTD000514 |
| Synovium / cartilage (Steinberg 2021) | QTD000519, QTD000524 |
| GENCORD fibroblasts (Dimas 2009) | QTD000100 |
| LD reference | 1000 Genomes phase 3, GRCh38 (EUR, n = 503) |

## Pipeline

```bash
pip install -r requirements.txt

# 1. Lead variants and windows, GWAS windows, eQTL windows (tabix range requests), 1000G LD
python scripts/CTS_fetch.py leads gwas eqtl ld        # writes data/ (data/windows.json is included)

# 2. coloc ABF + SMR: discovery and replication
CTS_DATA=data python scripts/run_coloc_cts.py FinnGen_CTS results/CTS_coloc_FinnGen_13datasets.csv
CTS_DATA=data python scripts/run_coloc_cts.py UKB_Wiberg2019 results/CTS_coloc_UKB_13datasets.csv --min-snps 30

# 3. SuSiE-coloc (R: coloc >= 5.2.3, susieR, data.table)
CTS_DATA=data CTS_CACHE=.cache/cts python scripts/prep_susie_cts.py
CTS_CACHE=.cache/cts Rscript scripts/susie_cts.R
```

`scripts/cts_core.py` holds the shared functions (coloc ABF, SMR, harmonisation). Priors: p1 = p2 = 1e-4, p12 = 1e-5; prior effect SD 0.2 (GWAS), 0.15 (eQTL). PP.H4 > 0.8 = colocalization. UK Biobank BOLT-LMM effects are converted to approximate log-OR by dividing by μ(1 − μ), μ = 0.031.

The analysis was run in interactive cells, one dataset at a time; `run_coloc_cts.py` is the same loop as a script. `scripts/revision_analyses.py` reproduces the revision analyses (tissue power comparison, prior sensitivity for p12 = 1e-6 to 5e-5, locus-level replication and reasons for non-replication) from the result tables and writes `results/revision/`. `scripts/figures/` holds the code for the original figures; the revised Figures 1–4 in `figures/` were drawn from the same result tables.

## Results

| File | Contents |
|---|---|
| `results/CTS_coloc_FinnGen_13datasets.csv.gz` | All 28,583 gene–dataset tests, FinnGen |
| `results/CTS_coloc_UKB_13datasets.csv.gz` | Same tests, UK Biobank |
| `results/CTS_145_pairs_replication.csv` | 145 discovery pairs (PP.H4 > 0.8) with UK Biobank PP.H4 and SMR direction |
| `results/CTS_SuSiE_coloc*.csv` | SuSiE-coloc for 20 pairs (all seven replicated loci) |
| `results/CTS_gene_tissue_summary.csv`, `CTS_replication_UKB_summary.csv` | Summaries |

## License

MIT (code). Input data remain under the terms of their original providers.

## Second revision (v1.2.0)

- `scripts/revision2_analyses.py`: per-dataset colocalization proportions with exact confidence intervals and paired comparison with sensory neurons (replacing the pooled Fisher test), gene-level nerve–mesenchymal overlap, prior-robustness tiers, UK Biobank effect-scale and ±250 kb window sensitivity, and *AKR1C1*/*AKR1C2* direction at the top GWAS variant.
- `scripts/prep_susie_cts.py` and `scripts/susie_cts.R`: SuSiE-coloc extended to 36 pairs (all replicated pairs and tibial nerve pairs), with per-credible-set diagnostics (`results/CTS_SuSiE_credible_set_diagnostics.csv`).
- `results/revision/`: tables behind Tables S4 and S6–S9 and Data S1.
