"""coloc ABF + SMR for the CTS GWAS against 13 eQTL Catalogue datasets.

Usage (after CTS_fetch.py has written data/slim/):
    CTS_DATA=data python scripts/run_coloc_cts.py FinnGen_CTS results/CTS_coloc_FinnGen_13datasets.csv
    CTS_DATA=data python scripts/run_coloc_cts.py UKB_Wiberg2019 results/CTS_coloc_UKB_13datasets.csv --min-snps 30

The study ran these steps in interactive cells, one dataset at a time; this script is the same loop.
"""
import argparse, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from cts_core import *  # noqa: F401,F403  (U, run, ...)

DATASETS = {
    "GTEx_nerve_tibial": "Nerve (GTEx)", "Schwartzentruber_sensory_neuron": "Sensory neuron (iPSC)",
    "GTEx_fibroblast": "Fibroblast (GTEx)", "GENCORD_fibroblast": "Fibroblast (GENCORD)",
    "Steinberg_synovium": "Synovium", "Steinberg_cartilage_low_grade": "Cartilage",
    "GTEx_skin_sun_exposed": "Skin, sun-exposed", "GTEx_skin_not_sun_exposed": "Skin, not sun-exposed",
    "GTEx_adipose_subcutaneous": "Adipose", "GTEx_artery_tibial": "Artery (tibial)", "GTEx_muscle": "Muscle",
    "GTEx_thyroid": "Thyroid", "GTEx_blood": "Whole blood"}

ap = argparse.ArgumentParser()
ap.add_argument("gwas"); ap.add_argument("out"); ap.add_argument("--min-snps", type=int, default=50)
a = ap.parse_args()
sym = pd.read_csv(U + "gene_symbols.tsv", sep="\t").drop_duplicates("gene_id").set_index("gene_id")
res = []
for label, tissue in DATASETS.items():
    r = run(a.gwas, label, min_snps=a.min_snps)
    r["tissue"] = tissue
    print(label, len(r), "tests;", int((r.PP_H4 > 0.8).sum()) if len(r) else 0, "with PP.H4 > 0.8", flush=True)
    res.append(r)
R = pd.concat(res, ignore_index=True)
R["symbol"] = R.gene_id.map(sym["symbol"]) if "symbol" in sym else None
os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
R.to_csv(a.out, index=False)
print("wrote", a.out, len(R), "rows")
