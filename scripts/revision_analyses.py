"""Revision analyses (tissue power, prior sensitivity, locus-level replication) from the coloc result tables.

Usage: python scripts/revision_analyses.py  (run from the repository root; writes results/revision/)
Inputs: results/CTS_coloc_FinnGen_13datasets.csv.gz, results/CTS_coloc_UKB_13datasets.csv.gz
"""
import os, numpy as np, pandas as pd
from scipy.stats import fisher_exact
A = pd.read_csv("results/CTS_coloc_FinnGen_13datasets.csv.gz"); U = pd.read_csv("results/CTS_coloc_UKB_13datasets.csv.gz")
os.makedirs("results/revision", exist_ok=True)
NEU = "Schwartzentruber_sensory_neuron"
FIB = ["GTEx_fibroblast", "GENCORD_fibroblast", "Steinberg_synovium", "GTEx_skin_sun_exposed", "GTEx_skin_not_sun_exposed",
       "GTEx_adipose_subcutaneous", "GTEx_artery_tibial"]
SMALL = ["Steinberg_synovium", "Steinberg_cartilage_low_grade", "GENCORD_fibroblast"]
A["H34"] = A.PP_H3 + A.PP_H4; A["EQ"] = A.PP_H2 + A.PP_H3 + A.PP_H4

# 1. tissue summary
g = A.groupby("dataset"); loci = lambda c: g.apply(lambda d: d[c(d)].locus.nunique())
pairs = A[A.PP_H4 > 0.8][["locus", "gene_id"]].drop_duplicates()
mg = pairs.merge(A, on=["locus", "gene_id"]).groupby("dataset").apply(lambda d: pd.Series({"cand_tested": d.gene_id.nunique(), "cand_eQTL": d[d.EQ > 0.8].gene_id.nunique()}))
T = pd.DataFrame({"genes": g.gene_id.nunique(), "tests": g.size(), "eGenes_p1e-5": g.apply(lambda d: (d.top_eqtl_p < 1e-5).sum()),
                  "loci_both": loci(lambda d: d.H34 > 0.8), "loci_coloc": loci(lambda d: d.PP_H4 > 0.8),
                  "loci_suggestive": loci(lambda d: (d.PP_H4 > 0.5) & (d.PP_H4 <= 0.8))}).join(mg)
T.to_csv("results/revision/tissue_summary.csv")

# 2. colocalization at loci with both signals; Fisher tests vs neurons
L = A[A.H34 > 0.8].groupby(["dataset", "locus"]).PP_H4.max().reset_index(); L["co"] = L.PP_H4 > 0.8
S = L.groupby("dataset").co.agg(["sum", "count"]); n = S.loc[NEU]
for name, ds in [("fibroblast-rich", FIB), ("small", SMALL), ("all non-neuronal", [d for d in S.index if d != NEU])]:
    s = S.loc[ds].sum(); p = fisher_exact([[n["sum"], n["count"] - n["sum"]], [s["sum"], s["count"] - s["sum"]]])[1]
    print(f"neurons {n['sum']}/{n['count']} vs {name} {s['sum']}/{s['count']}: Fisher p = {p:.3f}")

# 3. prior sensitivity (only the H4 prior changes with p12, so posteriors are reweighted exactly)
H = A[["PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4"]].values
for p12 in [1e-6, 5e-6, 1e-5, 5e-5]:
    h = H.copy(); h[:, 4] *= p12 / 1e-5; A[f"H4_p12_{p12:g}"] = h[:, 4] / h.sum(1)
pd.DataFrame({f"p12={p:g}": A[A[f"H4_p12_{p:g}"] > 0.8].groupby("dataset").locus.nunique() for p in [1e-6, 5e-6, 1e-5, 5e-5]}).fillna(0).astype(int).to_csv("results/revision/prior_sensitivity.csv")

# 4. replication by pair and locus
m = A[A.PP_H4 > 0.8].merge(U[["dataset", "gene_id", "locus", "PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4", "b_smr", "n_snps"]],
                           on=["dataset", "gene_id", "locus"], how="left", suffixes=("", "_ukb"))
def cls(r):
    if r.PP_H4_ukb > 0.8: return "Replicated"
    if r.PP_H4_ukb > 0.5: return "Suggestive"
    if r.PP_H3_ukb > 0.5: return "Distinct variants"
    if r.PP_H1_ukb + r.PP_H3_ukb + r.PP_H4_ukb < 0.5: return "Weak UKB GWAS signal"
    return "Inconclusive"
m["ukb_class"] = m.apply(cls, axis=1)
m.to_csv("results/revision/pairs145_full_precision.csv", index=False)
rank = {"Replicated": 0, "Suggestive": 1}
lc = m.groupby("locus").ukb_class.agg(lambda s: min(s, key=lambda x: rank.get(x, 2)) if s.isin(rank).any() else s.value_counts().index[0])
lead = m.sort_values("PP_H4", ascending=False).drop_duplicates("locus")
print(lc.value_counts().to_dict(), "locus-level direction agreement:", int((np.sign(lead.b_smr) == np.sign(lead.b_smr_ukb)).sum()), "/", len(lead))
print("expected false calls among discovery pairs:", round((1 - m.PP_H4).sum(), 1))
