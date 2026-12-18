"""Second-revision analyses (v1.2.0) for the CTS colocalization study.

1. Per-dataset colocalization proportions among loci with both GWAS and eQTL signals (exact 95% CI),
   and paired locus-level comparison of each dataset with sensory neurons (exact McNemar).
2. Gene-level overlap between tibial nerve and mesenchymal datasets.
3. Prior-robustness tier of each locus (exact reweighting of PP.H4 for p12 = 1e-6 ... 5e-5).
4. Sensitivity: UK Biobank effect scale (mu(1-mu) vs allele-frequency-derived SE) and a +-250 kb window (FinnGen).
5. AKR1C1/AKR1C2 expression-risk direction at the top GWAS variant.

Usage: CTS_DATA=data python scripts/revision2_analyses.py   (writes results/revision/*.csv)
SuSiE-coloc for 36 pairs: CTS_DATA=data CTS_CACHE=.cache/cts python scripts/prep_susie_cts.py; Rscript scripts/susie_cts.R
"""
import os, numpy as np, pandas as pd
from scipy import stats
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cts_core.py")).read())
R = "results/"; O = R + "revision/"; os.makedirs(O, exist_ok=True)
F = pd.read_csv(R + "CTS_coloc_FinnGen_13datasets.csv.gz")
P145 = pd.read_csv(O + "pairs145_full_precision.csv"); P145["symbol"] = P145.symbol.fillna(P145.gene_id)
FIB = ["GTEx_fibroblast", "GENCORD_fibroblast", "Steinberg_synovium", "GTEx_skin_sun_exposed", "GTEx_skin_not_sun_exposed",
       "GTEx_adipose_subcutaneous", "GTEx_artery_tibial"]
MES = FIB + ["GTEx_muscle", "Steinberg_cartilage_low_grade"]
NEU, NERVE = "Schwartzentruber_sensory_neuron", "GTEx_nerve_tibial"

# 1. proportions and paired comparison
F["both"] = F.PP_H3 + F.PP_H4 > 0.8
L = F.groupby(["dataset", "locus"]).agg(both=("both", "max"), h4=("PP_H4", "max")).reset_index(); L["col"] = L.h4 > 0.8
def cp(k, n):
    return (stats.beta.ppf(0.025, k, n - k + 1) if k else 0.0, stats.beta.ppf(0.975, k + 1, n - k) if k < n else 1.0)
rows = []
for ds, d in L[L.both].groupby("dataset"):
    k, n = int(d.col.sum()), len(d); lo, hi = cp(k, n); rows.append([ds, k, n, k / n, lo, hi])
pd.DataFrame(rows, columns=["dataset", "coloc", "both", "prop", "lo", "hi"]).to_csv(O + "tissue_proportions_CI.csv", index=False)
W = L[L.both].pivot_table(index="locus", columns="dataset", values="col", aggfunc="max")
Bo = L.pivot_table(index="locus", columns="dataset", values="both", aggfunc="max")
rows = []
for ds in [d for d in W.columns if d != NEU]:
    sh = Bo.index[(Bo[NEU] == True) & (Bo[ds] == True)]
    a = W.loc[sh, ds].astype(bool); n_ = W.loc[sh, NEU].astype(bool)
    b10, b01 = int((a & ~n_).sum()), int((~a & n_).sum())
    rows.append([ds, len(sh), int(a.sum()), int(n_.sum()), b10, b01, stats.binomtest(b10, b10 + b01).pvalue if b10 + b01 else 1.0])
pd.DataFrame(rows, columns=["dataset", "shared_loci", "coloc_dataset", "coloc_neuron", "only_dataset", "only_neuron", "p_mcnemar_exact"]).to_csv(O + "paired_vs_neuron.csv", index=False)

# 2. gene-level overlap
P = P145.assign(grp=np.where(P145.dataset == NERVE, "nerve", np.where(P145.dataset.isin(MES), "mes", "other")))
rows = []
for l in sorted(P[P.grp == "nerve"].locus.unique()):
    d = P[P.locus == l]; ng, mg = set(d[d.grp == "nerve"].symbol), set(d[d.grp == "mes"].symbol)
    rows.append([l, ", ".join(sorted(ng)), ", ".join(sorted(mg)) or "none", ", ".join(sorted(ng & mg)) or "none", ", ".join(sorted(ng - mg)) or "none"])
pd.DataFrame(rows, columns=["locus", "nerve_genes", "mesenchymal_genes", "shared_genes", "nerve_only_genes"]).to_csv(O + "nerve_mesenchymal_gene_overlap.csv", index=False)

# 3. prior tiers
def rew(df, p12):
    h = df[["PP_H0", "PP_H1", "PP_H2", "PP_H3", "PP_H4"]].values.copy(); h[:, 4] *= p12 / 1e-5; return h[:, 4] / h.sum(1)
for p in [1e-6, 5e-6, 1e-5, 5e-5]: F[f"H4_{p:g}"] = rew(F, p)
mx = F.groupby("locus")[[f"H4_{p:g}" for p in [1e-6, 5e-6, 1e-5, 5e-5]]].max()
mx["tier"] = np.select([mx["H4_1e-06"] > .8, mx["H4_5e-06"] > .8, mx["H4_1e-05"] > .8, mx["H4_5e-05"] > .8],
                       ["Highly robust (p12 = 1e-6)", "Robust (p12 = 5e-6)", "Standard prior only (p12 = 1e-5)", "Permissive prior only (p12 = 5e-5)"], "Not colocalized")
mx.to_csv(O + "prior_tiers_by_locus.csv")

# 4. sensitivity
gF, gU = load_gwas("FinnGen_CTS"), load_gwas("UKB_Wiberg2019"); mu = 12312 / (12312 + 389344); cache = {}
def pp_pair(g, lead, gid, ds, min_snps=30, mode="raw", win=None):
    if ds not in cache: cache[ds] = load_eqtl(ds)
    E = cache[ds]; E = E[(E.locus == lead) & (E.molecular_trait_id == gid)]; E = E[~E.duplicated(["chrom", "pos38"], keep=False)]
    M = pair(g, E)
    if win is not None: M = M[(M.pos38 - [w for w in WIN if w["lead"] == lead][0]["pos"]).abs() <= win]
    if len(M) < min_snps: return [np.nan] * 5
    b, se = M.b_g.values, M.se.values
    if mode == "mu": b, se = b / (mu * (1 - mu)), se / (mu * (1 - mu))
    if mode == "maf":
        f = np.minimum(M.eaf.values, 1 - M.eaf.values); z = b / se
        se = np.sqrt(1 / (2 * 401656 * f * (1 - f) * mu * (1 - mu))); b = z * se
    return coloc(labf(b, se, 0.04), labf(M.b_q.values, M.se_q.values, 0.0225))
out = []
for _, r in P145.iterrows():
    out.append(dict(locus=r.locus, symbol=r.symbol, dataset=r.dataset, FG_H4=r.PP_H4,
                    UKB_H4_mu=pp_pair(gU, r.locus, r.gene_id, r.dataset, mode="mu")[4],
                    UKB_H4_maf=pp_pair(gU, r.locus, r.gene_id, r.dataset, mode="maf")[4],
                    FG_H4_250kb=pp_pair(gF, r.locus, r.gene_id, r.dataset, min_snps=50, win=250_000)[4]))
pd.DataFrame(out).to_csv(O + "sensitivity_ukb_scale_window.csv", index=False)

# 5. AKR1C direction at the top GWAS variant
rows = []
for _, r in P145[P145.symbol.isin(["AKR1C1", "AKR1C2"])].iterrows():
    M = pair(gF, cache.get(r.dataset, load_eqtl(r.dataset)).query("locus == 'rs5011018' and molecular_trait_id == @r.gene_id"))
    x = M.loc[M.p.idxmin()]
    rows.append([r.symbol, r.dataset, int(x.pos38), np.sign(x.b_q * x.b_g), x.b_q / x.se_q, x.b_g / x.se, r.b_smr, int(r.top_eqtl_pos)])
pd.DataFrame(rows, columns=["gene", "dataset", "gwas_top_pos", "dir_at_gwas_top", "z_eqtl", "z_gwas", "b_smr_top_eqtl", "top_eqtl_pos"]).to_csv(O + "AKR1C_direction.csv", index=False)
print("done")
