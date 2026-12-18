"""Write SuSiE-coloc inputs (FinnGen CTS summary stats + 1000G EUR genotypes) for selected gene-dataset pairs.

Usage: CTS_DATA=data CTS_CACHE=.cache/cts python scripts/prep_susie_cts.py
Writes $CTS_CACHE/susie/<pair>.csv (snp, b1, v1, b2, v2), <pair>_geno.csv (dosage, SNP x 503) and index.csv,
read by susie_cts.R. Variants: +-500 kb around the lead, allele-matched to 1000G, EUR MAF >= 0.01.
"""
import os, numpy as np, pandas as pd
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cts_core.py")).read())

PAIRS = [  # (lead, gene symbol, eQTL dataset)
    ("rs5011018", "AKR1C2", "GTEx_nerve_tibial"), ("rs5011018", "AKR1C2", "GTEx_fibroblast"), ("rs5011018", "AKR1C1", "GTEx_fibroblast"),
    ("rs3791679", "EFEMP1", "GTEx_adipose_subcutaneous"), ("rs4886776", "LOXL1", "GENCORD_fibroblast"),
    ("rs143062905", "KANK2", "GTEx_adipose_subcutaneous"), ("rs11039297", "CELF1", "GTEx_nerve_tibial"),
    ("rs11039297", "RAPSN", "GTEx_skin_sun_exposed"), ("rs258341", "CHMP1A", "GTEx_fibroblast"),
    ("rs550881955", "PLEC", "GTEx_artery_tibial"), ("rs11601767", "LTBP3", "GTEx_nerve_tibial"),
    ("rs9790523", "CLOCK", "GTEx_nerve_tibial"), ("rs371683123", "HOXC-AS1", "GTEx_adipose_subcutaneous"),
    ("rs28381986", "MTERF4", "GTEx_nerve_tibial"), ("rs11272058", "RNF123", "GTEx_fibroblast"),
    ("rs847158", "HOXD11", "GENCORD_fibroblast"),
    # added in revision
    ("rs13077048", "ZBTB38", "GTEx_adipose_subcutaneous"), ("rs13077048", "ZBTB38", "GTEx_blood"),
    ("rs11205277", "MTMR11", "GTEx_adipose_subcutaneous"), ("rs73165545", "AOC1", "GTEx_thyroid"),
    # added in second revision (all UK Biobank-replicated pairs and all tibial nerve pairs with an LD panel)
    ("rs11039297", "NR1H3", "GTEx_nerve_tibial"), ("rs11272058", "RBM5", "GTEx_nerve_tibial"), ("rs11272058", "RNF123", "GTEx_nerve_tibial"),
    ("rs11272058", "UBA7", "GTEx_nerve_tibial"), ("rs11601767", "ZNRD2-DT", "GTEx_nerve_tibial"), ("rs11601767", "ENSG00000289339", "GTEx_nerve_tibial"),
    ("rs371683123", "HOXC-AS1", "GTEx_nerve_tibial"), ("rs550881955", "PLEC", "GTEx_nerve_tibial"),
    ("rs5011018", "AKR1C2", "Steinberg_synovium"), ("rs5011018", "AKR1C2", "GTEx_skin_sun_exposed"), ("rs5011018", "AKR1C2", "GTEx_skin_not_sun_exposed"),
    ("rs5011018", "AKR1C2", "GTEx_artery_tibial"), ("rs5011018", "AKR1C1", "GTEx_artery_tibial"), ("rs5011018", "AKR1C2", "GTEx_thyroid"),
    ("rs5011018", "AKR1C2", "GTEx_blood"), ("rs5011018", "AKR1C1", "GTEx_blood")]
N_EQTL = {"GTEx_nerve_tibial": 532, "GTEx_fibroblast": 483, "GTEx_adipose_subcutaneous": 581, "GENCORD_fibroblast": 186,
          "GTEx_skin_sun_exposed": 602, "GTEx_artery_tibial": 584,
          "GTEx_blood": 670, "GTEx_thyroid": 574, "GTEx_skin_not_sun_exposed": 517, "Steinberg_synovium": 72}
ncase, nctrl = NG["FinnGen_CTS"]
N1 = 4 / (1 / ncase + 1 / nctrl); S1 = ncase / (ncase + nctrl)
sym = pd.read_csv(U + "gene_symbols.tsv", sep="\t").dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol")["gene_id"]
win = {w["lead"]: w for w in WIN}
out = os.path.join(C, "susie"); os.makedirs(out, exist_ok=True)
g = load_gwas("FinnGen_CTS"); idx = []; cache = {}
for lead, gene, ds in PAIRS:
    w = win[lead]; c = w["pos"]
    if ds not in cache: cache[ds] = load_eqtl(ds)
    E = cache[ds]; E = E[(E.locus == lead) & (E.molecular_trait_id == (gene if gene.startswith("ENSG") else sym[gene]))]
    E = E[~E.duplicated(["chrom", "pos38"], keep=False)]
    M = pair(g, E)
    M = M[(M.pos38 >= c - 500_000) & (M.pos38 <= c + 500_000)]
    L = pd.read_csv(U + f"slim/LD_1000G_EUR_{lead}.tsv.gz", sep="\t", dtype=str)
    L.columns = ["pos38", "ld_ref", "ld_alt", "geno"]; L["pos38"] = L.pos38.astype(int)
    L = L[~L.duplicated("pos38", keep=False)]
    M = M.merge(L, on="pos38"); M = M[(M.ref == M.ld_ref) & (M.alt == M.ld_alt)]
    G = np.array([np.frombuffer(s.encode(), dtype=np.uint8) - 48 for s in M.geno]) if len(M) else np.zeros((0, 503))
    af = G.mean(1) / 2 if len(M) else np.array([])
    keep = (np.minimum(af, 1 - af) >= 0.01) & (G.std(1) > 0) if len(M) else np.array([], dtype=bool)
    o = np.argsort(M[keep].pos38.values); M, G = M[keep].iloc[o], G[keep][o]
    name = f"{lead}_{gene}_{ds}"
    pd.DataFrame({"snp": "p" + M.pos38.astype(str), "b1": M.b_g, "v1": M.se ** 2, "b2": M.b_q, "v2": M.se_q ** 2}).to_csv(f"{out}/{name}.csv", index=False)
    np.savetxt(f"{out}/{name}_geno.csv", G, fmt="%d", delimiter=",")
    idx.append(dict(pair=name, file=f"{name}.csv", geno=f"{name}_geno.csv", N1=round(N1), s1=S1, N2=N_EQTL[ds], type2="quant", n=len(M)))
    print(name, len(M), "variants; min GWAS P", f"{M.p.min():.1e}" if len(M) else "-", flush=True)
pd.DataFrame(idx).to_csv(f"{out}/index.csv", index=False)
