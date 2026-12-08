# Figure 2: regional plots at AKR1C2, EFEMP1, LOXL1. Inputs are the per-pair files written by prep_susie_cts.py
# (<cache>/susie/<pair>.csv: snp, b1, v1 [GWAS], b2, v2 [eQTL]; <pair>_geno.csv: 1000G EUR dosages, one row per variant).
import os, numpy as np, pandas as pd, matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import norm
d = os.path.join(os.environ.get("CTS_CACHE", ".cache/cts"), "susie") + "/"
c = pd.read_csv("results/CTS_coloc_FinnGen_13datasets.csv.gz")
loci = [("rs5011018_AKR1C2_GTEx_fibroblast", "AKR1C2", "Fibroblast (GTEx)", 10, "GTEx_fibroblast"),
        ("rs3791679_EFEMP1_GTEx_adipose_subcutaneous", "EFEMP1", "Adipose (GTEx)", 2, "GTEx_adipose_subcutaneous"),
        ("rs4886776_LOXL1_GENCORD_fibroblast", "LOXL1", "Fibroblast (GENCORD)", 15, "GENCORD_fibroblast")]
mlp = lambda b, v: -(norm.logsf(np.abs(np.asarray(b) / np.sqrt(np.asarray(v)))) + np.log(2)) / np.log(10)
bins = [0, 0.2, 0.4, 0.6, 0.8, 1.01]; cols = ["#BDBDBD", "#6BAED6", "#41AB5D", "#FD8D3C", "#D7301F"]
fig, axs = plt.subplots(2, 3, figsize=(7.2, 4.4), sharex="col")
for j, (f, gene, tis, chrom, ds) in enumerate(loci):
    a = pd.read_csv(d + f + ".csv"); G = pd.read_csv(d + f + "_geno.csv", dtype=float).values
    pos = a.snp.str[1:].astype(int).values / 1e6; p1 = mlp(a.b1, a.v1); p2 = mlp(a.b2, a.v2); lead = int(np.argmax(p1))
    Gc = G - G.mean(1, keepdims=True); sd = np.sqrt((Gc ** 2).sum(1))
    r2 = np.where(sd > 0, (Gc @ Gc[lead] / (sd * sd[lead] + 1e-12)) ** 2, 0); ci = np.clip(np.digitize(r2, bins) - 1, 0, 4)
    h4 = c[(c.symbol == gene) & (c.dataset == ds)].PP_H4.iloc[0]
    for ax, p, lab in [(axs[0, j], p1, "CTS GWAS (FinnGen)"), (axs[1, j], p2, f"{gene} eQTL\n{tis}")]:
        o = np.argsort(r2)
        ax.scatter(pos[o], p[o], c=[cols[k] for k in ci[o]], s=7, lw=0)
        ax.scatter(pos[lead], p[lead], marker="D", s=28, c="#6A3D9A", edgecolor="k", lw=0.5, zorder=5)
        ax.set_ylim(0, p.max() * 1.25); ax.text(0.02, 0.98, lab, transform=ax.transAxes, va="top", fontsize=7)
        if j == 0: ax.set_ylabel(r"$-\log_{10}P$")
        ax.margins(x=0.02)
    axs[0, j].set_title(f"{gene} (PP.H4 = {h4:.2f})", fontsize=9); axs[1, j].set_xlabel(f"Chr {chrom} (Mb, GRCh38)")
h = [Line2D([], [], marker="o", ls="", color=cc, ms=4) for cc in cols] + [Line2D([], [], marker="D", ls="", color="#6A3D9A", mec="k", ms=4)]
fig.legend(h, ["r² <0.2", "0.2–0.4", "0.4–0.6", "0.6–0.8", "≥0.8", "GWAS lead"], loc="lower center", ncol=6, frameon=False, fontsize=7)
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig("figures/Figure2_regional.png", dpi=400)
