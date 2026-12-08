# Figure 1: max PP.H4 per locus x eQTL dataset (FinnGen R12 CTS, coloc ABF). Record of the code that drew the figure.
import json, numpy as np, pandas as pd, matplotlib.pyplot as plt
A = pd.read_csv("results/CTS_coloc_FinnGen_13datasets.csv.gz")
W = json.load(open("data/windows.json"))
NEAR = {w["lead"]: w["nearest"].split(",")[0] for w in W}; CHR = {w["lead"]: w["chrom"] for w in W}
cols = ["Sensory neuron (iPSC)", "Nerve (GTEx)", "Fibroblast (GTEx)", "Fibroblast (GENCORD)", "Synovium", "Cartilage",
        "Skin, sun-exposed", "Skin, not sun-exposed", "Adipose", "Artery (tibial)", "Muscle", "Thyroid", "Whole blood"]
M = A.pivot_table(index="locus", columns="tissue", values="PP_H4", aggfunc="max")[cols]
keep = M.index[(M > 0.8).any(axis=1)]; M = M.loc[keep]
bg = A[A.locus.isin(keep)].sort_values("PP_H4", ascending=False).drop_duplicates("locus").set_index("locus")
lab = {l: (bg.loc[l, "symbol"] if isinstance(bg.loc[l, "symbol"], str) else NEAR[l]) for l in keep}
M = M.loc[(M > 0.8).sum(axis=1).sort_values(ascending=False, kind="stable").index]
plt.rcParams.update({"font.family": "Arial", "font.size": 7})
fig, ax = plt.subplots(figsize=(7.0, 6.4))
im = ax.imshow(M.values, cmap="viridis", vmin=0, vmax=1, aspect="auto")
yy, xx = np.where(M.values > 0.8); ax.scatter(xx, yy, s=7, c="white", marker="o", linewidths=0)
ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=55, ha="right")
ax.set_yticks(range(len(M))); ax.set_yticklabels([f"{lab[l]} ({CHR[l]})" for l in M.index])
for t in ax.get_yticklabels(): t.set_fontstyle("italic")
for x in (0.5, 1.5, 5.5): ax.axvline(x, color="white", lw=1.2)
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.02); cb.set_label("Max PP.H4 at locus"); cb.outline.set_visible(False)
ax.set_title("CTS risk loci colocalize in mesenchymal tissues, not sensory neurons", loc="left")
fig.savefig("figures/Figure1_heatmap.png", dpi=400, bbox_inches="tight")
