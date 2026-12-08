# Figure 3: FinnGen vs UK Biobank PP.H4 for the 145 discovery gene-tissue pairs.
import pandas as pd, matplotlib.pyplot as plt
m = pd.read_csv("results/CTS_145_pairs_replication.csv"); ok = m["UKB PP.H4"] > 0.8
fig, ax = plt.subplots(figsize=(3.5, 3.3))
ax.axhline(0.8, color="0.55", lw=0.6, ls="--"); ax.axhline(0.5, color="0.75", lw=0.6, ls=":")
ax.scatter(m["FinnGen PP.H4"][~ok], m["UKB PP.H4"][~ok], s=11, c="0.65", lw=0, label="Not replicated")
ax.scatter(m["FinnGen PP.H4"][ok], m["UKB PP.H4"][ok], s=14, c="#D7301F", lw=0, label="Replicated (UKB PP.H4 > 0.8)")
for g, (dx, dy) in {"EFEMP1": (-44, -16), "LOXL1": (-34, -12), "KANK2": (-8, -22), "AKR1C2": (-46, 10)}.items():
    r = m[ok & (m.Gene == g)].sort_values("UKB PP.H4").iloc[-1]
    ax.annotate(g, (r["FinnGen PP.H4"], r["UKB PP.H4"]), xytext=(dx, dy), textcoords="offset points", fontsize=7, style="italic",
                arrowprops=dict(arrowstyle="-", lw=0.4, color="0.4"))
ax.set_xlim(0.79, 1.01); ax.set_ylim(-0.03, 1.08)
ax.set_xlabel("PP.H4, FinnGen (discovery)"); ax.set_ylabel("PP.H4, UK Biobank (replication)")
ax.set_title("18 of 145 gene–tissue pairs replicate", loc="left", fontsize=9)
ax.legend(loc="center left", fontsize=7, frameon=False, bbox_to_anchor=(0.27, 0.36), handletextpad=0.2)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.savefig("figures/Figure3_replication.png", dpi=400, bbox_inches="tight")
