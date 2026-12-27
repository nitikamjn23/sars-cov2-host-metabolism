import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

res = pd.read_csv("differential_expression.csv", index_col=0)
res = res.dropna(subset=["padj"])
x = res["log2FoldChange"]
y = -np.log10(res["padj"])
up = (res["padj"] < 0.05) & (x > 1)
down = (res["padj"] < 0.05) & (x < -1)

fig, ax = plt.subplots(figsize=(7, 6))
groups = [(~(up | down), "lightgrey", "Below cut-offs"),
          (up, "#D55E00", "Up"),
          (down, "#0072B2", "Down")]
for mask, color, name in groups:
    ax.scatter(x[mask], y[mask], s=8, c=color,
               label=f"{name} ({mask.sum()})")

for v in (-1, 1):
    ax.axvline(v, ls="--", lw=0.8, c="black")
ax.axhline(-np.log10(0.05), ls="--", lw=0.8, c="black")

offsets = {"CCL20": (10, -8), "SAA2": (-35, -3), "SAA1": (-40, 5),
           "IL36G": (8, 18), "SPRR2D": (20, -8), "S100A8": (-75, 8),
           "INHBA": (30, -20), "TNFAIP3": (-60, -10),
           "KRT6B": (-58, -8), "ICAM1": (22, -6)}
for gene, off in offsets.items():
    row = res.loc[gene]
    point = (row["log2FoldChange"], -np.log10(row["padj"]))
    ax.annotate(gene, point, xytext=off, textcoords="offset points",
                fontsize=7, style="italic",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="black"))

ax.set_xlabel(r"$\log_2$ fold change (infected vs mock)")
ax.set_ylabel(r"$-\log_{10}$ adjusted $P$")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False)
fig.savefig("volcano_pub.png", dpi=300, bbox_inches="tight")
fig.savefig("volcano_pub.pdf", bbox_inches="tight")
