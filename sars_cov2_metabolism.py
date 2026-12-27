import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import gseapy as gp
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

counts = pd.read_csv("GSE147507_RawReadCounts_Human.tsv.gz", sep="\t", index_col=0)
samples = [c for c in counts.columns
           if c.startswith(("Series1_NHBE_Mock", "Series1_NHBE_SARS-CoV-2"))]
data = counts[samples].T
data = data.loc[:, data.sum() >= 10]
groups = ["Mock" if "Mock" in s else "Infected" for s in samples]
meta = pd.DataFrame({"condition": groups}, index=samples)
print(meta)

dds = DeseqDataSet(counts=data, metadata=meta, design="~condition", n_cpus=1)
dds.deseq2()
stats = DeseqStats(dds, contrast=["condition", "Infected", "Mock"], n_cpus=1)
stats.summary()
res = stats.results_df
res.to_csv("differential_expression.csv")

ranking = res["stat"].dropna().sort_values(ascending=False)
enr = gp.prerank(rnk=ranking, gene_sets="MSigDB_Hallmark_2020",
                 outdir=None, seed=42, threads=1)
paths = enr.res2d.sort_values("FDR q-val")
paths.to_csv("pathways.csv", index=False)
top = paths[["Term", "NES", "FDR q-val"]].head(15)
print(top.to_string(index=False))

sig = (res["padj"] < 0.05) & (res["log2FoldChange"].abs() > 1)
colors = np.where(sig, "crimson", "grey")
plt.scatter(res["log2FoldChange"], -np.log10(res["padj"]), s=5, c=colors)
plt.xlabel("log2 fold change (infected vs mock)")
plt.ylabel("-log10 adjusted p-value")
plt.savefig("volcano.png", dpi=200, bbox_inches="tight")
