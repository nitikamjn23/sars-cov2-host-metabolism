# Host metabolic gene expression in SARS-CoV-2 infection

## Question
Which host pathways, including metabolic ones, change at the gene expression level when primary human bronchial epithelial (NHBE) cells are infected with SARS-CoV-2?

## Data
Public RNA-seq raw counts from GEO [GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507) (Blanco-Melo et al., *Cell*, 2020). I used Series 1: 3 mock-treated and 3 infected samples.

## Method
1. Removed genes with fewer than 10 reads in total.
2. Differential expression with PyDESeq2 (infected vs mock).
3. Preranked gene set enrichment with GSEApy, using MSigDB Hallmark 2020 gene sets and the Wald statistic for ranking.

## Results
<img src="volcano_pub.png" alt="Volcano plot" width="600">
![Volcano plot of gene expression in SARS-CoV-2-infected versus mock-treated NHBE cells]

**Differential gene expression in SARS-CoV-2-infected NHBE cells.** Coloured points have adjusted *P* < 0.05 and |log2 fold change| > 1 (95 up, 16 down). Wald test with Benjamini-Hochberg correction, n = 3 per group.

Immune and inflammatory gene sets showed the strongest enrichment (for example, TNF-alpha signalling via NF-kB, NES 3.32).

| Metabolism-related gene set | NES | FDR |
|---|---|---|
| Glycolysis | 1.76 | 0.004 |
| Cholesterol homeostasis | 1.70 | 0.006 |
| mTORC1 signalling | 1.59 | 0.017 |
| Oxidative phosphorylation | 1.20 | 0.21 |
| Fatty acid metabolism | 1.12 | 0.29 |

## Limitations
- One cell model and three replicates per group.
- Gene expression does not measure metabolic activity or flux.
- Some genes in these sets may also respond to inflammation or stress.

## How to run
Install the packages:

```bash
pip install "pandas<3" numpy matplotlib "pydeseq2>=0.5,<0.6" gseapy
```

Download `GSE147507_RawReadCounts_Human.tsv.gz` from the GEO page into this folder, then run:

```bash
python sars_cov2_metabolism.py
python volcano_pub.py
```
