# Transcriptomic Response of Human Lung Cells to SARS-CoV-2

RNA-seq differential expression and pathway analysis of public data from **NCBI GEO: GSE147507**.

This project investigates the transcriptomic response of human lung epithelial cells (Calu-3) to SARS-CoV-2 infection using publicly available RNA-seq data.


## Project Overview

![Project Summary](figures/summary.png)

## 1. Background

SARS-CoV-2 causes COVID-19 and infects cells of the respiratory tract. Comparing gene expression in infected and uninfected cells helps identify the molecular mechanisms and host responses associated with viral infection.

## 2. Objectives

1. Identify genes differentially expressed after SARS-CoV-2 infection.
2. Visualize gene expression differences between infected and control samples.
3. Identify biological pathways associated with upregulated and downregulated genes.
4. Interpret the molecular response of human lung cells to infection.

## 3. Experimental Design

| Item | Detail |
|---|---|
| Data source | GEO GSE147507 |
| Original study | Blanco-Melo et al., *Cell*, 2020 |
| Cell line | Calu-3 (human lung epithelial cells), Series 7 |
| Groups | 3 mock control and 3 SARS-CoV-2 infected |
| Data type | RNA-seq raw read counts |

Cell culture, infection, and sequencing were performed by the original study authors. This project is a computational re-analysis of their publicly available data.

## 4. Methods

**Workflow:** Raw counts → Filtering → Normalisation → Differential expression → Pathway enrichment

1. **Filtering:** Genes with CPM > 1 in at least 3 samples were retained (12,311 genes).
2. **Normalisation:** TMM-style scaling factors followed by log2 counts per million.
3. **Differential expression:** Limma-voom-inspired method implemented using NumPy/SciPy (precision weights, linear model, and empirical Bayes moderated t-test).
4. **Multiple testing correction:** Benjamini-Hochberg procedure.
5. **Significance threshold:** Adjusted p-value < 0.05 and |log2 fold change| ≥ 1.
6. **Pathway enrichment:** Over-representation analysis using GSEApy, MSigDB Hallmark 2020, KEGG 2021, and GO Biological Process 2023, with tested genes as background.

## 5. Results

### 5.1 Quality Control

Calu-3 libraries contained approximately 7–29 million reads per sample.

**Library Sizes**

![Library Sizes](figures/1_library_sizes.png)

**Principal Component Analysis (PCA)**

PCA of the 500 most variable genes separated infected and mock samples along PC1, accounting for 92% of the variance.

![PCA Plot](figures/2_pca.png)

### 5.2 Differential Gene Expression

A total of **1,833 differentially expressed genes (DEGs)** were identified:

- **1,243 upregulated genes**
- **590 downregulated genes**

**Volcano Plot**

![Volcano Plot](figures/3_volcano.png)

**Heatmap of Top 50 Differentially Expressed Genes**

![Heatmap](figures/4_heatmap_top50.png)

### 5.3 Top 20 Differentially Expressed Genes

Ranked by p-value.

| Rank | Gene | log2FC | Adjusted p-value |
|---:|---|---:|---:|
| 1 | OAS2 | 4.88 | 3.24e-13 |
| 2 | IFIT3 | 4.94 | 3.24e-13 |
| 3 | IFIT1 | 4.56 | 3.24e-13 |
| 4 | IFIT2 | 5.37 | 3.24e-13 |
| 5 | IL1A | 5.25 | 5.05e-13 |
| 6 | RSAD2 | 5.13 | 5.05e-13 |
| 7 | MX1 | 3.89 | 9.07e-13 |
| 8 | PPP1R15A | 3.92 | 9.07e-13 |
| 9 | IL6 | 6.09 | 1.03e-12 |
| 10 | NFKBIA | 4.10 | 1.21e-12 |
| 11 | MX2 | 5.42 | 1.28e-12 |
| 12 | IFIH1 | 4.06 | 1.36e-12 |
| 13 | TNFAIP3 | 5.35 | 1.36e-12 |
| 14 | CCL20 | 3.99 | 1.65e-12 |
| 15 | ATF3 | 5.02 | 1.65e-12 |
| 16 | TXNIP | 3.44 | 1.80e-12 |
| 17 | ICAM1 | 3.68 | 1.80e-12 |
| 18 | CXCL3 | 3.08 | 2.34e-12 |
| 19 | IL1B | 4.23 | 2.61e-12 |
| 20 | GBP1 | 4.13 | 2.61e-12 |

### 5.4 Pathway Enrichment: Upregulated Genes

![Upregulated Pathways](figures/5_enrichment_up.png)

| Pathway | Genes in overlap | Adjusted p-value |
|---|---:|---:|
| TNF-alpha Signaling via NF-kB | 126 of 186 | 5.4e-80 |
| Interferon Gamma Response | 111 of 178 | 1.1e-64 |
| Interferon Alpha Response | 71 of 93 | 6.9e-51 |
| Inflammatory Response | 76 of 144 | 4.3e-37 |
| Cytokine-cytokine receptor interaction | 59 of 118 | 9.1e-26 |
| Defense Response to Virus (GO:0051607) | 65 of 150 | 7.6e-23 |
| Defense Response to Symbiont (GO:0140546) | 54 of 114 | 3.5e-21 |
| Cytokine-Mediated Signaling Pathway (GO:0019221) | 57 of 146 | 1.6e-17 |

### 5.5 Pathway Enrichment: Downregulated Genes

![Downregulated Pathways](figures/5_enrichment_down.png)

| Pathway | Genes in overlap | Adjusted p-value |
|---|---:|---:|
| E2F Targets | 38 of 195 | 3.9e-12 |
| Cholesterol Homeostasis | 21 of 68 | 7.3e-11 |
| G2-M Checkpoint | 27 of 188 | 4.7e-06 |
| Steroid biosynthesis | 9 of 17 | 5.7e-06 |
| Sterol Biosynthetic Process (GO:0016126) | 11 of 26 | 2.3e-05 |
| Cholesterol Biosynthetic Process (GO:0006695) | 10 of 23 | 2.7e-05 |
| Secondary Alcohol Biosynthetic Process (GO:1902653) | 10 of 23 | 2.7e-05 |
| Glyoxylate and dicarboxylate metabolism | 9 of 26 | 2.5e-04 |

## 6. Biological Interpretation

- **Antiviral response:** IFIT1, IFIT2, IFIT3, OAS2, MX1, MX2, RSAD2, and IFIH1 were strongly induced, with enrichment of interferon-related gene sets.
- **Inflammation:** TNF-alpha/NF-kB signalling was the top enriched pathway. IL6, IL1A, IL1B, TNF, CXCL10, and CCL20 showed increased expression.
- **Cell cycle:** Downregulation of E2F targets, G2-M checkpoint, and DNA replication genes suggests reduced cell proliferation.
- **Lipid metabolism:** Reduced expression of cholesterol and sterol biosynthesis-associated genes was observed.

The interferon gamma gene set overlaps substantially with the interferon alpha response. Its enrichment alone does not demonstrate the presence of interferon gamma.

## 7. Conclusion

SARS-CoV-2 infection of Calu-3 cells was associated with a strong antiviral and inflammatory gene expression programme, accompanied by reduced expression of cell-cycle and cholesterol biosynthesis-associated genes.

These findings provide insight into the host transcriptomic response to SARS-CoV-2 infection through computational analysis of publicly available RNA-seq data.

## 8. Limitations

- The analysis used a single cancer-derived cell line (Calu-3).
- Only three biological samples were available per group.
- No independent dataset or laboratory validation was performed.
- Pathway enrichment indicates over-representation and does not independently establish pathway activity.

## 9. Repository Structure

| File / Folder | Description |
|---|---|
| [analysis.py](analysis.py) | Python analysis pipeline |
| [requirements.txt](requirements.txt) | Required Python libraries |
| [data/](data/) | Raw count data |
| [figures/](figures/) | Generated plots and visualizations |
| [results/](results/) | Differential expression and pathway enrichment results |

## 10. How to Run

Clone the repository:

```bash
git clone https://github.com/rumaisa-malik78/Transcriptomic-Response-of-Human-Lung-Cells-to-SARS-CoV-2.git
cd Transcriptomic-Response-of-Human-Lung-Cells-to-SARS-CoV-2
```

Install the required dependencies:

```bash
pip install -r requirements.txt
```

Run the analysis:

```bash
python analysis.py
```

**Note:** Pathway enrichment requires an internet connection.

## 11. Data Availability

The RNA-seq dataset used in this project is publicly available through the NCBI Gene Expression Omnibus:

[GEO Accession: GSE147507](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147507)

## 12. Reference

Blanco-Melo, D. et al. (2020). Imbalanced host response to SARS-CoV-2 drives development of COVID-19. *Cell*, 181, 1036–1045.



