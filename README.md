# Transcriptomic Response of Human Lung Cells to SARS-CoV-2

RNA-seq differential expression and pathway analysis of public data (NCBI GEO GSE147507).



[Summary](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/summary.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/summary.png))

## 1. Background

SARS-CoV-2 causes COVID-19 and infects cells of the respiratory tract. Comparing gene expression in infected and uninfected cells shows how the host responds.

## 2. Objectives

1. Identify genes differentially expressed after infection.
2. Visualise the differences.
3. Find the biological pathways these genes belong to.

## 3. Experimental design

| **Item** | **Detail**                                         |
| -------- | -------------------------------------------------- |
| Source   | GEO GSE147507, Blanco-Melo et al., *Cell*, 2020    |
| Cells    | Calu-3 (human lung epithelial cell line), Series 7 |
| Groups   | 3 mock (control), 3 SARS-CoV-2 infected            |
| Data     | RNA-seq raw read counts                            |

Cell culture, infection and sequencing were performed by the original study authors. This project is a computational re-analysis of their data.

## 4. Methods

**Workflow:** raw counts → filtering → normalisation → modelling → differential expression → enrichment

1. **Filtering:** genes with CPM > 1 in at least 3 samples were kept (12,311 genes).
2. **Normalisation:** TMM-style scaling factors, then log2 counts per million.
3. **Differential expression:** limma-voom method implemented in NumPy/SciPy (precision weights, linear model, empirical Bayes moderated t-test).
4. **Multiple testing:** Benjamini-Hochberg.
5. **Cut-off:** adjusted p < 0.05 and |log2 fold change| >= 1.
6. **Enrichment:** over-representation analysis with gseapy (MSigDB Hallmark 2020, KEGG 2021, GO Biological Process 2023), with tested genes as background.

## 5. Results

### 5.1 Quality control

Calu-3 libraries contain about 7 to 29 million reads each.



[Library sizes](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/1_library_sizes.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/1_library_sizes.png))



PCA of the 500 most variable genes separates infected from mock samples along PC1 (92% of variance).



[PCA](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/2_pca.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/2_pca.png))

### 5.2 Differential expression

**1,833 genes** changed: **1,243 up-regulated** and **590 down-regulated**.



[Volcano plot](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/3_volcano.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/3_volcano.png))



[Heatmap of top 50 DEGs](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/4_heatmap_top50.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/4_heatmap_top50.png))

### 5.3 Top 20 DEGs (ranked by p-value)

| **Rank** | **Gene** | **log2FC** | **adj. p** |
| -------- | -------- | ---------- | ---------- |
| 1        | OAS2     | 4.88       | 3.24e-13   |
| 2        | IFIT3    | 4.94       | 3.24e-13   |
| 3        | IFIT1    | 4.56       | 3.24e-13   |
| 4        | IFIT2    | 5.37       | 3.24e-13   |
| 5        | IL1A     | 5.25       | 5.05e-13   |
| 6        | RSAD2    | 5.13       | 5.05e-13   |
| 7        | MX1      | 3.89       | 9.07e-13   |
| 8        | PPP1R15A | 3.92       | 9.07e-13   |
| 9        | IL6      | 6.09       | 1.03e-12   |
| 10       | NFKBIA   | 4.10       | 1.21e-12   |
| 11       | MX2      | 5.42       | 1.28e-12   |
| 12       | IFIH1    | 4.06       | 1.36e-12   |
| 13       | TNFAIP3  | 5.35       | 1.36e-12   |
| 14       | CCL20    | 3.99       | 1.65e-12   |
| 15       | ATF3     | 5.02       | 1.65e-12   |
| 16       | TXNIP    | 3.44       | 1.80e-12   |
| 17       | ICAM1    | 3.68       | 1.80e-12   |
| 18       | CXCL3    | 3.08       | 2.34e-12   |
| 19       | IL1B     | 4.23       | 2.61e-12   |
| 20       | GBP1     | 4.13       | 2.61e-12   |

### 5.4 Pathways enriched among up-regulated genes

[Up pathways](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/5_enrichment_up.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/5_enrichment_up.png))

| **Pathway**                                      | **Genes in overlap** | **adj. p** |
| ------------------------------------------------ | -------------------- | ---------- |
| TNF-alpha Signaling via NF-kB                    | 126 of 186           | 5.4e-80    |
| Interferon Gamma Response                        | 111 of 178           | 1.1e-64    |
| Interferon Alpha Response                        | 71 of 93             | 6.9e-51    |
| Inflammatory Response                            | 76 of 144            | 4.3e-37    |
| Cytokine-cytokine receptor interaction           | 59 of 118            | 9.1e-26    |
| Defense Response To Virus (GO:0051607)           | 65 of 150            | 7.6e-23    |
| Defense Response To Symbiont (GO:0140546)        | 54 of 114            | 3.5e-21    |
| Cytokine-Mediated Signaling Pathway (GO:0019221) | 57 of 146            | 1.6e-17    |

### 5.5 Pathways enriched among down-regulated genes

[Down pathways](https://github.com/rumaisa-malik78/covid-transcriptomics/blob/main/figures/5_enrichment_down.png) ([image](https://github.com/rumaisa-malik78/covid-transcriptomics/raw/main/figures/5_enrichment_down.png))

| **Pathway**                                         | **Genes in overlap** | **adj. p** |
| --------------------------------------------------- | -------------------- | ---------- |
| E2F Targets                                         | 38 of 195            | 3.9e-12    |
| Cholesterol Homeostasis                             | 21 of 68             | 7.3e-11    |
| G2-M Checkpoint                                     | 27 of 188            | 4.7e-06    |
| Steroid biosynthesis                                | 9 of 17              | 5.7e-06    |
| Sterol Biosynthetic Process (GO:0016126)            | 11 of 26             | 2.3e-05    |
| Cholesterol Biosynthetic Process (GO:0006695)       | 10 of 23             | 2.7e-05    |
| Secondary Alcohol Biosynthetic Process (GO:1902653) | 10 of 23             | 2.7e-05    |
| Glyoxylate and dicarboxylate metabolism             | 9 of 26              | 2.5e-04    |

## 6. Biological interpretation

- **Antiviral response:** IFIT1/2/3, OAS2, MX1, MX2, RSAD2 and IFIH1 are strongly induced, and interferon response gene sets are enriched.
- **Inflammation:** TNF-alpha/NF-kB signalling is the top pathway; IL6, IL1A, IL1B, TNF, CXCL10 and CCL20 rise.
- **Cell cycle:** E2F targets, G2-M checkpoint and DNA replication genes fall, suggesting slower proliferation.
- **Lipid metabolism:** cholesterol and sterol synthesis genes fall.

The interferon gamma gene set overlaps heavily with the alpha set, so it does not by itself show that interferon gamma is present.

## 7. Conclusion

SARS-CoV-2 infection of Calu-3 cells is associated with a strong antiviral and inflammatory expression programme, together with lower expression of cell-cycle and cholesterol synthesis genes.

## 8. Limitations

- One cancer-derived cell line and 3 samples per group.
- No laboratory or independent dataset validation.
- Enrichment shows over-representation, not proof of pathway activity.

## 9. Repository structure
```
analysis.py        full pipeline
requirements.txt   Python libraries
data/              raw counts
figures/           all plots
results/           DEG and enrichment tables

```

## 10. How to run
```
pip install -r requirements.txt
python analysis.py

```

Pathway enrichment needs internet access.

## Reference

Blanco-Melo D. et al. (2020). Imbalanced host response to SARS-CoV-2 drives development of COVID-19. *Cell*, 181, 1036-1045. 
