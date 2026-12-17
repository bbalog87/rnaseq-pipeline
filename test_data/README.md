# Test data

Public RNA-Seq count tables used by the examples (`config/`), the test suite and the validation. Raw read counts as deposited, prepared as described below. For testing the software; the QC example is partly simulated and not for biological interpretation.

| File | Content | MD5 |
|---|---|---|
| `GSE87340_LUAD_paired_counts.tsv.gz` | 22,558 genes (symbols) x 54 samples: 27 lung adenocarcinoma tumour and adjacent normal pairs | `85602cb97466925deb047bfb3b2b489d` |
| `GSE87340_LUAD_paired_samples.csv` | One row per sample: patient, tissue, cell type, sex, age, stage, grade, follow-up | `f1536fefa229363abb74411595759ea1` |
| `GSE81089_NSCLC_counts.tsv.gz` | 63,151 Ensembl genes x 218 samples: 199 non-small cell lung cancer tumours and 19 matched normal lung | `a592f37123ab144ec1c58c75ae31e275` |
| `GSE81089_NSCLC_samples.csv` | One row per sample: tissue, histology, stage, sex, age, smoking, WHO performance status, tumour cell content, survival | `21dd219b1af4b5796304f3658d9199a5` |
| `GSE81089_gene_annotation.csv` | Ensembl gene ID, symbol, biotype, chromosome (Ensembl BioMart) | `57ee37bf97ddd125030119ba0917e6c8` |
| `qc_example_counts.tsv.gz` | 22,558 genes x 21 samples derived from GSE87340, with a simulated batch effect | `5b2769203a6a125b3c80ba6a1574b1ca` |
| `qc_example_samples.csv` | One row per sample: patient, tissue, sex, age, extraction batch (B1, B2) | `9d956ead6874ab13a05caa9821caaf0a` |

## Sources and preparation

**GSE87340** (NCBI GEO; PubMed 24894543, 28057009). 27 lung adenocarcinoma patients, tumour and adjacent normal tissue. 840 empty trailing rows of the depositor's table were removed. Sample suffixes: `A` = tumour, `B` (and `C` for Lu1321) = normal.

**GSE81089** (NCBI GEO; PubMed 29282718). Fresh frozen tumours of NSCLC patients operated 2006 to 2010 in Uppsala, with 19 paired normal lung tissues. From the depositor's count table, the non-gene row `TC%` was moved to the sample sheet as `tc_percent`, and columns `L608T_2122` and `L771T_1` were renamed `L608T` and `L771T`, as the series description says they belong to those samples. Counts unchanged. Clinical codes were translated with the key in the series description. Gene symbols are from the current Ensembl release (BioMart); 12,229 of the 63,151 gene IDs are no longer in Ensembl and have no symbol.

**QC example** (derived from GSE87340). Tumour and normal samples of 12 patients. A batch label was assigned (batch B2: 8 tumours and 2 normals, so batch is partly confounded with tissue) and a batch effect was simulated on 3,000 genes in batch B2 (log2 shift drawn from N(0, 1.3) per gene). Three samples were left out (both copies of a duplicated normal library, and one tumour library at very low depth), so the file holds 21 samples, and a paired analysis uses the 18 samples of the 9 complete pairs. The data test the paired design with a batch covariate (`config/example_qc.yaml`).
