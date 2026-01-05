# Multi-sample transcriptomic analysis of COVID-19 Patients

This repository is based on reproducing a multi-tissue (swab, blood, tissue) COVID-19 transcriptomic meta-analysis using publicly available datasets, achieving ~80% concordance with published hub gene findings across human sample types. 
This was done by building and executing a standardized bioinformatics workflow utilizing DESeq2, RankProd and WGCNA.

## Data source
Publicly available datasets from NCBI Gene Expression Omnibus(GEO) were used. Their Accession IDs are given below.
### Blood
- GSE152418
- GSE163151 (blood cohort)
- GSE179627
- GSE196822

### Swabs (nasopharyngeal / upper airway)
- GSE152075
- GSE156063
- GSE163151 (swab cohort)
- GSE166530

### Tissue
**Bronchoalveolar lavage (BAL)**
- GSE190496

**Lung**
- GSE190496
- GSE208076

**Kidney**
- GSE202182

All datasets include raw or processed count matrices and accompanying sample metadata.

## Workflow
*Data Acquisition & Preprocessing* 
Download 10 GEO datasets → Filter low counts → VST normalization → Batch correction (SVA) → QC with PCA
*Differential Expression Analysis*
DESeq2 on individual datasets (|log2FC| > 2, padj < 0.05) → Generate volcano plots and DEG lists per dataset
*Meta-Analysis* 
RankProd rank combination across studies → Identify consistent DEGs by sample type (swab/blood/tissue) → Generate heatmaps
*Network Analysis* 
WGCNA co-expression modules → Identify hub genes (|GS| > 0.2, |MM| > 0.8) → STRING PPI networks
*Functional Enrichment* 
GO term & KEGG pathway analysis → Validate key hub genes

setup.R → data_download.R → control_vs_covid.R → deseq2.R → RankProd.R → WGCNA.R → hub_genes.R


## Reference
Khoo, L. Y., & Dhillon, S. K. (2025). Integrated multi-sample transcriptomic analysis of COVID-19 patients against controls using a bioinformatics pipeline. Scientific reports, 15(1), 19644. https://doi.org/10.1038/s41598-025-03640-1