# DESEQ2 DIFFERENTIAL EXPRESSION ANALYSIS

library(DESeq2)
library(ggplot2)
library(limma)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(ggVennDiagram)
library(patchwork)

# Create output directories
dir.create("results/deseq2/swabs", recursive = TRUE, showWarnings = FALSE)
dir.create("results/deseq2/blood", recursive = TRUE, showWarnings = FALSE)
dir.create("results/deseq2/tissue", recursive = TRUE, showWarnings = FALSE)
dir.create("results/venn_diagrams", recursive = TRUE, showWarnings = FALSE)


run_deseq2 <- function(counts_file, metadata_file, output_prefix,
                                disease_col, covid_values, control_values,
                                batch_col = NULL, dataset_name, use_disease_from_title = FALSE) {
  
  print(paste("# Analyzing:", dataset_name))

  # Load data
  count <- readRDS(counts_file)
  count <- as.data.frame(count)
  meta <- read.csv(metadata_file, row.names = 1)
  meta <- as.data.frame(meta)
  
  print(paste("Loaded counts:", nrow(count), "genes x", ncol(count), "samples"))
  print(paste("Loaded metadata:", nrow(meta), "samples"))
  
  # Setup conditions
  if (use_disease_from_title && "disease_from_title" %in% colnames(meta)) {
    meta$condition <- meta$disease_from_title
    meta$condition[meta$condition %in% covid_values] <- "positive"
    meta$condition[meta$condition %in% control_values] <- "negative"
  } else {
    meta$condition <- ifelse(meta[[disease_col]] %in% covid_values, "positive", "negative")
  }
  
  meta$condition <- factor(meta$condition, levels = c("negative", "positive"))
  meta <- subset(meta, condition %in% c("positive", "negative"))
  
  print("Condition distribution:")
  print(table(meta$condition))
  
  # Match samples
  common_samples <- intersect(colnames(count), rownames(meta))
  if (length(common_samples) == 0) {
    print("ERROR: No matching samples!")
    return(NULL)
  }
  
  count <- count[, common_samples]
  meta <- meta[common_samples, , drop = FALSE]
  print(paste("Matched samples:", ncol(count)))
  
  # Handle NA values and ensure numeric matrix
  count <- count[complete.cases(count), ]
  count_matrix <- as.matrix(count)
  
  # Convert character to numeric if needed
  if (is.character(count_matrix)) {
    count_matrix <- apply(count_matrix, 2, as.numeric)
    rownames(count_matrix) <- rownames(count)
  } else {
    mode(count_matrix) <- "numeric"
  }
  
  count_matrix <- round(count_matrix)
  count_matrix[is.na(count_matrix)] <- 0
  
  # Remove viral genes
  viral_genes <- grep("^SARS|^CoV-2|^NC_045512|spike.*CoV|^ORF1ab|^nsp[0-9]", 
                      rownames(count_matrix), ignore.case = TRUE, value = TRUE)
  if (length(viral_genes) > 0) {
    print(paste("Removing", length(viral_genes), "viral genes"))
    count_matrix <- count_matrix[!rownames(count_matrix) %in% viral_genes, ]
  }
  
  print(paste("Clean genes:", nrow(count_matrix)))
  
  # Create DESeq2 dataset
  if (!is.null(batch_col) && batch_col %in% colnames(meta)) {
    print(paste("Using batch correction:", batch_col))
    meta[[batch_col]] <- factor(meta[[batch_col]])
    dds <- DESeqDataSetFromMatrix(count_matrix, meta, 
                                  as.formula(paste("~", batch_col, "+ condition")))
  } else {
    dds <- DESeqDataSetFromMatrix(count_matrix, meta, ~ condition)
  }
  
  # Filter low count genes
  min_samples <- min(table(meta$condition))
  print(paste("Filtering: genes with >= 10 counts in >=", min_samples, "samples"))
  keep <- rowSums(counts(dds) >= 10) >= min_samples
  dds <- dds[keep, ]
  print(paste("After filtering:", nrow(dds), "genes"))
  
  # Set reference level and run DESeq2
  dds$condition <- relevel(dds$condition, ref = "negative")
  print("Running DESeq2...")
  dds <- DESeq(dds)
  
  # VST transformation
  print("VST transformation...")
  vsd <- vst(dds, blind = FALSE)
  vsd_mat <- assay(vsd)
  
  # Batch correction
  if (!is.null(batch_col) && batch_col %in% colnames(meta)) {
    print("Removing batch effect...")
    vsd_mat <- limma::removeBatchEffect(vsd_mat, batch = dds[[batch_col]])
    assay(vsd) <- vsd_mat
  }
  
  write.table(vsd_mat, paste0(output_prefix, "_vst.txt"))
  
  # PCA plot
  pdf(paste0(output_prefix, "_pca.pdf"), width = 8, height = 6)
  print(plotPCA(vsd, intgroup = "condition") + 
          ggtitle(paste(dataset_name, "COVID vs healthy patients")))
  dev.off()
  
  # Get results
  print("Extracting results...")
  res <- results(dds, alpha = 0.05)
  res <- na.omit(res)
  res_df <- as.data.frame(res[order(res$padj), ])
  
  # Save original gene IDs BEFORE annotation
  original_gene_ids <- rownames(res_df)
  
  # Gene symbol conversion - SAFE version
  if (grepl("^ENSG", original_gene_ids[1])) {
    print("Converting ENSEMBL to gene symbols...")
    
    symbols <- tryCatch({
      suppressMessages(
        mapIds(org.Hs.eg.db, original_gene_ids, "SYMBOL", "ENSEMBL", multiVals = "first")
      )
    }, error = function(e) {
      print("  Symbol conversion failed, using ENSEMBL IDs")
      original_gene_ids
    })
    
    res_df$ENSEMBL <- original_gene_ids
    res_df$SYMBOL <- symbols
    res_df$SYMBOL[is.na(res_df$SYMBOL)] <- res_df$ENSEMBL[is.na(res_df$SYMBOL)]
    
    res_df <- res_df[, c("SYMBOL", "ENSEMBL", "baseMean", "log2FoldChange", 
                         "lfcSE", "stat", "pvalue", "padj")]
  } else {
    print("Gene IDs are already symbols")
    res_df$SYMBOL <- original_gene_ids
  }
  
  # DGE classification
  res_df$DGE <- "NO"
  res_df$DGE[res_df$log2FoldChange > 2 & res_df$padj < 0.05] <- "UP"
  res_df$DGE[res_df$log2FoldChange < -2 & res_df$padj < 0.05] <- "DOWN"
  
  # Get top genes BEFORE merging (use original IDs)
  top_up <- res_df[res_df$DGE == "UP", ]
  top_down <- res_df[res_df$DGE == "DOWN", ]
  
  print(paste("Upregulated:", nrow(top_up)))
  print(paste("Downregulated:", nrow(top_down)))
  
  if (nrow(top_up) > 0) {
    print("\nTop 5 Upregulated:")
    print(head(top_up[, c("SYMBOL", "log2FoldChange", "padj")], 5))
  }
  
  if (nrow(top_down) > 0) {
    print("\nTop 5 Downregulated:")
    print(head(top_down[, c("SYMBOL", "log2FoldChange", "padj")], 5))
  }
  
  # Save results
  write.table(res_df, paste0(output_prefix, "_res05.txt"), row.names = TRUE)
  write.csv(top_up, paste0(output_prefix, "_upregulated.csv"), row.names = TRUE)
  write.csv(top_down, paste0(output_prefix, "_downregulated.csv"), row.names = TRUE)
  
  # Volcano plot
  volcanoplot <- ggplot(res_df, aes(log2FoldChange, -log10(padj), col = DGE)) +
    geom_vline(xintercept = c(-2, 2), col = "gray", linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), col = "gray", linetype = "dashed") + 
    geom_point(size = 1.5) +
    scale_color_manual(values = c("blue", "black", "red"),
                       labels = c("Downregulated", "Not significant", "Upregulated")) +
    labs(color = 'Genes', 
         x = expression("log"[2]*"FC"), 
         y = expression("-log"[10]*"p-value")) + 
    ggtitle(paste(dataset_name, "COVID vs healthy patients")) +
    theme_bw()
  
  ggsave(paste0(output_prefix, "_volcanoplot.pdf"), volcanoplot, width = 8, height = 6)
  
  # Top 6 UPREGULATED gene counts
  if (nrow(top_up) > 0) {
    n_up <- min(nrow(top_up), 6)
    print(paste("Creating plots for", n_up, "upregulated genes..."))
    pdf(paste0(output_prefix, "_top6_upregulated_counts.pdf"), width = 10, height = 6)
    par(mfrow = c(2, 3))
    for (i in 1:n_up) {
      plotCounts(dds, gene = original_gene_ids[which(res_df$DGE == "UP")][i], 
                 intgroup = "condition", main = top_up$SYMBOL[i])
    }
    dev.off()
  }
  
  # Top 6 DOWNREGULATED gene counts
  if (nrow(top_down) > 0) {
    n_down <- min(nrow(top_down), 6)
    print(paste("Creating plots for", n_down, "downregulated genes..."))
    pdf(paste0(output_prefix, "_top6_downregulated_counts.pdf"), width = 10, height = 6)
    par(mfrow = c(2, 3))
    for (i in 1:n_down) {
      plotCounts(dds, gene = original_gene_ids[which(res_df$DGE == "DOWN")][i], 
                 intgroup = "condition", main = top_down$SYMBOL[i])
    }
    dev.off()
  }
  
  # Save DESeq2 objects
  saveRDS(dds, paste0(output_prefix, "_dds.rds"))
  saveRDS(vsd, paste0(output_prefix, "_vsd.rds"))
  saveRDS(res_df, paste0(output_prefix, "_results.rds"))
  
  print(paste("Complete:", dataset_name))
  
  return(res_df)
}

# SWAB DATASETS

print("\n##### SWAB DATASETS #####")

run_deseq2("data_matched/swabs/GSE152075_counts.rds",
                    "data_filtered/swabs/GSE152075_metadata.csv",
                    "results/deseq2/swabs/GSE152075",
                    "characteristics_ch1", 
                    "sars-cov-2 positivity: pos", 
                    "sars-cov-2 positivity: neg",
                    batch_col = "characteristics_ch1.4",
                    dataset_name = "GSE152075")

run_deseq2("data_matched/swabs/GSE156063_counts.rds",
                    "data_filtered/swabs/GSE156063_metadata.csv",
                    "results/deseq2/swabs/GSE156063",
                    "disease.state.ch1", 
                    "SC2", 
                    "no virus",
                    dataset_name = "GSE156063")

run_deseq2("data_matched/swabs/GSE163151a_counts.rds",
                    "data_filtered/swabs/GSE163151a_metadata.csv",
                    "results/deseq2/swabs/GSE163151a",
                    "disease.state.ch1", 
                    "COVID-19", 
                    "Donor control",
                    dataset_name = "GSE163151a")

run_deseq2("data_matched/swabs/GSE166530_counts.rds",
                    "data_filtered/swabs/GSE166530_metadata.csv",
                    "results/deseq2/swabs/GSE166530",
                    "subject.status.ch1", 
                    "COVID-19 Positive", 
                    "COVID-19 Negative",
                    dataset_name = "GSE166530")

# BLOOD DATASETS

print("\n##### BLOOD DATASETS #####")

run_deseq2("data_matched/blood/GSE152418_counts.rds",
                    "data_filtered/blood/GSE152418_metadata.csv",
                    "results/deseq2/blood/GSE152418",
                    "disease.state.ch1", 
                    c("COVID-19", "Convalescent"), 
                    "Healthy",
                    dataset_name = "GSE152418")

run_deseq2("data_matched/blood/GSE163151b_counts.rds",
                    "data_filtered/blood/GSE163151b_metadata.csv",
                    "results/deseq2/blood/GSE163151b",
                    "disease.state.ch1", 
                    "COVID-19", 
                    "Donor control",
                    dataset_name = "GSE163151b")

run_deseq2("data_matched/blood/GSE179627_counts.rds",
                    "data_filtered/blood/GSE179627_metadata.csv",
                    "results/deseq2/blood/GSE179627",
                    "characteristics_ch1.3",
                    c("immune response: asymptomatic", 
                      "immune response: re-detectable positive patients",
                      "immune response: recovering", 
                      "immune response: symptomatic"),
                    "immune response: uninfected",
                    dataset_name = "GSE179627")

run_deseq2("data_matched/blood/GSE196822_counts.rds",
                    "data_filtered/blood/GSE196822_metadata.csv",
                    "results/deseq2/blood/GSE196822",
                    "condition.ch1",
                    c("Asymptomatic Covid-19", "Mild Covid-19", 
                      "Moderate Covid-19", "Severe Covid-19"),
                    "Healthy",
                    batch_col = "characteristics_ch1.3",
                    dataset_name = "GSE196822")

# TISSUE DATASETS

print("\n#### TISSUE DATASETS ####")

run_deseq2("data_matched/tissue/lung/GSE190496a_counts.rds",
                    "data_filtered/tissue/lung/GSE190496a_metadata.csv",
                    "results/deseq2/tissue/GSE190496a",
                    "normal.vs.covid.19.ch1", 
                    "COVID-19", 
                    "Normal",
                    dataset_name = "GSE190496a")

run_deseq2("data_matched/tissue/bal/GSE190496b_counts.rds",
                    "data_filtered/tissue/bal/GSE190496b_metadata.csv",
                    "results/deseq2/tissue/GSE190496b",
                    "normal.vs.covid.19.ch1", 
                    "COVID-19", 
                    "Normal",
                    dataset_name = "GSE190496b")

run_deseq2("data_matched/tissue/kidney/GSE202182_counts.rds",
                    "data_filtered/tissue/kidney/GSE202182_metadata.csv",
                    "results/deseq2/tissue/GSE202182",
                    "disease_from_title", 
                    "COVID-19", 
                    "Healthy Kidney",
                    use_disease_from_title = TRUE,
                    dataset_name = "GSE202182")

run_deseq2("data_matched/tissue/lung/GSE208076_counts.rds",
                    "data_filtered/tissue/lung/GSE208076_metadata.csv",
                    "results/deseq2/tissue/GSE208076",
                    "disease.state.ch1", 
                    "Covid-19", 
                    "normal",
                    dataset_name = "GSE208076")

# VENN DIAGRAMS

print("\n#### CREATING VENN DIAGRAMS ####")

# Helper function to get DEG lists
get_deg_list <- function(result_file) {
  if (!file.exists(result_file)) return(character(0))
  res <- readRDS(result_file)
  degs <- res[res$DGE %in% c("UP", "DOWN"), ]
  return(degs$SYMBOL)
}

# Swab DEGs
swab_degs <- list(
  GSE152075 = get_deg_list("results/deseq2/swabs/GSE152075_results.rds"),
  GSE156063 = get_deg_list("results/deseq2/swabs/GSE156063_results.rds"),
  GSE163151a = get_deg_list("results/deseq2/swabs/GSE163151a_results.rds"),
  GSE166530 = get_deg_list("results/deseq2/swabs/GSE166530_results.rds")
)

# Blood DEGs
blood_degs <- list(
  GSE152418 = get_deg_list("results/deseq2/blood/GSE152418_results.rds"),
  GSE163151b = get_deg_list("results/deseq2/blood/GSE163151b_results.rds"),
  GSE179627 = get_deg_list("results/deseq2/blood/GSE179627_results.rds"),
  GSE196822 = get_deg_list("results/deseq2/blood/GSE196822_results.rds")
)

# Tissue DEGs
tissue_degs <- list(
  GSE190496a = get_deg_list("results/deseq2/tissue/GSE190496a_results.rds"),
  GSE190496b = get_deg_list("results/deseq2/tissue/GSE190496b_results.rds"),
  GSE202182 = get_deg_list("results/deseq2/tissue/GSE202182_results.rds"),
  GSE208076 = get_deg_list("results/deseq2/tissue/GSE208076_results.rds")
)

# Individual Venn diagrams
venn_swab <- ggVennDiagram(swab_degs, label = "count", label_alpha = 0) +
  scale_fill_gradient(low = "#08519c", high = "#9ecae1") +
  labs(title = "a    Venn diagram of swab samples") +
  theme(plot.title = element_text(hjust = 0, size = 12, face = "bold"),
        legend.position = "right")

venn_blood <- ggVennDiagram(blood_degs, label = "count", label_alpha = 0) +
  scale_fill_gradient(low = "#08519c", high = "#9ecae1") +
  labs(title = "b    Venn diagram of blood samples") +
  theme(plot.title = element_text(hjust = 0, size = 12, face = "bold"),
        legend.position = "right")

venn_tissue <- ggVennDiagram(tissue_degs, label = "count", label_alpha = 0) +
  scale_fill_gradient(low = "#08519c", high = "#9ecae1") +
  labs(title = "c    Venn diagram of tissue samples") +
  theme(plot.title = element_text(hjust = 0, size = 12, face = "bold"),
        legend.position = "right")

# Combine into single figure
combined_venn <- venn_swab / venn_blood / venn_tissue +
  plot_annotation(title = 'Fig. 2 - Venn diagrams of DEGs identified via DGE analysis',
                  theme = theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold")))

# Save combined figure
ggsave("results/venn_diagrams/Figure2_combined_venn_diagrams.pdf", 
       combined_venn, width = 10, height = 18)

ggsave("results/venn_diagrams/Figure2_combined_venn_diagrams.png", 
       combined_venn, width = 10, height = 18, dpi = 300)

# Print summary
print("\n==== SUMMARY ====")
print("Swab DEGs:")
print(sapply(swab_degs, length))
print("\nBlood DEGs:")
print(sapply(blood_degs, length))
print("\nTissue DEGs:")
print(sapply(tissue_degs, length))

print("# ALL ANALYSES COMPLETE!")