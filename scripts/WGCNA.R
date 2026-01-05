# WGCNA ANALYSIS
# Co-expression network analysis and hub gene identification

# Install packages if needed
if (!require("WGCNA")) install.packages("WGCNA")
if (!require("limma")) BiocManager::install("limma")
if (!require("clusterProfiler")) BiocManager::install("clusterProfiler")
if (!require("org.Hs.eg.db")) BiocManager::install("org.Hs.eg.db")

library(WGCNA)
library(tidyverse)
library(dplyr)
library(limma)
library(impute)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DESeq2)

# Allow multi-threading
enableWGCNAThreads()

# Create directories
dir.create("results/wgcna", recursive = TRUE, showWarnings = FALSE)
dir.create("results/wgcna/swabs", showWarnings = FALSE)
dir.create("results/wgcna/blood", showWarnings = FALSE)
dir.create("results/wgcna/tissue", showWarnings = FALSE)

# Convert Ensembl IDs to gene symbols

convert_to_symbols <- function(vst_data, dataset_name) {
  gene_ids <- rownames(vst_data)
  
  if(sum(grepl("^ENSG", gene_ids)) > length(gene_ids) * 0.5) {
    print(paste("  Converting", dataset_name))
    
    id_map <- clusterProfiler::bitr(gene_ids,
                                    fromType = "ENSEMBL",
                                    toType = "SYMBOL",
                                    OrgDb = org.Hs.eg.db)
    
    vst_df <- vst_data[id_map$ENSEMBL, ] %>%
      as.data.frame() %>%
      mutate(SYMBOL = id_map$SYMBOL) %>%
      group_by(SYMBOL) %>%
      summarise(across(everything(), median, na.rm = TRUE)) %>%
      column_to_rownames("SYMBOL")
    
    return(vst_df)
  } else {
    return(vst_data)
  }
}

# Complete WGCNA analysis pipeline

run_complete_wgcna <- function(vst_files, dds_files, dataset_names,
                               sample_type, soft_power, min_module_size,
                               merge_threshold, output_dir, figure_name) {
  
  print(paste("# COMPLETE WGCNA ANALYSIS:", toupper(sample_type)))
  
  # Loading VST data and metadata
  print("\n Loading VST data ")
  
  vst_list <- list()
  meta_list <- list()
  
  for(i in 1:length(vst_files)) {
    vst_list[[i]] <- read.table(vst_files[i], header = TRUE, row.names = 1, check.names = FALSE)
    dds <- readRDS(dds_files[i])
    meta_list[[i]] <- as.data.frame(colData(dds))
    
    print(paste("VST", i, ":", nrow(vst_list[[i]]), "genes x", ncol(vst_list[[i]]), "samples"))
  }
  
  # Convert to gene symbols
  print("\n Converting to gene symbols ")
  
  vst_sym_list <- lapply(1:length(vst_list), function(i) {
    convert_to_symbols(vst_list[[i]], dataset_names[i])
  })
  
  # Merge datasets
  print("\n Merging datasets ")
  
  vst_dfs <- lapply(vst_sym_list, function(x) x %>% rownames_to_column("SYMBOL"))
  
  merged_data <- vst_dfs[[1]]
  for(i in 2:length(vst_dfs)) {
    merged_data <- inner_join(merged_data, vst_dfs[[i]], by = "SYMBOL")
  }
  
  merged_data <- merged_data %>% column_to_rownames("SYMBOL")
  
  print(paste("Common genes:", nrow(merged_data)))
  
  merged_t <- as.data.frame(t(merged_data))
  print(paste("Matrix:", nrow(merged_t), "samples x", ncol(merged_t), "genes"))
  
  # Create trait data from metadata
  print("\n Creating trait data ")
  
  all_conditions <- do.call(c, lapply(meta_list, function(m) m$condition))
  
  traits <- data.frame(
    COVID = as.numeric(all_conditions == "positive" | all_conditions == "COVID")
  )
  rownames(traits) <- rownames(merged_t)
  
  print(table(traits$COVID))
  
  # Batch correction
  print("\n Batch correction ")
  
  batch <- rep(1:length(vst_list), sapply(vst_list, ncol))
  
  corrected <- removeBatchEffect(t(merged_t), batch = batch)
  corrected_df <- as.data.frame(t(corrected))
  
  gsg <- goodSamplesGenes(corrected_df, verbose = 3)
  
  # WGCNA Network
  print("\n Building network ")
  print(paste("  Soft power:", soft_power))
  print(paste("  Min module size:", min_module_size))
  print(paste("  Merge threshold:", merge_threshold))
  
  temp_cor <- cor
  cor <- WGCNA::cor
  
  netwk <- blockwiseModules(corrected_df,
                            checkMissingData = TRUE,
                            power = soft_power,
                            networkType = "signed",
                            minModuleSize = min_module_size,
                            maxBlockSize = 15000,
                            deepSplit = 2,
                            pamRespectsDendro = FALSE,
                            reassignThreshold = 0,
                            mergeCutHeight = merge_threshold,
                            numericLabels = FALSE,
                            verbose = 3)
  
  cor <- temp_cor
  
  print(table(netwk$colors))
  
  # Module-Trait Correlation
  print("\n=== Module-trait correlation ===")
  
  mergedColors <- netwk$colors
  MEs <- moduleEigengenes(corrected_df, mergedColors)$eigengenes
  MEs0 <- orderMEs(MEs)
  
  nSamples <- nrow(corrected_df)
  moduleTraitCor <- cor(MEs0, traits, use = "p")
  moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)
  
  print("\nModule correlations:")
  print(data.frame(Module = rownames(moduleTraitCor),
                   Cor = round(moduleTraitCor[,1], 3),
                   P = signif(moduleTraitPvalue[,1], 3)))
  
  # Create heatmap
  print("\n=== Creating heatmap ===")
  
  pdf(paste0(output_dir, "/", figure_name, "_module_trait_heatmap.pdf"), 
      width = 5, height = 7)
  
  textMatrix <- paste(signif(moduleTraitCor, 2), "\n(", 
                      signif(moduleTraitPvalue, 1), ")", sep = "")
  dim(textMatrix) <- dim(moduleTraitCor)
  
  module_names <- gsub("ME", "", names(MEs0))
  
  par(mar = c(5, 10, 3, 2))
  
  labeledHeatmap(Matrix = moduleTraitCor,
                 xLabels = "COVID-19",
                 yLabels = names(MEs0),
                 colorLabels = FALSE,
                 colors = blueWhiteRed(50),
                 textMatrix = textMatrix,
                 cex.text = 0.5,
                 zlim = c(-1, 1),
                 main = paste("Module-trait relationships of", sample_type, "samples"),
                 RowSideColors = module_names)
  
  dev.off()
  
  # Save complete results
  save(corrected_df, mergedColors, MEs0, moduleTraitCor, moduleTraitPvalue, 
       netwk, traits, 
       file = paste0(output_dir, "/", sample_type, "_wgcna_complete.RData"))
  
  # Report significant modules
  sig_modules <- names(MEs0)[which(moduleTraitPvalue < 0.05)]
  
  print(paste("\n✓✓✓", toupper(sample_type), "WGCNA COMPLETE! ✓✓✓"))
  print(paste("Significant modules:", length(sig_modules)))
  if(length(sig_modules) > 0) print(sig_modules)
  
  return(list(
    corrected_df = corrected_df,
    mergedColors = mergedColors,
    MEs = MEs0,
    moduleTraitCor = moduleTraitCor,
    moduleTraitPvalue = moduleTraitPvalue,
    netwk = netwk,
    traits = traits,
    sig_modules = sig_modules
  ))
}

# RUN WGCNA FOR ALL SAMPLE TYPES

# SWAB WGCNA
swab_wgcna <- run_complete_wgcna(
  vst_files = c("results/deseq2/swabs/GSE152075_vst.txt",
                "results/deseq2/swabs/GSE156063_vst.txt",
                "results/deseq2/swabs/GSE163151a_vst.txt",
                "results/deseq2/swabs/GSE166530_vst.txt"),
  dds_files = c("results/deseq2/swabs/GSE152075_dds.rds",
                "results/deseq2/swabs/GSE156063_dds.rds",
                "results/deseq2/swabs/GSE163151a_dds.rds",
                "results/deseq2/swabs/GSE166530_dds.rds"),
  dataset_names = c("GSE152075", "GSE156063", "GSE163151a", "GSE166530"),
  sample_type = "swabs",
  soft_power = 15,
  min_module_size = 15,
  merge_threshold = 0.15,
  output_dir = "results/wgcna/swabs",
  figure_name = "Figure6a"
)

# BLOOD WGCNA
blood_wgcna <- run_complete_wgcna(
  vst_files = c("results/deseq2/blood/GSE152418_vst.txt",
                "results/deseq2/blood/GSE163151b_vst.txt",
                "results/deseq2/blood/GSE179627_vst.txt",
                "results/deseq2/blood/GSE196822_vst.txt"),
  dds_files = c("results/deseq2/blood/GSE152418_dds.rds",
                "results/deseq2/blood/GSE163151b_dds.rds",
                "results/deseq2/blood/GSE179627_dds.rds",
                "results/deseq2/blood/GSE196822_dds.rds"),
  dataset_names = c("GSE152418", "GSE163151b", "GSE179627", "GSE196822"),
  sample_type = "blood",
  soft_power = 10,
  min_module_size = 30,
  merge_threshold = 0.25,
  output_dir = "results/wgcna/blood",
  figure_name = "Figure6b"
)

# TISSUE WGCNA
tissue_wgcna <- run_complete_wgcna(
  vst_files = c("results/deseq2/tissue/GSE190496a_vst.txt",
                "results/deseq2/tissue/GSE190496b_vst.txt",
                "results/deseq2/tissue/GSE202182_vst.txt",
                "results/deseq2/tissue/GSE208076_vst.txt"),
  dds_files = c("results/deseq2/tissue/GSE190496a_dds.rds",
                "results/deseq2/tissue/GSE190496b_dds.rds",
                "results/deseq2/tissue/GSE202182_dds.rds",
                "results/deseq2/tissue/GSE208076_dds.rds"),
  dataset_names = c("GSE190496a", "GSE190496b", "GSE202182", "GSE208076"),
  sample_type = "tissue",
  soft_power = 13, # Tissue uses power 13 per paper
  min_module_size = 30,
  merge_threshold = 0.35,
  output_dir = "results/wgcna/tissue",
  figure_name = "Figure6c"
)

# SUMMARY

print(" ALL WGCNA ANALYSES COMPLETE! ")
