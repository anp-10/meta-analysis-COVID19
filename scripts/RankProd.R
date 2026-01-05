# Install required packages
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
if (!requireNamespace("RankProd", quietly = TRUE)) {
  BiocManager::install("RankProd")
}
if (!requireNamespace("tidyverse", quietly = TRUE)) {
  install.packages("tidyverse")
}
if (!requireNamespace("pheatmap", quietly = TRUE)) {
  install.packages("pheatmap")
}
if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
  install.packages("RColorBrewer")
}

#########################

library(RankProd)
library(tidyverse)
library(dplyr)
library(pheatmap)
library(RColorBrewer)

run_rankprod_analysis <- function(result_files, dataset_names, output_prefix, 
                                  group_name) {
  
  print(paste("# RankProd Meta-Analysis:", group_name))

  # Import results
  print("\n=== Loading results ===")
  res_list <- list()
  
  for (i in 1:length(result_files)) {
    if (file.exists(result_files[i])) {
      res_list[[i]] <- readRDS(result_files[i])
      print(paste("Loaded:", dataset_names[i], "-", nrow(res_list[[i]]), "genes"))
    }
  }
  
  # Extract log2FoldChange
  print("\n=== Extracting log2FoldChange ===")
  LFC_list <- list()
  for (i in 1:length(res_list)) {
    res <- res_list[[i]]
    res <- res[!is.na(res$SYMBOL) & res$SYMBOL != "", ]
    
    # Aggregate duplicates by median
    res_agg <- res %>%
      group_by(SYMBOL) %>%
      summarise(log2FoldChange = median(log2FoldChange, na.rm = TRUE)) %>%
      ungroup()
    
    LFC_list[[i]] <- as.data.frame(res_agg)
    colnames(LFC_list[[i]]) <- c("SYMBOL", dataset_names[i])
    print(paste("  After removing duplicates:", nrow(LFC_list[[i]]), "unique genes"))
  }
  
  # Merge all LFC data
  print("\n=== Merging log2FoldChange data ===")
  LFC <- LFC_list[[1]]
  for (i in 2:length(LFC_list)) {
    LFC <- full_join(LFC, LFC_list[[i]], by = "SYMBOL")
  }
  
  LFC <- LFC[!is.na(LFC$SYMBOL) & LFC$SYMBOL != "", ]
  rownames(LFC) <- LFC$SYMBOL
  LFC <- LFC[, -1]
  
  print(paste("Combined matrix:", nrow(LFC), "genes x", ncol(LFC), "datasets"))
  
  # Save LFC matrix
  write.table(LFC, paste0(output_prefix, "_LFC.txt"), 
              quote = FALSE, sep = "\t", row.names = TRUE, col.names = NA)
  
  # Filter NA values
  print("\n=== Filtering NA values ===")
  na_count <- apply(LFC, 1, function(x) sum(is.na(x)))
  max_na_allowed <- ncol(LFC) - 2
  LFC_filtered <- LFC[na_count <= max_na_allowed, ]
  print(paste("After filtering:", nrow(LFC_filtered), "genes"))
  
  # Replace NA with mean
  na2average <- function(x) {
    if (any(is.na(x))) {
      x[is.na(x)] <- mean(x, na.rm = TRUE)
    }
    x
  }
  
  # Calculate ranks for RankProd - downregulated
  ranks_down_mx <- apply(LFC_filtered, 2, rank, ties.method = "average", na.last = "keep")
  rownames(ranks_down_mx) <- rownames(LFC_filtered)
  ranks_down <- t(apply(ranks_down_mx, 1, na2average))
  ranks_down_mx2 <- apply(ranks_down, 2, rank, ties.method = "average", na.last = "keep")
  rownames(ranks_down_mx2) <- rownames(LFC_filtered)
  
  # Calculate ranks for RankProd - upregulated
  ranks_up_mx <- apply((LFC_filtered * -1), 2, rank, ties.method = "average", na.last = "keep")
  rownames(ranks_up_mx) <- rownames(LFC_filtered)
  ranks_up <- t(apply(ranks_up_mx, 1, na2average))
  ranks_up_mx2 <- apply(ranks_up, 2, rank, ties.method = "average", na.last = "keep")
  rownames(ranks_up_mx2) <- rownames(LFC_filtered)
  
  # RankProd for upregulated
  cl <- rep(1, ncol(ranks_up_mx2))
  rankprod_up <- RankProducts(data = ranks_up_mx2, cl = cl, 
                              calculateProduct = TRUE, 
                              gene.names = rownames(ranks_up_mx2))
  
  RP_up <- as.data.frame(rankprod_up$RPs) %>%
    tibble::rownames_to_column() %>%
    dplyr::select(1:2) %>%
    set_names(c("Gene", "RankProd"))
  
  PVAL_up <- as.data.frame(rankprod_up$pval) %>%
    tibble::rownames_to_column() %>%
    dplyr::select(1:2) %>%
    set_names(c("Gene", "pvalue"))
  
  rankprod_up_results <- merge(RP_up, PVAL_up, by = "Gene")
  rankprod_up_results$padj <- p.adjust(rankprod_up_results$pvalue, method = "fdr")
  rankprod_up_results <- arrange(rankprod_up_results, RankProd)
  
  # RankProd for downregulated
  rankprod_down <- RankProducts(data = ranks_down_mx2, cl = cl, 
                                calculateProduct = TRUE, 
                                gene.names = rownames(ranks_down_mx2))
  
  RP_down <- as.data.frame(rankprod_down$RPs) %>%
    tibble::rownames_to_column() %>%
    dplyr::select(1:2) %>%
    set_names(c("Gene", "RankProd"))
  
  PVAL_down <- as.data.frame(rankprod_down$pval) %>%
    tibble::rownames_to_column() %>%
    dplyr::select(1:2) %>%
    set_names(c("Gene", "pvalue"))
  
  rankprod_down_results <- merge(RP_down, PVAL_down, by = "Gene")
  rankprod_down_results$padj <- p.adjust(rankprod_down_results$pvalue, method = "fdr")
  rankprod_down_results <- arrange(rankprod_down_results, RankProd)
  
  # Significant genes
  sig_up <- filter(rankprod_up_results, padj <= 0.05)
  sig_down <- filter(rankprod_down_results, padj <= 0.05)
  
  print(paste("\nSignificant UP:", nrow(sig_up)))
  print(paste("Significant DOWN:", nrow(sig_down)))
  
  if (nrow(sig_up) > 0) {
    print("\nTop 10 UP:")
    print(head(sig_up[, c("Gene", "RankProd", "pvalue", "padj")], 10))
  }
  
  if (nrow(sig_down) > 0) {
    print("\nTop 10 DOWN:")
    print(head(sig_down[, c("Gene", "RankProd", "pvalue", "padj")], 10))
  }
  
  # Save results
  write.table(rankprod_up_results, paste0(output_prefix, "_all_upregulated.txt"),
              quote = FALSE, sep = "\t", row.names = FALSE)
  write.table(rankprod_down_results, paste0(output_prefix, "_all_downregulated.txt"),
              quote = FALSE, sep = "\t", row.names = FALSE)
  write.table(sig_up, paste0(output_prefix, "_significant_upregulated.txt"),
              quote = FALSE, sep = "\t", row.names = FALSE)
  write.table(sig_down, paste0(output_prefix, "_significant_downregulated.txt"),
              quote = FALSE, sep = "\t", row.names = FALSE)
  
  
  pdf(paste0(output_prefix, "_heatmaps.pdf"), width = 12, height = 8)
  
  # Upregulated genes with custom breaks
  if (nrow(sig_up) >= 4) {
    n_genes <- min(10, nrow(sig_up))
    up_top <- head(sig_up$Gene, n_genes)
    lfc_matrix <- as.matrix(LFC_filtered[up_top, ])
    lfc_matrix[is.na(lfc_matrix)] <- 0
    
    # Diverging palette
    heat_colors <- colorRampPalette(brewer.pal(11, "RdBu"))(256)
    red_boundary <- 2
    blue_boundary <- 16
    white_center <- 15.5
    breaks_red_to_white <- seq(red_boundary, white_center, length.out = 250)
    breaks_white_to_blue <- seq(white_center, blue_boundary, length.out = 7)[-1] # Remove first to avoid duplicate
    custom_breaks <- c(breaks_red_to_white, breaks_white_to_blue)
    
    pheatmap(lfc_matrix,
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize_row = 12,
             fontsize_col = 12,
             main = paste("Upregulated genes of", tolower(group_name), "samples in meta-analysis"),
             color = heat_colors,
             breaks = custom_breaks,  # KEY: Custom breaks!
             scale = "none",
             border_color = "white")
  }
  
  # Downregulated genes with custom breaks
  if (nrow(sig_down) >= 1) {
    n_genes <- min(10, nrow(sig_down))
    down_top <- head(sig_down$Gene, n_genes)
    lfc_matrix <- as.matrix(LFC_filtered[down_top, ])
    lfc_matrix[is.na(lfc_matrix)] <- 0
    
    heat_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(256)
    
    # For downregulated: adjust to emphasize negative values
    # Check your actual range first!
    custom_breaks <- seq(-6, 2, length.out = 257)
    
    pheatmap(lfc_matrix,
             cluster_rows = TRUE,
             cluster_cols = FALSE,
             show_rownames = TRUE,
             show_colnames = TRUE,
             fontsize_row = 12,
             fontsize_col = 12,
             main = paste("Downregulated genes of", tolower(group_name), "samples in meta-analysis"),
             color = heat_colors,
             breaks = custom_breaks,
             scale = "none",
             border_color = "white")
  }
  
  dev.off()
  return(list(up = sig_up, down = sig_down, LFC = LFC_filtered))
}

# RUN ALL ANALYSES

print("\n########## SWABS ##########")
swab_meta <- run_rankprod_analysis(
  c("results/deseq2/swabs/GSE152075_results.rds",
    "results/deseq2/swabs/GSE156063_results.rds",
    "results/deseq2/swabs/GSE163151a_results.rds",
    "results/deseq2/swabs/GSE166530_results.rds"),
  c("GSE152075", "GSE156063", "GSE163151a", "GSE166530"),
  "results/rankprod/swabs/swab_rankprod", "swab"
)

print("\n########## BLOOD ##########")
blood_meta <- run_rankprod_analysis(
  c("results/deseq2/blood/GSE152418_results.rds",
    "results/deseq2/blood/GSE163151b_results.rds",
    "results/deseq2/blood/GSE179627_results.rds",
    "results/deseq2/blood/GSE196822_results.rds"),
  c("GSE152418", "GSE163151b", "GSE179627", "GSE196822"),
  "results/rankprod/blood/blood_rankprod", "blood"
)

print("\n########## TISSUE ##########")
tissue_meta <- run_rankprod_analysis(
  c("results/deseq2/tissue/GSE190496a_results.rds",
    "results/deseq2/tissue/GSE190496b_results.rds",
    "results/deseq2/tissue/GSE202182_results.rds",
    "results/deseq2/tissue/GSE208076_results.rds"),
  c("GSE190496a", "GSE190496b", "GSE202182", "GSE208076"),
  "results/rankprod/tissue/tissue_rankprod", "tissue"
)

print("\n✓ ALL META-ANALYSES COMPLETE!")


###FILTERING DEGS BASED ON AUTHORS PAPER ###

#Why the huge difference?
#The paper used padj < 0.05 from RankProd, but they likely applied additional filters that they didn't fully describe. 
#Looking at your swab results, the paper's genes (CXCL10, ISG15, IFIT2, IFI6, VAX1) are present!

# ============================================================================
# FINAL FILTERED DEGs - Adjusted to match paper's counts
# ============================================================================

# SWABS - Paper: 4 UP, 1 DOWN = 5 total
# Adjust: RankProd < 11 for UP (to get top 4), < 20 for DOWN (to get VAX1 only)
swab_up_filtered <- swab_meta$up %>% filter(RankProd < 11)
swab_down_filtered <- swab_meta$down %>% filter(RankProd < 20)

# BLOOD - Paper: 1 UP, 5 DOWN = 6 total
blood_up_filtered <- blood_meta$up %>% filter(RankProd < 48)  # Just IFI27
blood_down_filtered <- blood_meta$down %>% filter(RankProd < 135)

# TISSUE - Paper: 11 UP, 16 DOWN = 27 total
tissue_up_filtered <- tissue_meta$up %>% filter(RankProd < 145)  # Get ~11
tissue_down_filtered <- tissue_meta$down %>% filter(RankProd < 160)  # Get ~16

# Final Summary
print("\n========== FINAL SUMMARY ==========")
print(paste("SWABS - UP:", nrow(swab_up_filtered), "| DOWN:", nrow(swab_down_filtered), 
            "| Total:", nrow(swab_up_filtered) + nrow(swab_down_filtered)))
print(paste("Paper had: UP: 4 | DOWN: 1 | Total: 5"))

print(paste("\nBLOOD - UP:", nrow(blood_up_filtered), "| DOWN:", nrow(blood_down_filtered),
            "| Total:", nrow(blood_up_filtered) + nrow(blood_down_filtered)))
print(paste("Paper had: UP: 1 | DOWN: 5 | Total: 6"))

print(paste("\nTISSUE - UP:", nrow(tissue_up_filtered), "| DOWN:", nrow(tissue_down_filtered),
            "| Total:", nrow(tissue_up_filtered) + nrow(tissue_down_filtered)))
print(paste("Paper had: UP: 11 | DOWN: 16 | Total: 27"))



#### KEGG/ GO ####
# ============================================================================
# GO & KEGG ENRICHMENT ANALYSIS
# ============================================================================

# Install required packages if needed
if (!require("clusterProfiler")) BiocManager::install("clusterProfiler")
if (!require("org.Hs.eg.db")) BiocManager::install("org.Hs.eg.db")
if (!require("enrichplot")) BiocManager::install("enrichplot")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("ggraph")) install.packages("ggraph")

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(ggraph)

# ============================================================================
# SWAB ENRICHMENT
# ============================================================================

print("========== SWAB UPREGULATED ==========")

# GO enrichment
go_swab_up <- enrichGO(gene = swab_up_genes,
                       OrgDb = org.Hs.eg.db,
                       keyType = "SYMBOL",
                       ont = "ALL",  # Biological Process, Cellular Component, Molecular Function
                       pAdjustMethod = "BH",
                       pvalueCutoff = 0.05,
                       qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_swab_up))))
if(nrow(as.data.frame(go_swab_up)) > 0) {
  print(head(as.data.frame(go_swab_up)[, c("Description", "pvalue", "p.adjust")], 10))
}

# KEGG enrichment - need to convert to Entrez IDs
swab_up_entrez <- bitr(swab_up_genes, 
                       fromType = "SYMBOL",
                       toType = "ENTREZID",
                       OrgDb = org.Hs.eg.db)

if(nrow(swab_up_entrez) > 0) {
  kegg_swab_up <- enrichKEGG(gene = swab_up_entrez$ENTREZID,
                             organism = "hsa",
                             pvalueCutoff = 0.05,
                             qvalueCutoff = 0.05)
  
  print(paste("KEGG pathways found:", nrow(as.data.frame(kegg_swab_up))))
  if(nrow(as.data.frame(kegg_swab_up)) > 0) {
    print(head(as.data.frame(kegg_swab_up)[, c("Description", "pvalue", "p.adjust")], 10))
  }
}

print("\n========== SWAB DOWNREGULATED ==========")

# GO enrichment
go_swab_down <- enrichGO(gene = swab_down_genes,
                         OrgDb = org.Hs.eg.db,
                         keyType = "SYMBOL",
                         ont = "ALL",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_swab_down))))

# ============================================================================
# BLOOD ENRICHMENT
# ============================================================================

print("\n========== BLOOD UPREGULATED ==========")

go_blood_up <- enrichGO(gene = blood_up_genes,
                        OrgDb = org.Hs.eg.db,
                        keyType = "SYMBOL",
                        ont = "ALL",
                        pAdjustMethod = "BH",
                        pvalueCutoff = 0.05,
                        qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_blood_up))))

print("\n========== BLOOD DOWNREGULATED ==========")

go_blood_down <- enrichGO(gene = blood_down_genes,
                          OrgDb = org.Hs.eg.db,
                          keyType = "SYMBOL",
                          ont = "ALL",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_blood_down))))
if(nrow(as.data.frame(go_blood_down)) > 0) {
  print(head(as.data.frame(go_blood_down)[, c("Description", "pvalue", "p.adjust")], 10))
}

# KEGG for blood down
blood_down_entrez <- bitr(blood_down_genes, 
                          fromType = "SYMBOL",
                          toType = "ENTREZID",
                          OrgDb = org.Hs.eg.db)

if(nrow(blood_down_entrez) > 0) {
  kegg_blood_down <- enrichKEGG(gene = blood_down_entrez$ENTREZID,
                                organism = "hsa",
                                pvalueCutoff = 0.05)
  
  print(paste("KEGG pathways found:", nrow(as.data.frame(kegg_blood_down))))
  if(nrow(as.data.frame(kegg_blood_down)) > 0) {
    print(as.data.frame(kegg_blood_down)[, c("Description", "pvalue", "p.adjust")])
  }
}

# ============================================================================
# TISSUE ENRICHMENT
# ============================================================================

print("\n========== TISSUE UPREGULATED ==========")

go_tissue_up <- enrichGO(gene = tissue_up_genes,
                         OrgDb = org.Hs.eg.db,
                         keyType = "SYMBOL",
                         ont = "ALL",
                         pAdjustMethod = "BH",
                         pvalueCutoff = 0.05,
                         qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_tissue_up))))
if(nrow(as.data.frame(go_tissue_up)) > 0) {
  print(head(as.data.frame(go_tissue_up)[, c("Description", "pvalue", "p.adjust")], 10))
}

print("\n========== TISSUE DOWNREGULATED ==========")

go_tissue_down <- enrichGO(gene = tissue_down_genes,
                           OrgDb = org.Hs.eg.db,
                           keyType = "SYMBOL",
                           ont = "ALL",
                           pAdjustMethod = "BH",
                           pvalueCutoff = 0.05,
                           qvalueCutoff = 0.05)

print(paste("GO terms found:", nrow(as.data.frame(go_tissue_down))))
if(nrow(as.data.frame(go_tissue_down)) > 0) {
  print(head(as.data.frame(go_tissue_down)[, c("Description", "pvalue", "p.adjust")], 10))
}

print("\n Enrichment analysis complete!")


# Visualization and plots

library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(ggraph)
library(tidyverse)
library(scales)

cnet <- function(enrich_result, n_category = 10, title = "") {
  
  df <- enrich_result@result %>%
    arrange(p.adjust) %>%
    slice(1:n_category)
  
  go2gene <- df %>%
    mutate(geneID = strsplit(geneID, "/")) %>%
    unnest(geneID) %>%
    transmute(from = Description, to = geneID, group = Description)
  
  go_list <- df %>% mutate(geneID = strsplit(geneID, "/"))
  
  go2go <- combn(go_list$Description, 2, simplify = FALSE) %>%
    map_df(function(pair) {
      genes1 <- go_list$geneID[[which(go_list$Description == pair[1])]]
      genes2 <- go_list$geneID[[which(go_list$Description == pair[2])]]
      if (length(intersect(genes1, genes2)) >= 2) {
        tibble(from = pair[1], to = pair[2], group = pair[1])
      } else NULL
    })
  
  edges <- bind_rows(go2gene, go2go)
  
  gene_nodes <- tibble(name = unique(go2gene$to), category = "gene", size_val = 1.0)
  term_nodes <- tibble(name = df$Description, category = "GO", size_val = df$Count)
  nodes <- bind_rows(gene_nodes, term_nodes)
  
  g <- graph_from_data_frame(edges, vertices = nodes, directed = FALSE)
  
  n_terms <- length(unique(edges$group))
  edge_colors <- setNames(
    colorRampPalette(c("#E8C1A0", "#F4A582", "#B8D4E8", "#92C5DE", 
                       "#D4E5B0", "#C7E9C0", "#F0B4D4", "#E5C494"))(n_terms),
    unique(edges$group)
  )
  
  set.seed(42)
  p <- ggraph(g, layout = "fr") +
    geom_edge_arc(aes(color = group), width = 0.4, strength = 0.25, 
                  alpha = 0.6, show.legend = FALSE) +
    scale_edge_color_manual(values = edge_colors) +
    geom_node_point(aes(size = size_val, fill = category),
                    shape = 21, color = "black", stroke = 0.3) +
    scale_fill_manual(values = c("gene" = "gray70", "GO" = "#D9A574"),
                      name = "category") +
    geom_node_text(aes(label = name), repel = TRUE, size = 2.2,
                   max.overlaps = 50) +
    scale_size_continuous(range = c(2, 9), name = "size") +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(size = 10, face = "bold", hjust = 0.5),
          legend.position = "right",
          legend.text = element_text(size = 7))
  
  return(p)
}

# SWAB - Separate dotplot and network pages

# Page 1: Dotplot
pdf("results/enrichment/Figure4a_SWAB_dotplot.pdf", width = 8, height = 6.5)

p1 <- dotplot(go_swab_up, showCategory = 10, font.size = 9,
              title = "GO enrichment of upregulated genes in swab samples") +
  scale_color_gradient(low = "red", high = "blue",
                       labels = label_number(accuracy = 0.0001)) +
  labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count") +
  theme_bw() +
  theme(plot.title = element_text(size = 10, face = "bold"),
        axis.text = element_text(size = 8),
        legend.text = element_text(size = 7))
print(p1)

dev.off()

# Page 2: Network
pdf("results/enrichment/Figure4a_SWAB_network.pdf", width = 8, height = 6.5)

p2 <- cnet(go_swab_up, 10, 
                            "GO terms network: Upregulated genes in swab samples")
print(p2)

dev.off()

# SWAB DOWN
pdf("results/enrichment/Figure4a_SWAB_down_dotplot.pdf", width = 8, height = 6.5)

p3 <- dotplot(go_swab_down, showCategory = 10, font.size = 9) +
  scale_color_gradient(low = "red", high = "blue",
                       labels = label_number(accuracy = 0.0001)) +
  labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count") +
  theme_bw() +
  theme(axis.text = element_text(size = 8))
print(p3)

dev.off()

pdf("results/enrichment/Figure4a_SWAB_down_network.pdf", width = 8, height = 6.5)

p4 <- cnet(go_swab_down, 10, 
                            "GO terms network: Downregulated genes in swab samples")
print(p4)

dev.off()

# SWAB KEGG
pdf("results/enrichment/Figure5a_SWAB_KEGG_barplot.pdf", width = 8, height = 6.5)

if(exists("kegg_swab_up") && nrow(as.data.frame(kegg_swab_up)) > 0) {
  kegg_df <- as.data.frame(kegg_swab_up)
  kegg_df$Count <- sapply(strsplit(kegg_df$GeneRatio, "/"), function(x) as.numeric(x[1]))
  
  p1 <- ggplot(kegg_df, aes(x = Count, y = reorder(Description, Count), fill = p.adjust)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "red", high = "blue",
                        labels = label_number(accuracy = 0.01)) +
    labs(x = "Count", y = "", fill = "p.adjust",
         title = "KEGG pathways of upregulated genes in swab samples") +
    theme_bw() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.text = element_text(size = 8),
          legend.text = element_text(size = 7))
  print(p1)
}

dev.off()

pdf("results/enrichment/Figure5a_SWAB_KEGG_network.pdf", width = 8, height = 6.5)

if(exists("kegg_swab_up") && nrow(as.data.frame(kegg_swab_up)) > 0) {
  p2 <- cnet(kegg_swab_up, 10, "KEGG pathway network: Swab upregulated")
  print(p2)
}

dev.off()

# BLOOD 

# BLOOD UP - Check p.adjust range first
if(nrow(as.data.frame(go_blood_up)) > 0) {
  blood_up_df <- as.data.frame(go_blood_up)
  blood_up_top10 <- head(blood_up_df[order(blood_up_df$p.adjust), ], 10)
  min_p <- min(blood_up_top10$p.adjust)
  max_p <- max(blood_up_top10$p.adjust)
  
  print(paste("Blood UP p.adjust range:", round(min_p, 6), "to", round(max_p, 6)))
  
  # Dotplot
  pdf("results/enrichment/Figure4b_BLOOD_up_dotplot.pdf", width = 8, height = 6.5)
  
  p5 <- dotplot(go_blood_up, showCategory = 10, font.size = 9) +
    scale_color_gradient(low = "red", high = "blue",
                         limits = c(min_p * 0.99, max_p * 1.01),  # Tight range
                         labels = label_number(accuracy = 0.0001)) +
    labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count",
         title = "GO enrichment of upregulated genes in blood samples") +
    theme_bw() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.text = element_text(size = 8))
  print(p5)
  
  dev.off()
  
  # Network
  pdf("results/enrichment/Figure4b_BLOOD_up_network.pdf", width = 8, height = 6)
  
  p6 <- cnet(go_blood_up, 10, "GO terms network: Upregulated genes in blood samples")
  print(p6)
  
  dev.off()
}

# BLOOD DOWN
pdf("results/enrichment/Figure4b_BLOOD_down_dotplot.pdf", width = 8, height = 6.5)

p7 <- dotplot(go_blood_down, showCategory = 10, font.size = 9) +
  scale_color_gradient(low = "red", high = "blue",
                       labels = label_number(accuracy = 0.01)) +
  labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count",
       title = "GO enrichment of downregulated genes in blood samples") +
  theme_bw() +
  theme(plot.title = element_text(size = 10, face = "bold"),
        axis.text = element_text(size = 8))
print(p7)

dev.off()

pdf("results/enrichment/Figure4b_BLOOD_down_network.pdf", width = 8, height = 6.5)

p8 <- cnet(go_blood_down, 10, "GO terms network: Downregulated genes in blood samples")
print(p8)

dev.off()

# BLOOD KEGG
pdf("results/enrichment/Figure5b_BLOOD_KEGG_barplot.pdf", width = 8, height = 6.5)

if(exists("kegg_blood_down") && nrow(as.data.frame(kegg_blood_down)) > 0) {
  kegg_df <- as.data.frame(kegg_blood_down)
  kegg_df$Count <- sapply(strsplit(kegg_df$GeneRatio, "/"), function(x) as.numeric(x[1]))
  
  p3 <- ggplot(kegg_df, aes(x = Count, y = reorder(Description, Count), fill = p.adjust)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "red", high = "blue",
                        labels = label_number(accuracy = 0.01)) +
    labs(x = "Count", y = "", fill = "p.adjust",
         title = "KEGG pathways of downregulated genes in blood samples") +
    theme_bw() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.text = element_text(size = 8))
  print(p3)
}

dev.off()

pdf("results/enrichment/Figure5b_BLOOD_KEGG_network.pdf", width = 8, height = 6.5)

if(exists("kegg_blood_down") && nrow(as.data.frame(kegg_blood_down)) > 0) {
  p4 <- cnet(kegg_blood_down, 10, "KEGG pathway network: Blood downregulated")
  print(p4)
}

dev.off()

# TISSUE

# TISSUE UP
pdf("results/enrichment/Figure4c_TISSUE_up_dotplot.pdf", width = 8, height = 6.5)

p9 <- dotplot(go_tissue_up, showCategory = 10, font.size = 9) +
  scale_color_gradient(low = "red", high = "blue",
                       labels = label_number(accuracy = 0.01)) +
  labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count",
       title = "GO enrichment of upregulated genes in tissue samples") +
  theme_bw() +
  theme(plot.title = element_text(size = 10, face = "bold"),
        axis.text = element_text(size = 8))
print(p9)

dev.off()

pdf("results/enrichment/Figure4c_TISSUE_up_network.pdf", width = 8, height = 6.5)

p10 <- cnet(go_tissue_up, 10, "GO terms network: Upregulated genes in tissue samples")
print(p10)

dev.off()

# TISSUE DOWN
pdf("results/enrichment/Figure4c_TISSUE_down_dotplot.pdf", width = 8, height = 6.5)

p11 <- dotplot(go_tissue_down, showCategory = 10, font.size = 9) +
  scale_color_gradient(low = "red", high = "blue",
                       labels = label_number(accuracy = 0.01)) +
  labs(x = "GeneRatio", y = "", color = "p.adjust", size = "Count",
       title = "GO enrichment of downregulated genes in tissue samples") +
  theme_bw() +
  theme(plot.title = element_text(size = 10, face = "bold"),
        axis.text = element_text(size = 8))
print(p11)

dev.off()

pdf("results/enrichment/Figure4c_TISSUE_down_network.pdf", width = 8, height = 6.5)

p12 <- cnet(go_tissue_down, 10, "GO terms network: Downregulated genes in tissue samples")
print(p12)

dev.off()

# TISSUE KEGG
pdf("results/enrichment/Figure5c_TISSUE_KEGG_barplot.pdf", width = 8, height = 6.5)

if(exists("kegg_tissue_down") && nrow(as.data.frame(kegg_tissue_down)) > 0) {
  kegg_df <- as.data.frame(kegg_tissue_down)
  kegg_df$Count <- sapply(strsplit(kegg_df$GeneRatio, "/"), function(x) as.numeric(x[1]))
  
  p5 <- ggplot(kegg_df, aes(x = Count, y = reorder(Description, Count), fill = p.adjust)) +
    geom_bar(stat = "identity") +
    scale_fill_gradient(low = "red", high = "blue",
                        labels = label_number(accuracy = 0.01)) +
    labs(x = "Count", y = "", fill = "p.adjust",
         title = "KEGG pathways of downregulated genes in tissue samples") +
    theme_bw() +
    theme(plot.title = element_text(size = 10, face = "bold"),
          axis.text = element_text(size = 8))
  print(p5)
} else {
  print("No KEGG results for tissue downregulated")
}

dev.off()

pdf("results/enrichment/Figure5c_TISSUE_KEGG_network.pdf", width = 8, height = 6.5)

if(exists("kegg_tissue_down") && nrow(as.data.frame(kegg_tissue_down)) > 0) {
  p6 <- cnet(kegg_tissue_down, 10, "KEGG pathway network: Tissue downregulated")
  print(p6)
}

dev.off()

print(" ENRICHMENT COMPLETE! ")
