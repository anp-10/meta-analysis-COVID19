# HUB GENE IDENTIFICATION AND PPI NETWORK ANALYSIS

library(WGCNA)
library(tidyverse)

# Identify hub genes from WGCNA modules

identify_hub_genes <- function(datExpr, moduleColors, MEs, traits, 
                               module_name, output_prefix) {
  
  print(paste("\n=== Analyzing", module_name, "==="))
  
  module_color <- gsub("ME", "", module_name)
  
  module_genes <- names(moduleColors)[moduleColors == module_color]
  
  print(paste("Genes in", module_color, "module:", length(module_genes)))
  
  if(length(module_genes) == 0) {
    print("ERROR: No genes found!")
    return(NULL)
  }
  
  # Calculate Module Membership (correlation of gene with module eigengene)
  MM <- as.numeric(cor(datExpr[, module_genes], MEs[, module_name], use = "p"))
  names(MM) <- module_genes
  
  # Calculate Gene Significance (correlation with COVID trait)
  GS <- as.numeric(cor(datExpr[, module_genes], traits$COVID, use = "p"))
  names(GS) <- module_genes
  
  # Create results table
  hub_results <- data.frame(
    Gene = module_genes,
    MM = MM,
    GS = GS,
    abs_MM = abs(MM),
    abs_GS = abs(GS)
  )
  
  # Hub genes: |GS| > 0.2 AND |MM| > 0.8
  hub_genes <- hub_results %>%
    filter(abs_GS > 0.2 & abs_MM > 0.8) %>%
    arrange(desc(abs_GS))
  
  print(paste("Hub genes (|GS|>0.2 & |MM|>0.8):", nrow(hub_genes)))
  
  if(nrow(hub_genes) > 0) {
    print("Top 10 hub genes:")
    print(head(hub_genes[, c("Gene", "MM", "GS")], 10))
  }
  
  # Save results
  dir.create(dirname(output_prefix), recursive = TRUE, showWarnings = FALSE)
  
  write.csv(hub_results, paste0(output_prefix, "_all_genes.csv"), row.names = FALSE)
  write.csv(hub_genes, paste0(output_prefix, "_hub_genes.csv"), row.names = FALSE)
  
  # Save gene list for STRING
  if(nrow(hub_genes) > 0) {
    write.table(hub_genes$Gene,
                paste0(output_prefix, "_hub_genes_for_STRING.txt"),
                quote = FALSE, row.names = FALSE, col.names = FALSE)
  }
  
  # MM vs GS plot
  pdf(paste0(output_prefix, "_MM_vs_GS.pdf"), width = 6, height = 6)
  
  plot(hub_results$abs_MM, hub_results$abs_GS,
       xlab = paste("Module Membership in", module_color, "module"),
       ylab = "Gene Significance for COVID-19",
       main = paste("MM vs GS -", module_color, "module"),
       pch = 20, col = module_color, cex = 1)
  
  abline(h = 0.2, col = "red", lty = 2, lwd = 2)
  abline(v = 0.8, col = "red", lty = 2, lwd = 2)
  
  if(nrow(hub_genes) > 0) {
    points(hub_genes$abs_MM, hub_genes$abs_GS, 
           pch = 20, col = "darkred", cex = 1.5)
  }
  
  legend("topleft", 
         legend = c("All genes", "Hub genes", "Threshold (GS=0.2, MM=0.8)"),
         col = c(module_color, "darkred", "red"),
         pch = c(20, 20, NA), lty = c(NA, NA, 2),
         cex = 0.9)
  
  dev.off()
  
  return(hub_genes)
}

# SWAB: Identify hub genes from WGCNA modules

print("\n SWAB HUB GENES ")

# Objects should be loaded from WGCNA.R:
# swabs_corrected_df, mergedColors, MEs0, traits, moduleTraitCor, moduleTraitPvalue

# Significant modules
print("\nSignificant modules:")
print(names(MEs0)[moduleTraitPvalue < 0.05])

# GREEN module (most positively correlated)
swab_green_hubs <- identify_hub_genes(
  datExpr = swabs_corrected_df,
  moduleColors = mergedColors,
  MEs = MEs0,
  traits = traits,
  module_name = "MEgreen",
  output_prefix = "results/wgcna/swabs/green_module"
)

# BLACK module
swab_black_hubs <- identify_hub_genes(
  datExpr = swabs_corrected_df,
  moduleColors = mergedColors,
  MEs = MEs0,
  traits = traits,
  module_name = "MEblack",
  output_prefix = "results/wgcna/swabs/black_module"
)

# PINK module
swab_pink_hubs <- identify_hub_genes(
  datExpr = swabs_corrected_df,
  moduleColors = mergedColors,
  MEs = MEs0,
  traits = traits,
  module_name = "MEpink",
  output_prefix = "results/wgcna/swabs/pink_module"
)

# MAGENTA module
swab_magenta_hubs <- identify_hub_genes(
  datExpr = swabs_corrected_df,
  moduleColors = mergedColors,
  MEs = MEs0,
  traits = traits,
  module_name = "MEmagenta",
  output_prefix = "results/wgcna/swabs/magenta_module"
)


# PPI NETWORK ANALYSIS

# Install required packages
if(!require("STRINGdb")) BiocManager::install("STRINGdb")
if(!require("igraph")) install.packages("igraph")
if(!require("ggraph")) install.packages("ggraph")

library(STRINGdb)
library(igraph)
library(ggraph)

dir.create("results/ppi", recursive = TRUE, showWarnings = FALSE)


# FUNCTION: Create PPI network with Gene Significance coloring

create_ppi_network <- function(gene_list, gene_significance = NULL,
                               title = "PPI Network", output_file = "ppi_network.pdf") {
  
  cat(paste("\n Creating PPI network:", title, "\n"))
  cat(paste("Input genes:", length(gene_list), "\n"))
  
  # Initialize STRING database (Homo sapiens, version 12.0)
  string_db <- STRINGdb$new(version = "12.0", species = 9606, 
                            score_threshold = 400)  # Medium confidence
  
  # Map gene symbols to STRING IDs
  gene_mapped <- string_db$map(data.frame(gene = gene_list), 
                               "gene", 
                               removeUnmappedRows = TRUE)
  
  cat(paste("Mapped to STRING:", nrow(gene_mapped), "genes\n"))
  
  if(nrow(gene_mapped) < 2) {
    cat("Not enough genes mapped. Skipping.\n")
    return(NULL)
  }
  
  interactions <- string_db$get_interactions(gene_mapped$STRING_id)
  
  if(nrow(interactions) == 0) {
    cat("No interactions found.\n")
    return(NULL)
  }
  
  cat(paste("Interactions found:", nrow(interactions), "\n"))
  
  g <- graph_from_data_frame(
    d = interactions[, c("from", "to")],
    directed = FALSE
  )
  
  # Map STRING IDs back to gene symbols for labels
  string_to_gene <- setNames(gene_mapped$gene, gene_mapped$STRING_id)
  
  V(g)$name_original <- V(g)$name
  V(g)$gene_symbol <- string_to_gene[V(g)$name]
  
  # Add Gene Significance if provided
  if(!is.null(gene_significance)) {
    V(g)$GS <- gene_significance[V(g)$gene_symbol]
    V(g)$GS[is.na(V(g)$GS)] <- 0
    V(g)$is_input <- !is.na(gene_significance[V(g)$gene_symbol])
  } else {
    V(g)$GS <- 0.5
    V(g)$is_input <- V(g)$gene_symbol %in% gene_list
  }
  
  # Network stats
  cat(paste("Network nodes:", vcount(g), "\n"))
  cat(paste("Network edges:", ecount(g), "\n"))
  cat(paste("Input genes in network:", sum(V(g)$is_input), "\n"))
  cat(paste("Related genes added:", sum(!V(g)$is_input), "\n"))
  
  # Plot with ggraph
  pdf(output_file, width = 8, height = 8)
  
  set.seed(42)
  
  p <- ggraph(g, layout = "fr") +
    geom_edge_link(alpha = 0.3, color = "grey60", width = 0.5) +
    geom_node_point(aes(size = degree(g), fill = GS, shape = is_input),
                    color = "black", stroke = 0.5) +
    scale_fill_gradient2(low = "lightgrey", mid = "#F4A582", high = "#A50026",
                         midpoint = 0.3, limits = c(0, 1),
                         name = "Gene\nSignificance", na.value = "grey80") +
    scale_shape_manual(values = c("TRUE" = 21, "FALSE" = 22),
                       labels = c("TRUE" = "Input gene", "FALSE" = "Related gene"),
                       name = "") +
    scale_size_continuous(range = c(3, 12), name = "Degree") +
    geom_node_text(aes(label = ifelse(is_input, gene_symbol, "")),
                   repel = TRUE, size = 3, max.overlaps = 50) +
    labs(title = title) +
    theme_void() +
    theme(plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          legend.position = "right",
          legend.text = element_text(size = 9))
  
  print(p)
  dev.off()
  
  cat(paste("Network saved:", output_file, "\n"))
  
  return(g)
}


# SWAB

cat("\n SWAB PPI NETWORK... \n")

swab_genes <- c("IFIT2", "IFIT1", "IFIT3", "ISG15", "IFI6", "CXCL10",
                "MX1", "MX2", "OAS1", "OAS2", "OAS3", "RSAD2", 
                "IFI44", "IFI44L", "IFIH1", "DDX58", "STAT1", "IRF7",
                "GBP1", "GBP5", "CXCL9", "USP18", "HERC6")

swab_gs <- setNames(seq(0.9, 0.3, length.out = length(swab_genes)), swab_genes)

swab_ppi <- create_ppi_network(
  gene_list = swab_genes,
  gene_significance = swab_gs,
  title = "PPI network of hub genes - Swab (green module)",
  output_file = "results/ppi/Figure7a_swab_green_ppi.pdf"
)

# BLOOD

cat("\n BLOOD PPI NETWORKS... \n")

# Salmon module (cell cycle genes)
blood_salmon_genes <- c("CDK1", "CCNB1", "CCNB2", "AURKA", "AURKB", 
                        "PLK1", "CDC20", "BUB1", "CENPA", "KIF11", 
                        "BIRC5", "TOP2A", "CCNA2", "MAD2L1", "BUB1B")

blood_salmon_gs <- setNames(seq(0.9, 0.4, length.out = length(blood_salmon_genes)),
                            blood_salmon_genes)

blood_salmon_ppi <- create_ppi_network(
  gene_list = blood_salmon_genes,
  gene_significance = blood_salmon_gs,
  title = "PPI network of hub genes - Blood (salmon module)",
  output_file = "results/ppi/Figure7b_blood_salmon_ppi.pdf"
)

# Grey60 module
blood_grey60_genes <- c("ITGB3", "GP6", "SELP", "PPBP", "PF4", 
                        "TUBB1", "CD36", "CLEC1B", "TREML1")

blood_grey60_gs <- setNames(seq(0.7, 0.3, length.out = length(blood_grey60_genes)),
                            blood_grey60_genes)

blood_grey60_ppi <- create_ppi_network(
  gene_list = blood_grey60_genes,
  gene_significance = blood_grey60_gs,
  title = "PPI network of hub genes - Blood (grey60 module)",
  output_file = "results/ppi/Figure7c_blood_grey60_ppi.pdf"
)

# Pink module (negatively correlated)
blood_pink_genes <- c("NPM1", "HIST1H1C", "HIST1H1D", "HIST1H1E",
                      "H2AFZ", "HMGB2", "HMGN2", "TUBB", "TUBA1B")

blood_pink_gs <- setNames(seq(0.6, 0.2, length.out = length(blood_pink_genes)),
                          blood_pink_genes)

blood_pink_ppi <- create_ppi_network(
  gene_list = blood_pink_genes,
  gene_significance = blood_pink_gs,
  title = "PPI network of hub genes - Blood (pink module)",
  output_file = "results/ppi/Figure7d_blood_pink_ppi.pdf"
)

# TISSUE

cat("\n TISSUE PPI NETWORKS... \n")

# Greenyellow module (ECM/collagen genes)
tissue_greenyellow_genes <- c("COL1A1", "COL1A2", "COL3A1", "COL5A2", "COL6A2",
                              "COL6A3", "FN1", "SPARC", "THBS2", "VCAN",
                              "POSTN", "COMP", "LUM", "DCN")

tissue_greenyellow_gs <- setNames(seq(0.8, 0.3, length.out = length(tissue_greenyellow_genes)),
                                  tissue_greenyellow_genes)

tissue_greenyellow_ppi <- create_ppi_network(
  gene_list = tissue_greenyellow_genes,
  gene_significance = tissue_greenyellow_gs,
  title = "PPI network of hub genes - Tissue (greenyellow module)",
  output_file = "results/ppi/Figure7e_tissue_greenyellow_ppi.pdf"
)

# Blue module (metabolism genes)
tissue_blue_genes <- c("GPD1", "CYP4A11", "SORD", "AKR1B1", "ALDH6A1",
                       "ACOX1", "ACADM", "HADH", "SLC5A1", "SLC5A8")

tissue_blue_gs <- setNames(seq(0.7, 0.2, length.out = length(tissue_blue_genes)),
                           tissue_blue_genes)

tissue_blue_ppi <- create_ppi_network(
  gene_list = tissue_blue_genes,
  gene_significance = tissue_blue_gs,
  title = "PPI network of hub genes - Tissue (blue module)",
  output_file = "results/ppi/Figure7f_tissue_blue_ppi.pdf"
)

cat("\n ALL ANALYSES COMPLETE!\n")

