INSTALL_COMPLETE <- FALSE

# Ensure BiocManager is available
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", ask = FALSE, repos = "https://cran.rstudio.com/")
}

# Enhanced installation function with better feedback
install_if_missing <- function(package_name, is_bioc = FALSE, ask_install = FALSE) {
  if (!requireNamespace(package_name, quietly = TRUE)) {
    cat(sprintf(" Package is missing. Installing from %s...\n", 
                package_name, ifelse(is_bioc, "Bioconductor", "CRAN")))
    
    tryCatch({
      if (is_bioc) {
        BiocManager::install(
          package_name, 
          update = FALSE, 
          ask = FALSE,  # Changed to FALSE
          quiet = FALSE,  # Changed to FALSE for visibility
          force = TRUE
        )
      } else {
        install.packages(
          package_name, 
          ask = FALSE,  # Changed to FALSE
          quiet = FALSE,  # Changed to FALSE for visibility
          repos = "https://cran.rstudio.com/",
          dependencies = TRUE
        )
      }
      cat(paste("- ", package_name, "has been installed.\n"))
      return(TRUE)
    }, error = function(e) {
      cat(sprintf("- ", package_name, e$message))
      return(FALSE)
    })
  } else {
    cat(sprintf("\033[32m- [✔] %s is already installed.\033[0m\n", package_name))
    return(TRUE)
  }
}

# Define package lists
cran_packages <- c(
  "tidyverse",
  "pheatmap",
  "ggrepel",
  "cowplot",
  "remotes",
  "ggVennDiagram"
)

bioc_packages <- c(
  "DESeq2",
  "org.Hs.eg.db",
  "GEOquery",
  "limma",
  "sva",
  "RankProd",
  "WGCNA",
  "STRINGdb",
  "ggtree",
  "pathview",
  "DEGreport"
)

post_ggplot_update <- c(
  "clusterProfiler",
  "enrichplot"
)


# Install Bioconductor packages
cat(" Installing Bioconductor packages...\n")
bioc_results <- sapply(bioc_packages, install_if_missing, is_bioc = TRUE)
cat(paste("Bioconductor packages:", sum(bioc_results), "/", length(bioc_packages), "successful\n\n"))

# Fix ggplot2 compatibility
cat("Fixing ggplot2 v4.0 compatibility issues...\n")
tryCatch({
  remotes::install_github("YuLab-SMU/ggtree", upgrade = "never", quiet = TRUE, force = TRUE)
  remotes::install_version("ggplot2", version = "3.5.2", upgrade = "never", 
                           repos = "https://cran.rstudio.com/", quiet = TRUE)
  install.packages("ggridges", ask = FALSE, quiet = TRUE, 
                   repos = "https://cran.rstudio.com/")
  cat("ggplot2 compatibility fixed\n\n")
}, error = function(e) {
  cat(paste("ggplot2 fix failed:", e$message, "\n\n"))
})

# Install post-ggplot packages
cat("Installing post-ggplot2 packages...\n")
post_results <- sapply(post_ggplot_update, install_if_missing, is_bioc = TRUE)
cat(paste("Post-ggplot2 packages:", sum(post_results), "/", length(post_ggplot_update), "successful\n\n"))

# Load packages
all_packages <- unique(c(cran_packages, bioc_packages, post_ggplot_update))

load_results <- sapply(all_packages, function(x) {
  tryCatch({
    suppressPackageStartupMessages(library(x, character.only = TRUE))
    cat(paste(x, "loaded\n"))
    return(TRUE)
  }, error = function(e) {
    cat(paste(x, "failed to load:", e$message, "\n"))
    return(FALSE)
  })
})

cat(paste("\n", sum(load_results), "/", length(all_packages), "packages loaded successfully!\n"))

# Save environment state
if (requireNamespace("renv", quietly = TRUE)) {
  renv::snapshot(prompt = FALSE)
  cat("\nEnvironment snapshot saved\n")
} else {
  cat("\nrenv not available, skipping snapshot\n")
}

cat("Installation process complete!\n")
INSTALL_COMPLETE <- TRUE
} else {
  cat("Skipping packages that have already been installed.\n")
}