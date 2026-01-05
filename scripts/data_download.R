library(GEOquery)

# Create directories
dir.create("data/swabs", recursive = TRUE, showWarnings = FALSE)
dir.create("data/blood", recursive = TRUE, showWarnings = FALSE)
dir.create("data/tissue/lung", recursive = TRUE, showWarnings = FALSE)
dir.create("data/tissue/bal", recursive = TRUE, showWarnings = FALSE)
dir.create("data/tissue/kidney", recursive = TRUE, showWarnings = FALSE)

# Download function
download_geo <- function(geo_id) {
  print(paste("Downloading", geo_id))
  gset <- getGEO(geo_id, GSEMatrix = TRUE, getGPL = FALSE)
  if (length(gset) > 1) gset <- gset[[1]] else gset <- gset[[1]]
  
  counts <- exprs(gset)
  metadata <- pData(phenoData(gset))
  
  return(list(counts = counts, metadata = metadata))
}

# Download all datasets
print(" Downloading Swab Datasets ")
GSE152075 <- download_geo("GSE152075")
GSE156063 <- download_geo("GSE156063")
GSE163151 <- download_geo("GSE163151")
GSE166530 <- download_geo("GSE166530")

print(" Downloading Blood Datasets ")
GSE152418 <- download_geo("GSE152418")
GSE179627 <- download_geo("GSE179627")
GSE196822 <- download_geo("GSE196822")

print(" Downloading Tissue Datasets ")
GSE190496 <- download_geo("GSE190496")
GSE202182 <- download_geo("GSE202182")
GSE208076 <- download_geo("GSE208076")

# Save swab data
write.csv(GSE152075$counts, "data/swabs/GSE152075_counts.csv")
write.csv(GSE152075$metadata, "data/swabs/GSE152075_metadata.csv")

write.csv(GSE156063$counts, "data/swabs/GSE156063_counts.csv")
write.csv(GSE156063$metadata, "data/swabs/GSE156063_metadata.csv")

write.csv(GSE163151$counts, "data/swabs/GSE163151a_counts.csv")
write.csv(GSE163151$metadata, "data/swabs/GSE163151a_metadata.csv")

write.csv(GSE166530$counts, "data/swabs/GSE166530_counts.csv")
write.csv(GSE166530$metadata, "data/swabs/GSE166530_metadata.csv")

# Save blood data
write.csv(GSE152418$counts, "data/blood/GSE152418_counts.csv")
write.csv(GSE152418$metadata, "data/blood/GSE152418_metadata.csv")

write.csv(GSE163151$counts, "data/blood/GSE163151b_counts.csv")
write.csv(GSE163151$metadata, "data/blood/GSE163151b_metadata.csv")

write.csv(GSE179627$counts, "data/blood/GSE179627_counts.csv")
write.csv(GSE179627$metadata, "data/blood/GSE179627_metadata.csv")

write.csv(GSE196822$counts, "data/blood/GSE196822_counts.csv")
write.csv(GSE196822$metadata, "data/blood/GSE196822_metadata.csv")

# Save tissue data
write.csv(GSE190496$counts, "data/tissue/lung/GSE190496a_counts.csv")
write.csv(GSE190496$metadata, "data/tissue/lung/GSE190496a_metadata.csv")

write.csv(GSE190496$counts, "data/tissue/bal/GSE190496b_counts.csv")
write.csv(GSE190496$metadata, "data/tissue/bal/GSE190496b_metadata.csv")

write.csv(GSE202182$counts, "data/tissue/kidney/GSE202182_counts.csv")
write.csv(GSE202182$metadata, "data/tissue/kidney/GSE202182_metadata.csv")

write.csv(GSE208076$counts, "data/tissue/lung/GSE208076_counts.csv")
write.csv(GSE208076$metadata, "data/tissue/lung/GSE208076_metadata.csv")

# Check if all files downloaded
required_files <- c(
  # Swabs
  "data/swabs/GSE152075_counts.csv", "data/swabs/GSE152075_metadata.csv",
  "data/swabs/GSE156063_counts.csv", "data/swabs/GSE156063_metadata.csv",
  "data/swabs/GSE163151a_counts.csv", "data/swabs/GSE163151a_metadata.csv",
  "data/swabs/GSE166530_counts.csv", "data/swabs/GSE166530_metadata.csv",
  # Blood
  "data/blood/GSE152418_counts.csv", "data/blood/GSE152418_metadata.csv",
  "data/blood/GSE163151b_counts.csv", "data/blood/GSE163151b_metadata.csv",
  "data/blood/GSE179627_counts.csv", "data/blood/GSE179627_metadata.csv",
  "data/blood/GSE196822_counts.csv", "data/blood/GSE196822_metadata.csv",
  # Tissue
  "data/tissue/lung/GSE190496a_counts.csv", "data/tissue/lung/GSE190496a_metadata.csv",
  "data/tissue/bal/GSE190496b_counts.csv", "data/tissue/bal/GSE190496b_metadata.csv",
  "data/tissue/kidney/GSE202182_counts.csv", "data/tissue/kidney/GSE202182_metadata.csv",
  "data/tissue/lung/GSE208076_counts.csv", "data/tissue/lung/GSE208076_metadata.csv"
)

missing <- required_files[!file.exists(required_files)]

if (length(missing) == 0) {
  print("SUCCESS: All files downloaded")
} else {
  print("MISSING FILES:")
  print(missing)
}

print(paste("Total files expected:", length(required_files)))
print(paste("Total files present:", sum(file.exists(required_files))))


###
# Function to quickly inspect metadata
inspect_metadata <- function(file_path) {
  metadata <- read.csv(file_path, row.names = 1)
  print(paste("=== File:", basename(file_path), "==="))
  print(paste("Total samples:", nrow(metadata)))
  print("Column names:")
  print(colnames(metadata))
  print("")
  return(metadata)
}

# Inspect key datasets that need splitting
print(" GSE163151 (needs to split swabs vs blood) ")
meta_163151 <- inspect_metadata("data/blood/GSE163151b_metadata.csv")
print("Sample info columns (first 10):")
print(head(colnames(meta_163151), 10))
print("")

print(" GSE190496 (needs to split lung vs BAL) ")
meta_190496 <- inspect_metadata("data/tissue/lung/GSE190496a_metadata.csv")
print("Sample info columns (first 10):")
print(head(colnames(meta_190496), 10))
print("")

# Check for sample type info in GSE163151
print("Looking for sample type in GSE163151:")
sample_cols <- grep("tissue|sample|source|type", colnames(meta_163151), 
                    ignore.case = TRUE, value = TRUE)
if (length(sample_cols) > 0) {
  print("Potential columns:")
  for (col in sample_cols) {
    print(paste("Column:", col))
    print(table(meta_163151[[col]]))
    print("")
  }
}

# Check for sample type in GSE190496
print("Looking for sample type in GSE190496:")
sample_cols <- grep("tissue|sample|source|type", colnames(meta_190496), 
                    ignore.case = TRUE, value = TRUE)
if (length(sample_cols) > 0) {
  print("Potential columns:")
  for (col in sample_cols) {
    print(paste("Column:", col))
    print(table(meta_190496[[col]]))
    print("")
  }
}

# SUPPLEMENTARY DATASET DOWNLOAD
library(GEOquery)

# Create directory for supplementary files
dir.create("data_supplementary", recursive = TRUE, showWarnings = FALSE)

# Function to download supplementary files
download_suppl <- function(geo_id) {
  print(paste("Downloading supplementary files for", geo_id))
  
  tryCatch({
    # Download to data_supplementary folder
    suppl <- getGEOSuppFiles(geo_id, baseDir = "data_supplementary")
    
    # List what was downloaded
    files <- list.files(file.path("data_supplementary", geo_id), full.names = TRUE)
    print(paste("Downloaded", length(files), "file(s):"))
    for (f in files) {
      size <- file.info(f)$size / 1024 / 1024  # Size in MB
      print(paste(" -", basename(f), sprintf("(%.2f MB)", size)))
    }
    print("")
    return(TRUE)
  }, error = function(e) {
    print(paste("ERROR:", e$message))
    print("")
    return(FALSE)
  })
}

# Download all supplementary files
print(" DOWNLOADING SUPPLEMENTARY FILES ")

datasets <- c(
  "GSE152075", "GSE156063", "GSE163151", "GSE166530",  # Swabs
  "GSE152418", "GSE179627", "GSE196822",  # Blood
  "GSE190496", "GSE202182", "GSE208076"  # Tissue
)

for (dataset in datasets) {
  download_suppl(dataset)
}

print("== DOWNLOAD COMPLETE ==")


## Extract and load count matrices
# Load raw count matrices from supplementary files
library(data.table)

# Create output directory
dir.create("data_raw_counts", recursive = TRUE, showWarnings = FALSE)
dir.create("data_raw_counts/swabs", recursive = TRUE, showWarnings = FALSE)
dir.create("data_raw_counts/blood", recursive = TRUE, showWarnings = FALSE)
dir.create("data_raw_counts/tissue", recursive = TRUE, showWarnings = FALSE)

# Function to load count matrix
load_counts <- function(file_path, sep = "\t", row_names = 1) {
  if (grepl("\\.gz$", file_path)) {
    counts <- read.table(gzfile(file_path), header = TRUE, row.names = row_names, 
                         sep = sep, check.names = FALSE)
  } else {
    counts <- read.table(file_path, header = TRUE, row.names = row_names, 
                         sep = sep, check.names = FALSE)
  }
  return(as.matrix(counts))
}

print("== LOADING COUNT MATRICES ==")

# GSE152075 - Swabs
print("GSE152075...")
counts_152075 <- load_counts("data_supplementary/GSE152075/GSE152075_raw_counts_GEO.txt.gz", sep = " ")
saveRDS(counts_152075, "data_raw_counts/swabs/GSE152075_counts.rds")
print(paste("  Loaded:", nrow(counts_152075), "genes x", ncol(counts_152075), "samples"))

# GSE156063 - Swabs
print("GSE156063...")
counts_156063 <- load_counts("data_supplementary/GSE156063/GSE156063_swab_gene_counts.csv.gz", sep = ",")
saveRDS(counts_156063, "data_raw_counts/swabs/GSE156063_counts.rds")
print(paste("  Loaded:", nrow(counts_156063), "genes x", ncol(counts_156063), "samples"))

# GSE163151 - Need to extract .tar first
print("GSE163151 - Extracting tar file...")
untar("data_supplementary/GSE163151/GSE163151_RAW.tar", 
      exdir = "data_supplementary/GSE163151/extracted")

# GSE166530 - Need to extract .tar first
print("GSE166530 - Extracting tar file...")
untar("data_supplementary/GSE166530/GSE166530_RAW.tar", 
      exdir = "data_supplementary/GSE166530/extracted")

# GSE152418 - Blood
print("GSE152418...")
counts_152418 <- load_counts("data_supplementary/GSE152418/GSE152418_p20047_Study1_RawCounts.txt.gz")
saveRDS(counts_152418, "data_raw_counts/blood/GSE152418_counts.rds")
print(paste("  Loaded:", nrow(counts_152418), "genes x", ncol(counts_152418), "samples"))

# GSE179627 - Blood
print("GSE179627...")
counts_179627 <- load_counts("data_supplementary/GSE179627/GSE179627_gene_reads_count.txt.gz")
saveRDS(counts_179627, "data_raw_counts/blood/GSE179627_counts.rds")
print(paste("  Loaded:", nrow(counts_179627), "genes x", ncol(counts_179627), "samples"))

# GSE196822 - Blood
print("GSE196822...")
counts_196822 <- load_counts("data_supplementary/GSE196822/GSE196822_Raw_counts_matrix.csv.gz", sep = ",")
saveRDS(counts_196822, "data_raw_counts/blood/GSE196822_counts.rds")
print(paste("  Loaded:", nrow(counts_196822), "genes x", ncol(counts_196822), "samples"))

# GSE190496 - Tissue (3 files to combine)
print("GSE190496 - Combining 3 files...")
g1 <- load_counts("data_supplementary/GSE190496/GSE190496_Gene_counts_CB1_CB8.csv.gz", sep = ",")
g2 <- load_counts("data_supplementary/GSE190496/GSE190496_Gene_counts_N1_N5_C1_C14.csv.gz", sep = ",")
g3 <- load_counts("data_supplementary/GSE190496/GSE190496_Gene_counts_NB1_NB5.csv.gz", sep = ",")
# Merge by row names
counts_190496 <- cbind(g1, g2, g3)
saveRDS(counts_190496, "data_raw_counts/tissue/GSE190496_counts.rds")
print(paste("  Loaded:", nrow(counts_190496), "genes x", ncol(counts_190496), "samples"))

# GSE202182 - Tissue (2 files to combine)
print("GSE202182 - Combining 2 files...")
t1 <- load_counts("data_supplementary/GSE202182/GSE202182_table_htseq-counts_sequencing_1.txt.gz")
t2 <- load_counts("data_supplementary/GSE202182/GSE202182_table_htseq-counts_sequencing_2.txt.gz")
counts_202182 <- cbind(t1, t2)
saveRDS(counts_202182, "data_raw_counts/tissue/GSE202182_counts.rds")
print(paste("  Loaded:", nrow(counts_202182), "genes x", ncol(counts_202182), "samples"))

# GSE208076 - Tissue
print("GSE208076...")
counts_208076 <- load_counts("data_supplementary/GSE208076/GSE208076_Count_All_Samples.txt.gz")
saveRDS(counts_208076, "data_raw_counts/tissue/GSE208076_counts.rds")
print(paste("  Loaded:", nrow(counts_208076), "genes x", ncol(counts_208076), "samples"))

print("\n== SUMMARY ==")
print("Loaded count matrices saved to data_raw_counts/")


###Extracting .tar files and handling duplicate values
# Fix GSE190496 - just use the largest file
print(" FIXING GSE190496 ")
print("Using largest file as it contains all samples...")

# Use the middle file which has most samples
counts_190496 <- load_counts_robust("data_supplementary/GSE190496/GSE190496_Gene_counts_N1_N5_C1_C14.csv.gz", sep = ",")
saveRDS(counts_190496, "data_raw_counts/tissue/GSE190496_counts.rds")
print(paste("  Loaded:", nrow(counts_190496), "genes x", ncol(counts_190496), "samples"))

# Combine individual sample files into count matrix
combine_individual_files <- function(file_list, dataset_name) {
  print(paste("Combining", length(file_list), "files for", dataset_name))
  
  # Read first file to get gene names
  first_file <- read.table(gzfile(file_list[1]), header = FALSE, 
                           stringsAsFactors = FALSE, sep = "\t")
  genes <- first_file[,1]
  
  # Initialize matrix
  count_matrix <- matrix(0, nrow = length(genes), ncol = length(file_list))
  rownames(count_matrix) <- genes
  
  # Extract sample names from file names
  sample_names <- gsub("_.*", "", basename(file_list))
  colnames(count_matrix) <- sample_names
  
  # Read all files
  for (i in 1:length(file_list)) {
    if (i %% 50 == 0) print(paste("  Processing file", i, "/", length(file_list)))
    
    data <- read.table(gzfile(file_list[i]), header = FALSE, 
                       stringsAsFactors = FALSE, sep = "\t")
    count_matrix[, i] <- as.numeric(data[, 2])
  }
  
  return(count_matrix)
}

# GSE163151
print("\n== COMBINING GSE163151 ==")
files_163151 <- list.files("data_supplementary/GSE163151/extracted", 
                           pattern = "\\.txt\\.gz$", full.names = TRUE)
counts_163151 <- combine_individual_files(files_163151, "GSE163151")
saveRDS(counts_163151, "data_raw_counts/swabs/GSE163151_counts.rds")
print(paste("  Final:", nrow(counts_163151), "genes x", ncol(counts_163151), "samples"))

# GSE166530
print("\n== COMBINING GSE166530 ==")
files_166530 <- list.files("data_supplementary/GSE166530/extracted", 
                           pattern = "\\.txt\\.gz$", full.names = TRUE)
counts_166530 <- combine_individual_files(files_166530, "GSE166530")
saveRDS(counts_166530, "data_raw_counts/swabs/GSE166530_counts.rds")
print(paste("  Final:", nrow(counts_166530), "genes x", ncol(counts_166530), "samples"))

print("\n ALL COUNT MATRICES LOADED ")




