# Function to filter and save COVID vs control samples
filter_covid_control <- function(dataset_name, counts_file, metadata_file, 
                                 output_counts, output_metadata,
                                 disease_col, covid_values, control_values,
                                 expected_covid, expected_control) {
  
  print(paste("Processing", dataset_name))
  
  # Read data
  counts <- read.csv(counts_file, row.names = 1)
  metadata <- read.csv(metadata_file, row.names = 1)
  
  # Identify COVID and control samples
  covid_samples <- rownames(metadata)[metadata[[disease_col]] %in% covid_values]
  control_samples <- rownames(metadata)[metadata[[disease_col]] %in% control_values]
  
  print(paste("COVID samples found:", length(covid_samples), "/ Expected:", expected_covid))
  print(paste("Control samples found:", length(control_samples), "/ Expected:", expected_control))
  
  # Combine and filter
  keep_samples <- c(covid_samples, control_samples)
  filtered_counts <- counts[, keep_samples]
  filtered_metadata <- metadata[keep_samples, ]
  
  # Save filtered data
  write.csv(filtered_counts, output_counts)
  write.csv(filtered_metadata, output_metadata)
  
  print(paste("Saved:", nrow(filtered_counts), "genes x", ncol(filtered_counts), "samples"))
  print("")
}

# Create filtered directories
dir.create("data_filtered/swabs", recursive = TRUE, showWarnings = FALSE)
dir.create("data_filtered/blood", recursive = TRUE, showWarnings = FALSE)
dir.create("data_filtered/tissue/lung", recursive = TRUE, showWarnings = FALSE)
dir.create("data_filtered/tissue/bal", recursive = TRUE, showWarnings = FALSE)
dir.create("data_filtered/tissue/kidney", recursive = TRUE, showWarnings = FALSE)

print("FILTERING SWAB DATASETS")

# GSE152075: 430 COVID, 54 control
filter_covid_control("GSE152075",
                     "data/swabs/GSE152075_counts.csv",
                     "data/swabs/GSE152075_metadata.csv",
                     "data_filtered/swabs/GSE152075_counts.csv",
                     "data_filtered/swabs/GSE152075_metadata.csv",
                     "characteristics_ch1",
                     "sars-cov-2 positivity: pos",
                     "sars-cov-2 positivity: neg",
                     430, 54)

# GSE156063: 93 COVID, 100 control (exclude "other virus")
filter_covid_control("GSE156063",
                     "data/swabs/GSE156063_counts.csv",
                     "data/swabs/GSE156063_metadata.csv",
                     "data_filtered/swabs/GSE156063_counts.csv",
                     "data_filtered/swabs/GSE156063_metadata.csv",
                     "disease.state.ch1",
                     "SC2",
                     "no virus",
                     93, 100)

# GSE163151a: 138 COVID, 10 control (exclude viral/non-viral respiratory illness)
filter_covid_control("GSE163151a",
                     "data/swabs/GSE163151a_counts.csv",
                     "data/swabs/GSE163151a_metadata.csv",
                     "data_filtered/swabs/GSE163151a_counts.csv",
                     "data_filtered/swabs/GSE163151a_metadata.csv",
                     "disease.state.ch1",
                     "COVID-19",
                     "Donor control",
                     138, 10)

# GSE166530: 36 COVID, 5 control
filter_covid_control("GSE166530",
                     "data/swabs/GSE166530_counts.csv",
                     "data/swabs/GSE166530_metadata.csv",
                     "data_filtered/swabs/GSE166530_counts.csv",
                     "data_filtered/swabs/GSE166530_metadata.csv",
                     "subject.status.ch1",
                     "COVID-19 Positive",
                     "COVID-19 Negative",
                     36, 5)

print("FILTERING BLOOD DATASETS")

# GSE152418: 17 COVID, 17 control (17 COVID includes 16 acute + 1 convalescent)
filter_covid_control("GSE152418",
                     "data/blood/GSE152418_counts.csv",
                     "data/blood/GSE152418_metadata.csv",
                     "data_filtered/blood/GSE152418_counts.csv",
                     "data_filtered/blood/GSE152418_metadata.csv",
                     "disease.state.ch1",
                     c("COVID-19", "Convalescent"),
                     "Healthy",
                     17, 17)

# GSE163151b: 7 COVID, 20 control
filter_covid_control("GSE163151b",
                     "data/blood/GSE163151b_counts.csv",
                     "data/blood/GSE163151b_metadata.csv",
                     "data_filtered/blood/GSE163151b_counts.csv",
                     "data_filtered/blood/GSE163151b_metadata.csv",
                     "disease.state.ch1",
                     "COVID-19",
                     "Donor control",
                     7, 20)

# GSE179627: 48 COVID, 22 control
filter_covid_control("GSE179627",
                     "data/blood/GSE179627_counts.csv",
                     "data/blood/GSE179627_metadata.csv",
                     "data_filtered/blood/GSE179627_counts.csv",
                     "data_filtered/blood/GSE179627_metadata.csv",
                     "characteristics_ch1.3",
                     c("immune response: asymptomatic", "immune response: re-detectable positive patients",
                       "immune response: recovering", "immune response: symptomatic"),
                     "immune response: uninfected",
                     48, 22)

# GSE196822: 34 COVID, 9 control (exclude bacterial coinfection)
filter_covid_control("GSE196822",
                     "data/blood/GSE196822_counts.csv",
                     "data/blood/GSE196822_metadata.csv",
                     "data_filtered/blood/GSE196822_counts.csv",
                     "data_filtered/blood/GSE196822_metadata.csv",
                     "condition.ch1",
                     c("Asymptomatic Covid-19", "Mild Covid-19", "Moderate Covid-19", "Severe Covid-19"),
                     "Healthy",
                     34, 9)

print("FILTERING TISSUE DATASETS")

# GSE190496a (lung): 12 COVID, 5 control
filter_covid_control("GSE190496a",
                     "data/tissue/lung/GSE190496a_counts.csv",
                     "data/tissue/lung/GSE190496a_metadata.csv",
                     "data_filtered/tissue/lung/GSE190496a_counts.csv",
                     "data_filtered/tissue/lung/GSE190496a_metadata.csv",
                     "normal.vs.covid.19.ch1",
                     "COVID-19",
                     "Normal",
                     12, 5)

# GSE190496b (BAL): 8 COVID, 5 control
filter_covid_control("GSE190496b",
                     "data/tissue/bal/GSE190496b_counts.csv",
                     "data/tissue/bal/GSE190496b_metadata.csv",
                     "data_filtered/tissue/bal/GSE190496b_counts.csv",
                     "data_filtered/tissue/bal/GSE190496b_metadata.csv",
                     "normal.vs.covid.19.ch1",
                     "COVID-19",
                     "Normal",
                     8, 5)

# GSE202182 (kidney): 13 COVID, 10 control
filter_covid_control("GSE202182",
                     "data/tissue/kidney/GSE202182_counts.csv",
                     "data/tissue/kidney/GSE202182_metadata.csv",
                     "data_filtered/tissue/kidney/GSE202182_counts.csv",
                     "data_filtered/tissue/kidney/GSE202182_metadata.csv",
                     "disease.state.ch1",
                     "COVID-19",
                     "Healthy Kidney",
                     13, 10)

# GSE208076 (lung): 7 COVID, 3 control
filter_covid_control("GSE208076",
                     "data/tissue/lung/GSE208076_counts.csv",
                     "data/tissue/lung/GSE208076_metadata.csv",
                     "data_filtered/tissue/lung/GSE208076_counts.csv",
                     "data_filtered/tissue/lung/GSE208076_metadata.csv",
                     "disease.state.ch1",
                     "Covid-19",
                     "normal",
                     7, 3)

print("All datasets filtered and saved to data_filtered/")
print("Ready for DESeq2 analysis!")