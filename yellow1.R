# --- SETTINGS ---
input_folder <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/to_merge"
output_file <- file.path(input_folder, "merged.tsv")

# --- MAIN SCRIPT ---
library(dplyr)
library(readr)
library(purrr)  
library(pheatmap)
library(tibble)

# Get list of .tsv files
tsv_files <- list.files(input_folder, pattern = "\\.tsv$", full.names = TRUE)

# Read and merge all .tsv files by 'GeneID'
merged_data <- tsv_files %>%
  lapply(function(file) {
    df <- read_tsv(file, show_col_types = FALSE)
    df <- df %>%
      rename_with(~ paste0(basename(file), "_", .x), -GeneID)
    return(df)
  }) %>%
  reduce(full_join, by = "GeneID")

# --- SAVE RESULT ---
write_tsv(merged_data, output_file)
cat("✅ Merging complete! File saved to:", output_file, "\n")


##################################################
# --- SETTINGS ---Add gene list here
symbol_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/yellow/yellow_payal.txt"
annotation_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/Human.GRCh38.p13.annot.tsv"
output_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/GeneID_Symbol_mapping.tsv"

# 1. Read symbol list (assuming it's one column named 'Symbol' or just a plain list)
symbols <- read_tsv(symbol_file, col_names = "Symbol", show_col_types = FALSE)

# 2. Read annotation file
annotation <- read_tsv(annotation_file, show_col_types = FALSE)

# 3. Match Symbol to GeneID
matched <- symbols %>%
  left_join(annotation, by = "Symbol") %>%
  select(GeneID, Symbol)

# 4. Save the result
write_tsv(matched, output_file)

cat("✅ Mapping complete! Saved to:", output_file, "\n")

##################################################

# --- SETTINGS ---
merged_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/to_merge/merged.tsv"
mapping_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/GeneID_Symbol_mapping.tsv"
output_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/filtered_merged.tsv"

# Read both files
merged <- read_tsv(merged_file, show_col_types = FALSE)
mapping <- read_tsv(mapping_file, show_col_types = FALSE)

# Filter merged data using GeneID from mapping
filtered <- merged %>%
  filter(GeneID %in% mapping$GeneID) %>%
  left_join(mapping, by = "GeneID")

# Move 'Symbol' right next to 'GeneID'
filtered <- filtered %>%
  select(GeneID, Symbol, everything())

# Save the result
write_tsv(filtered, output_file)

cat("✅ Filtered dataset with Symbol column saved to:", output_file, "\n")



############################################
# --- SETTINGS ---
merged_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/to_merge/merged.tsv"
mapping_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/GeneID_Symbol_mapping.tsv"

# Read both files
merged <- read_tsv(merged_file, show_col_types = FALSE)
mapping <- read_tsv(mapping_file, show_col_types = FALSE)

# --- 1️⃣ Check duplicates in mapping file ---
dup_mapping <- mapping %>%
  group_by(GeneID) %>%
  filter(n() > 1) %>%
  arrange(GeneID)

if (nrow(dup_mapping) > 0) {
  cat("⚠️ Found duplicates in GeneID_Symbol_mapping.tsv:\n")
  print(dup_mapping)
} else {
  cat("✅ No duplicates found in mapping file.\n")
}

# --- 2️⃣ Check duplicates in merged file ---
dup_merged <- merged %>%
  group_by(GeneID) %>%
  filter(n() > 1) %>%
  arrange(GeneID)

if (nrow(dup_merged) > 0) {
  cat("\n⚠️ Found duplicates in merged.tsv:\n")
  print(dup_merged)
} else {
  cat("\n✅ No duplicates found in merged file.\n")
}


#######################################################
# --- SETTINGS ---
input_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/filtered_merged.tsv"
output_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/filtered_merged_s.tsv"

# Read the filtered data
filtered <- read_tsv(input_file, show_col_types = FALSE)

# Shorten column names (except GeneID and Symbol)
new_names <- names(filtered)
new_names[-(1:2)] <- substr(new_names[-(1:2)], 48, 57)
names(filtered) <- new_names

# Save the result
write_tsv(filtered, output_file)

cat("✅ Column names shortened to 10 characters and saved to:", output_file, "\n")

##########################
##########################
##########################

# --- SETTINGS ---
table1_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/yellow/filtered_merged_s.tsv"
table2_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/metadata_simple.txt"
output_file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/yellow/to_graph.tsv"

# --- READ FILES ---
tab1 <- read.table(table1_file, header = TRUE, sep = "\t", row.names = 2)
tab2 <- read_tsv(table2_file, show_col_types = FALSE)

# --- REMOVE GENEID ---
if ("GeneID" %in% colnames(tab1)) {
  tab1 <- tab1 %>% select(-GeneID)
}

# --- SETUP ---
sample_cols <- colnames(tab1)[-1]

# --- MAKE tab2 LONG ---
tab2_long <- tab2 %>%
  column_to_rownames("code")

# --- CHECK SAMPLE MATCH ---
if (!all(sample_cols %in% colnames(tab2_long))) {
  warning("Some GSM columns in Table 1 not found in Table 2!")
}

# --- CONVERT EVERYTHING TO CHARACTER BEFORE BIND ---
tab1_char <- tab1 %>%
  mutate(across(everything(), as.character)) %>%
  tibble::rownames_to_column("Symbol")

tab2_char <- tab2_long %>%
  mutate(across(everything(), as.character)) %>%
  tibble::rownames_to_column("Symbol")

# --- COMBINE ---
combined <- bind_rows(tab2_char, tab1_char)

# --- SAVE ---
write_tsv(combined, output_file)
cat("✅ Combined table saved to:", output_file, "\n")

##########################
##########################
##########################

# --- SETTINGS ---
file <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/yellow/to_graph.tsv"
output_pdf <- "/Users/veronicacastaneda/Desktop/USFQ/NASA/Payal/yellow/heatmap.pdf"

# Read the file as a plain table (no header)
raw <- read_tsv(file, col_names = FALSE, show_col_types = FALSE)

# Extract metadata
age <- as.numeric(raw[2, -1])
population <- as.character(raw[4, -1])
sarcopenia <- as.character(raw[3, -1])

# Get sample names from the 4th row
samples <- as.character(raw[1, -1])

# Create a data frame for metadata
metadata <- data.frame(
  Age = age,
  Population = population,
  Sarcopenia = sarcopenia
)
rownames(metadata) <- samples

# Create the expression matrix (from row 5 onward)
expr <- raw[-(1:4), ]
colnames(expr) <- c("Symbol", samples)

# Convert to numeric matrix
expr_mat <- expr %>%
  column_to_rownames("Symbol") %>%
  mutate(across(everything(), as.numeric)) %>%
  as.matrix()

# Define annotation colors
ann_colors <- list(
  Population = c("hss" = "#66c2a5", "jss" = "#fc8d62","sss" = "#1f78b4"),
  Sarcopenia = c("N" = "#1f78b4", "Y" = "#e31a1c")
)

# Create the heatmap
pheatmap(
  expr_mat,
  scale = "row",
  annotation_col = metadata,
  annotation_colors = ann_colors,
  clustering_distance_cols = "euclidean",
  clustering_method = "complete",
  show_rownames = TRUE,
  fontsize = 8,
  main = "Gene Expression Heatmap"
)

# Save to PDF
pdf(output_pdf, width = 8, height = 6)
pheatmap(
  expr_mat,
  scale = "row",
  annotation_col = metadata,
  annotation_colors = ann_colors,
  show_rownames = TRUE,
  fontsize = 8,
  main = "Gene Expression Heatmap"
)
dev.off()

cat("✅ Heatmap created and saved to:", output_pdf, "\n")