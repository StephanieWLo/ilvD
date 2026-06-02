# ==========================================
# ilvD NONSYN mutations: lollipop plot
# Inputs:
#   - ilvD_metadata_15Nov2025.xlsx
#   - D39V_ilVD_translation.fasta
# Outputs:
#   - ilvD_NONSYN_counts.tsv
#   - ilvD_NONSYN_lollipop_orange.png
# ==========================================

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(ggrepel)
  library(readr)
})

excel_file <- "ilvD_metadata_15Nov2025.xlsx"
fasta_file <- "D39V_ilVD_translation.fasta"  # note the capital 'VD' in filename

# ---- Helper: read single-sequence FASTA and return the AA sequence ----
read_fasta_sequence <- function(path) {
  lines <- readLines(path, warn = FALSE)
  seq <- lines[!grepl("^>", lines)]
  seq <- paste0(seq, collapse = "")
  gsub("\\s+", "", seq)
}

# ---- 1) Read inputs ----
df <- read_excel(excel_file)
protein_seq <- read_fasta_sequence(fasta_file)
protein_len <- nchar(protein_seq)

message("Protein length (ilvD): ", protein_len, " aa")

# ---- 2) Check required columns ----
req_cols <- c("ilvD_ref_ctg_effect", "ilvD_ref_ctg_change")
missing <- setdiff(req_cols, names(df))
if (length(missing) > 0) {
  stop("Missing required column(s): ", paste(missing, collapse = ", "),
       "\nAvailable columns: ", paste(names(df), collapse = " | "))
}

# ---- 3) Filter NONSYN rows and clean ----
nonsyn_df <- df %>%
  filter(!is.na(ilvD_ref_ctg_effect)) %>%
  filter(toupper(ilvD_ref_ctg_effect) == "NONSYN") %>%
  filter(!is.na(ilvD_ref_ctg_change), ilvD_ref_ctg_change != "")

if (nrow(nonsyn_df) == 0) stop("No rows with ilvD_ref_ctg_effect == 'NONSYN' found.")

# ---- 4) Parse AA change strings like S38P -> pos 38 ----
# Accepts A123V or E45* patterns (missense/stop)
nonsyn_df <- nonsyn_df %>%
  mutate(
    change_str = as.character(ilvD_ref_ctg_change),
    m = str_match(change_str, "^([A-Z\\*])(\\d+)([A-Z\\*])$"),
    aa_ref = m[, 2],
    aa_pos = suppressWarnings(as.integer(m[, 3])),
    aa_alt = m[, 4]
  ) %>%
  select(-m) %>%
  filter(!is.na(aa_pos), aa_pos >= 1, aa_pos <= protein_len)

if (nrow(nonsyn_df) == 0) stop("No NONSYN rows with a parsable amino-acid position.")

# ---- 5) Summaries ----
# Count total observations per position
pos_counts <- nonsyn_df %>%
  group_by(aa_pos) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(aa_pos)

# Count per specific change, to identify common mutations for labeling
change_counts <- nonsyn_df %>%
  group_by(aa_pos, change_str) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n), aa_pos)

# Choose which mutations to label: top N by frequency
TOP_N_LABELS <- 10
labels_df <- change_counts %>% slice_head(n = TOP_N_LABELS)

# Save a counts table (optional)
write_tsv(change_counts %>% arrange(aa_pos, desc(n)),
          "ilvD_NONSYN_counts.tsv")

# ---- 6) Lollipop plot: orange dots, X every 100 aa, label common mutations ----
p <- ggplot(pos_counts, aes(x = aa_pos, y = n)) +
  geom_segment(aes(xend = aa_pos, y = 0, yend = n), color = "grey65") +
  geom_point(size = 3, color = "orange") +  # orange dots
  scale_x_continuous(
    limits = c(1, protein_len),
    breaks = seq(0, protein_len, by = 100),
    expand = expansion(mult = c(0, 0.01))
  ) +
  labs(
    title = "Non-synonymous mutations along ilvD",
    subtitle = paste0("Counts across genomes; labels show top ", TOP_N_LABELS, " most frequent changes"),
    x = "Amino acid position (ilvD)",
    y = "Count of NONSYN observations"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor.x = element_blank(),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey80", linewidth = 0.5),
    panel.grid.minor.y = element_blank()
  )

# Add labels (repelled) for the most frequent mutations
p_lab <- p +
  ggrepel::geom_text_repel(
    data = labels_df,
    aes(x = aa_pos, y = n, label = change_str),
    size = 3,
    box.padding = 0.3,
    point.padding = 0.2,
    segment.color = "grey60",
    seed = 42,
    min.segment.length = 0
  )

ggsave("ilvD_NONSYN_lollipop_orange.png", p_lab, width = 12, height = 4, dpi = 150)

message("✅ Wrote:",
        "\n - ilvD_NONSYN_counts.tsv",
        "\n - ilvD_NONSYN_lollipop_orange.png")