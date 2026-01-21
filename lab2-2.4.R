## =========================
## Packages
## =========================
suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

infile <- "/Users/ocoelho00/documents/biol4415/lab2/biol4415_lab2/output/combined_protein.tsv"

samples <- c(
  "RAT_NP_1 Intensity",
  "RAT_NP_2 Intensity",
  "RAT_NP_3 Intensity",
  "RAT_SP_1 Intensity",
  "RAT_SP_2 Intensity",
  "RAT_SP_3 Intensity"
)

sample_info <- tibble(
  sample = samples,
  group  = c("NP","NP","NP","SP","SP","SP")
)

## =========================
## 1) Load TSV
## =========================
dat <- readr::read_tsv(infile, show_col_types = FALSE)
stopifnot(all(samples %in% colnames(dat)))

## =========================
## 2) Data filtration
## 2.1 Keep only rat proteins (non-rat removed)
## =========================
if ("Organism" %in% names(dat)) {
  dat <- dat %>% filter(.data$Organism == "Rattus norvegicus")
} else {
  warning("No 'Organism' column found — cannot filter non-rat proteins.")
}

## 2.2 Remove common contaminants / decoys
## NOTE: This file does not include explicit contaminant/decoy flag columns.
## If your pipeline encoded them in text fields, you can use these heuristics.
contam_cols <- intersect(c("Protein", "Protein ID", "Entry Name", "Description"), names(dat))
if (length(contam_cols) > 0) {
  dat <- dat %>%
    filter(!if_any(all_of(contam_cols),
                   ~ str_detect(tolower(as.character(.x)),
                                "contamin|keratin|trypsin|decoy|reverse")))
}

## 2.3 Remove rows with NO intensity in all six samples (0 or NA everywhere)
dat_f <- dat %>%
  mutate(across(all_of(samples), ~ as.numeric(.x))) %>%
  filter(rowSums(across(all_of(samples), ~ (is.na(.x) | .x == 0))) < length(samples))

## =========================
## 3) Log2 transform + plots
##    - Convert 0 -> NA first (treat 0 as missing/undetected)
## =========================
long_raw <- dat_f %>%
  select(Protein, all_of(samples)) %>%
  pivot_longer(all_of(samples), names_to = "sample", values_to = "intensity") %>%
  mutate(intensity = as.numeric(intensity))

# Distribution BEFORE log2 (raw intensity)
print (
ggplot(long_raw, aes(x = intensity)) +
  geom_histogram(bins = 60) +
  facet_wrap(~ sample, scales = "free_x") +
  labs(title = "Raw intensity distributions", x = "Intensity", y = "Count")
)

dat_log <- dat_f %>%
  mutate(across(all_of(samples), ~ na_if(as.numeric(.x), 0))) %>%
  mutate(across(all_of(samples), ~ log2(.x)))

long_log <- dat_log %>%
  select(all_of(samples)) %>%
  pivot_longer(everything(), names_to = "sample", values_to = "log2_intensity")

# Distribution AFTER log2 
print (
ggplot(long_log, aes(x = log2_intensity)) +
  geom_density(na.rm = TRUE) +
  facet_wrap(~ sample, scales = "free_y") +
  labs(title = "Log2 intensity distributions", x = "log2(Intensity)", y = "Density")
)

## =========================
## 4) Global median normalization (on log2 scale)
##    For each sample: subtract its median, add global median
## =========================
sample_meds <- sapply(dat_log[samples], median, na.rm = TRUE)
global_med  <- median(sample_meds, na.rm = TRUE)

dat_norm <- dat_log %>%
  mutate(across(all_of(samples), ~ .x - median(.x, na.rm = TRUE) + global_med))

## =========================
## 5) MNAR Imputation (left-censored normal)
##    Missing mostly due to low abundance:
##    Perseus-style: shift = 1.8, scale = 0.3
## =========================
mnar_impute <- function(x, shift = 1.8, scale = 0.3, seed = 123) {
  set.seed(seed)
  mu <- mean(x, na.rm = TRUE)
  s  <- sd(x, na.rm = TRUE)
  if (!is.finite(mu) || !is.finite(s) || s == 0) return(x)
  n_miss <- sum(is.na(x))
  if (n_miss == 0) return(x)
  x[is.na(x)] <- rnorm(n_miss, mean = mu - shift * s, sd = s * scale)
  x
}

dat_imp <- dat_norm %>%
  mutate(across(all_of(samples), ~ mnar_impute(.x, shift = 1.8, scale = 0.3, seed = 123)))

## =========================
## 6) heatmap + PCA
## =========================
mat <- dat_imp %>% select(all_of(samples)) %>% as.matrix()
rownames(mat) <- make.unique(as.character(dat_imp$Protein))

# Optional: use most variable proteins to keep heatmap readable
row_var <- apply(mat, 1, var)
top_n <- min(500, length(row_var))
keep <- names(sort(row_var, decreasing = TRUE))[1:top_n]
mat_hm <- mat[keep, , drop = FALSE]

# Unsupervised heatmap (row-scaled)
print (
pheatmap(
  t(scale(t(mat_hm))),
  annotation_col = as.data.frame(sample_info %>% column_to_rownames("sample")),
  show_rownames = FALSE,
  main = paste0("Heatmap (top ", top_n, " variable proteins)\nlog2 + median norm + MNAR imputed")
)
)

# PCA on samples (columns)
pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
pca_df <- data.frame(
  sample = rownames(pca$x),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2]
) %>% left_join(sample_info, by = "sample")

print (
ggplot(pca_df, aes(PC1, PC2, shape = group)) +
  geom_point(size = 3) +
  geom_text(aes(label = sample), vjust = -0.8, size = 3) +
  labs(title = "PCA (log2 + median norm + MNAR imputed)")
)

## =========================
## 7) Save outputs next to the input file
## =========================
write_csv(dat_log, "combined_protein_log2.csv")
write_csv(dat_norm, "combined_protein_log2_medianNorm.csv")
write_csv(dat_imp, "combined_protein_log2_medianNorm_MNARimputed.csv")

message("Done. Outputs written to: ", out_dir)
