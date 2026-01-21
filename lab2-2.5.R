suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
})

dat_imp <- readr::read_csv("combined_protein_log2_medianNorm_MNARimputed.csv", show_col_types = FALSE)

samples <- c(
  "RAT_NP_1 Intensity", "RAT_NP_2 Intensity", "RAT_NP_3 Intensity",
  "RAT_SP_1 Intensity", "RAT_SP_2 Intensity", "RAT_SP_3 Intensity"
)

# group labels in the same order as `samples`
group <- factor(c("NP","NP","NP","SP","SP","SP"), levels = c("NP","SP"))

## -------------------------
## 1) Build expression matrix
## -------------------------
# dat_imp must be log2 + normalized + imputed already
stopifnot(all(samples %in% colnames(dat_imp)))
stopifnot("Protein" %in% colnames(dat_imp))

expr <- dat_imp %>%
  select(Protein, all_of(samples)) %>%
  mutate(across(all_of(samples), as.numeric))

mat <- as.matrix(expr[, samples])
rownames(mat) <- make.unique(as.character(expr$Protein))

## -------------------------
## 2) limma model + test
## -------------------------
design <- model.matrix(~ 0 + group)   # no intercept
colnames(design) <- levels(group)     # NP, SP

fit <- lmFit(mat, design)
contrast <- makeContrasts(SPvsNP = SP - NP, levels = design)
fit2 <- contrasts.fit(fit, contrast)
fit2 <- eBayes(fit2)

res <- topTable(fit2, coef = "SPvsNP", number = Inf, sort.by = "P") %>%
  rownames_to_column("Protein") %>%
  as_tibble()

# limma gives:
#   logFC = log2 fold change (SP - NP)
#   P.Value = raw p-value
#   adj.P.Val = BH-adjusted p-value

## -------------------------
## 3) Call DEPs with thresholds
## -------------------------
log2fc_thresh <- 1.5
padj_thresh <- 0.05

deps <- res %>%
  mutate(
    is_DEP = (adj.P.Val < padj_thresh) & (abs(logFC) >= log2fc_thresh),
    direction = case_when(
      is_DEP & logFC >=  log2fc_thresh ~ "Up in SP",
      is_DEP & logFC <= -log2fc_thresh ~ "Up in NP",
      TRUE ~ "Not significant"
    )
  )

final_deps <- deps %>%
  filter(is_DEP) %>%
  arrange(adj.P.Val)

# Save the final list
write_csv(final_deps, "DEPs_limma_SPvsNP_adjP0.05_log2FC1.5.csv")

message("DEPs found: ", nrow(final_deps))

## -------------------------
## 4) Volcano plot
## -------------------------
volcano_df <- deps %>%
  mutate(negLog10AdjP = -log10(adj.P.Val))

print (
ggplot(volcano_df, aes(x = logFC, y = negLog10AdjP)) +
  geom_point(aes(alpha = is_DEP), size = 1.8) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed") +
  labs(
    title = "Volcano plot: SP vs NP (limma, BH-adjusted)",
    x = "log2 fold change (SP - NP)",
    y = "-log10(adj. p-value)"
  ) +
  guides(alpha = "none")
)

# Optional: label top hits (smallest adj p)
top_to_label <- final_deps %>% slice_head(n = 10)
if (nrow(top_to_label) > 0) {
  suppressPackageStartupMessages(library(ggrepel))
  print (
  ggplot(volcano_df, aes(x = logFC, y = -log10(adj.P.Val))) +
    geom_point(aes(color = direction), size = 1.8) +
    geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed") +
    geom_hline(yintercept = -log10(padj_thresh), linetype = "dashed") +
    ggrepel::geom_text_repel(
      data = top_to_label,
      aes(label = Protein),
      max.overlaps = 50,
      size = 3
    ) +
    labs(
      title = "Volcano plot (labeled top 10 DEPs)",
      x = "log2 fold change (SP - NP)",
      y = "-log10(adj. p-value)"
    )
  )
}
