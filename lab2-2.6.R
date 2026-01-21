suppressPackageStartupMessages({
  library(tidyverse)
})

deps <- readr::read_csv("DEPs_limma_SPvsNP_adjP0.05_log2FC1.5.csv", show_col_types = FALSE)

# Background: use the measured proteome after preprocessing (dat_f exists because 2.4 ran earlier)
# If you prefer, you can read from a file instead:
# dat_f <- readr::read_tsv("combined_protein.tsv", show_col_types = FALSE)

pick_id_col <- function(df, candidates) {
  hit <- intersect(candidates, names(df))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

# Choose the best available identifier column in YOUR data
id_candidates <- c("Gene", "Gene.names", "Gene Names", "GeneName", "Symbol", "gene", "Protein", "Protein ID", "Accession")

dep_id_col <- pick_id_col(deps, id_candidates)
if (is.null(dep_id_col)) stop("No usable identifier column found in DEP table.")

dep_genes <- deps %>%
  transmute(gene = .data[[dep_id_col]]) %>%
  mutate(gene = str_trim(as.character(gene))) %>%
  filter(!is.na(gene), gene != "") %>%
  distinct()

bg_id_col <- pick_id_col(dat_f, id_candidates)
if (is.null(bg_id_col)) stop("No usable identifier column found in background table (dat_f).")

bg_genes <- dat_f %>%
  transmute(gene = .data[[bg_id_col]]) %>%
  mutate(gene = str_trim(as.character(gene))) %>%
  filter(!is.na(gene), gene != "") %>%
  distinct()

write_csv(dep_genes, "DEP_gene_list.csv")
write_csv(bg_genes,  "Background_gene_list.csv")

message("DEP ID column used: ", dep_id_col)
message("Background ID column used: ", bg_id_col)
