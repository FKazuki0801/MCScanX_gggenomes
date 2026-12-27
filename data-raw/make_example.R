# Synthetic MCScanX result for the examples and tests (no real genome); run from the package root
library(dplyr)
library(readr)

n <- 30L
# spB は spA と同じ並び、spC は逆向き。spA の 11-12 番はタンデム重複、5 番と 20 番は相手がない
genome_table <- function(genome, seed) {
  set.seed(seed)
  start <- cumsum(sample(3000:9000, n))
  tibble(
    chr = paste0(genome, "_Chr1"),
    gene = sprintf("%s_g%03d", genome, seq_len(n)),
    start = start,
    end = start + sample(800:2800, n)
  )
}
genes <- bind_rows(genome_table("spA", 1), genome_table("spB", 2), genome_table("spC", 3))

write_tsv(genes, "inst/extdata/example.gff", col_names = FALSE)
paired <- setdiff(seq_len(n), c(5, 11, 20))
block <- function(id, other, partner, orientation) {
  c(
    sprintf(
      "## Alignment %d: score=1350.0 e_value=1e-100 N=%d spA_Chr1&%s_Chr1 %s",
      id, length(paired), other, orientation
    ),
    sprintf("%3d-%3d:\tspA_g%03d\t%s_g%03d\t  1e-50", id, seq_along(paired) - 1L, paired, other, partner)
  )
}
write_lines(
  c(
    "############### Parameters ###############",
    "# MATCH_SIZE: 5",
    "##########################################",
    block(0L, "spB", paired, "plus"),
    block(1L, "spC", n + 1L - paired, "minus")
  ),
  "inst/extdata/example.collinearity"
)
write_lines("spA_g011,spA_g012", "inst/extdata/example.tandem")

# 転写の向き。spB は spA と同じ、spC は全体が逆向き。spB の 9 番だけは、局所的な逆位の例として逆にする
set.seed(4)
strand_spA <- sample(c("+", "-"), n, replace = TRUE)
opposite <- function(strand) if_else(strand == "+", "-", "+")
strand_spB <- replace(strand_spA, 9, opposite(strand_spA[9]))
strand_spC <- rev(opposite(strand_spA))
genes |>
  mutate(
    start = start - 1L, # BED は 0 始まり
    score = 0L,
    strand = c(strand_spA, strand_spB, strand_spC)
  ) |>
  select(chr, start, end, gene, score, strand) |>
  write_tsv("inst/extdata/example.bed", col_names = FALSE)

# eggNOG-mapper 3 の .emapper.annotations の形。注目遺伝子 spA_g012 とその相手、spA_g010 だけにアノテーションがある
eggnog <- tibble(
  `#query` = c("spA_g012", "spB_g012", "spC_g019", "spA_g010"),
  seed_ortholog = "0000.example",
  evalue = c("1e-100", "1e-98", "1e-95", "1e-20"),
  score = c("300.0", "295.0", "290.0", "90.0"),
  Preferred_name = c("FLC", "FLC", "FLC", "-"),
  GOs = "-",
  PFAMs = c("SRF-TF,K-box", "SRF-TF,K-box", "SRF-TF,K-box", "Pkinase")
)
c(
  "## emapper-3.0.0 (synthetic example)",
  format_tsv(eggnog, escape = "none") |> sub(pattern = "\n$", replacement = ""),
  "## 4 queries scanned"
) |>
  write_lines("inst/extdata/example.emapper.annotations")
