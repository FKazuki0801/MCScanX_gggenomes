dir <- system.file("extdata", package = "MCScanX.gggenomes")
parse_strand <- function(strand) {
  suppressMessages(parse_MCScanX(
    file.path(dir, "example"),
    out = withr::local_tempfile(),
    genome = "^[^_]+",
    strand = strand
  ))
}
bed <- file.path(dir, "example.bed")
syn <- parse_strand(bed)

# 遺伝子ごとに 1 行の GFF3。attributes で ID の書き方を変える
local_gff3 <- function(genes, attributes, strand = genes$strand, env = parent.frame()) {
  path <- withr::local_tempfile(fileext = ".gff3", .local_envir = env)
  writeLines(
    c(
      "##gff-version 3",
      paste(genes$chr, "x", "gene", genes$start, genes$end, ".", strand, ".", attributes, sep = "\t"),
      "##FASTA", ">spA_Chr1", "ACGT"
    ),
    path
  )
  path
}

gene_layer_data <- function(p) {
  is_gene <- vapply(p$layers, \(layer) inherits(layer$geom, "GeomGene"), logical(1))
  lapply(which(is_gene), \(i) ggplot2::layer_data(p, i))
}

test_that("the strand is NA unless it is given, and is written to the table of genes", {
  expect_true(all(is.na(parse_strand(NULL)$genes$strand)))
  out <- withr::local_tempfile()
  suppressMessages(parse_MCScanX(file.path(dir, "example"), out = out, strand = bed))
  written <- readr::read_tsv(paste0(out, "_genes.tsv.gz"), show_col_types = FALSE)
  expected <- readr::read_tsv(bed, col_names = FALSE, show_col_types = FALSE)
  expect_equal(written$strand[match(expected$X4, written$gene)], expected$X6)
})

test_that("GFF3 IDs are matched with different attributes and prefixes", {
  g <- syn$genes
  for (form in c("ID=%s;Note=x", "ID=gene:%s", "ID=gene-%s;x=1", "ID=x.v2.1;Name=%s", "ID=cds-1; protein_id=%s;product=a")) {
    expect_equal(parse_strand(local_gff3(g, sprintf(form, g$gene)))$genes$strand, g$strand)
  }
  # 別の遺伝子を指す属性（mRNA の親や注釈文）とは照合しない
  other <- sprintf("ID=x%d;Parent=%s;Note=%s", seq_along(g$gene), g$gene, g$gene)
  expect_error(parse_strand(local_gff3(g, other)), "no gene ID of <prefix>.gff")
})

test_that("GFF3 files with Windows line ends or gzip give the same strands", {
  g <- syn$genes
  lines <- readLines(local_gff3(g, paste0("ID=", g$gene)))
  windows <- withr::local_tempfile(fileext = ".gff3")
  writeLines(lines, windows, sep = "\r\n")
  zipped <- withr::local_tempfile(fileext = ".gff3.gz")
  con <- gzfile(zipped, "w")
  writeLines(lines, con)
  close(con)
  expect_equal(parse_strand(windows)$genes$strand, g$strand)
  expect_equal(parse_strand(zipped)$genes$strand, g$strand)
})

test_that("GFF3 files with characters that are not UTF-8 are read", {
  g <- syn$genes
  latin1 <- withr::local_tempfile(fileext = ".gff3")
  writeLines(readLines(local_gff3(g, paste0("ID=", g$gene, ";Note=caf\xe9"))), latin1, useBytes = TRUE)
  expect_true(as.raw(0xe9) %in% readBin(latin1, "raw", file.size(latin1)))
  expect_equal(parse_strand(latin1)$genes$strand, g$strand)
})

test_that("sequences at the end of a GFF3 file may have tabs in their header lines", {
  g <- syn$genes
  path <- local_gff3(g, paste0("ID=", g$gene))
  cat(">spB_Chr1\tChr1\tspecies b\nACGT\n", file = path, append = TRUE)
  expect_equal(parse_strand(path)$genes$strand, g$strand)
})

test_that("several files are combined, and genes of unknown strand are reported", {
  g <- syn$genes
  files <- vapply(split(g, g$genome), \(x) local_gff3(x, paste0("ID=", x$gene), env = parent.frame(2)), "")
  expect_equal(parse_strand(unname(files))$genes$strand, g$strand)
  expect_warning(partial <- parse_strand(files[["spA"]]), "strand unknown for 60 of 90 genes")
  expect_equal(is.na(partial$genes$strand), g$genome != "spA")
})

test_that("a gene on both strands or without a strand is not guessed", {
  g <- syn$genes[c(1:nrow(syn$genes), 1), ]
  strand <- g$strand
  strand[nrow(g)] <- setdiff(c("+", "-"), strand[1])
  strand[2] <- "."
  expect_warning(one <- parse_strand(local_gff3(g, paste0("ID=", g$gene), strand)), "unknown for 2 of 90")
  expect_equal(which(is.na(one$genes$strand)), 1:2)
})

test_that("wrong strand files are errors, and nothing is written", {
  out <- withr::local_tempfile()
  parse <- \(strand) parse_MCScanX(file.path(dir, "example"), out = out, strand = strand)
  expect_error(parse("no_such_file.gff3"), "strand file not found")
  expect_error(parse(file.path(dir, "example.gff")), "not a GFF3 file or a BED file")
  empty <- withr::local_tempfile(lines = "##gff-version 3")
  expect_error(parse(empty), "not a GFF3 file or a BED file")
  for (bad in list(1, NA_character_, character())) expect_error(parse(bad), "strand must be")
  expect_length(Sys.glob(paste0(out, "_*")), 0)
})

test_that("arrows point in the direction of transcription, also in reversed tracks", {
  found <- find_regions(syn, "spA_g012", flank = 8)
  p <- plot_synteny(found, font = "sans")
  shown <- read_tracks(found)$genes
  drawn <- gggenomes::pull_genes(p)
  i <- match(drawn$feat_id, shown$gene)
  expect_setequal(shown$flip, c(TRUE, FALSE))
  expect_equal(drawn$x < drawn$xend, (shown$strand[i] == "+") != shown$flip[i])
  expect_length(gene_layer_data(p), 1)
  expect_no_error(ggplot2::ggsave(withr::local_tempfile(fileext = ".pdf"), p, width = 330, height = 203, units = "mm"))
})

test_that("genes of unknown strand are boxes next to arrows", {
  spA <- syn$genes[syn$genes$genome == "spA", ]
  mixed <- suppressWarnings(parse_strand(local_gff3(spA, paste0("ID=", spA$gene))))
  found <- find_regions(mixed, "spA_g012", flank = 8)
  shown <- read_tracks(found)$genes
  p <- plot_synteny(found, font = "sans")
  expect_equal(unname(vapply(gene_layer_data(p), nrow, 1L)), c(sum(shown$genome != "spA"), sum(shown$genome == "spA")))
  sizes <- lapply(Filter(\(layer) inherits(layer$geom, "GeomGene"), p$layers), \(layer) layer$geom_params$sizes)
  expect_equal(unname(sizes[[1]][2:3]), c(0, 0))
  expect_true(all(sizes[[2]][2:3] > 0))
})
