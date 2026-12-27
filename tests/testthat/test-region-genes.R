dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- parse_MCScanX(
  file.path(dir, "example"),
  out = NULL,
  genome = "^[^_]+",
  strand = file.path(dir, "example.bed")
)
found <- find_regions(syn, "spA_g012", flank = 4)
eggnog <- file.path(dir, "example.emapper.annotations")

eggnog_file <- function(..., fileext = ".annotations", env = parent.frame()) {
  path <- withr::local_tempfile(fileext = fileext, .local_envir = env)
  # gzfile() は拡張子にかかわらず圧縮する
  con <- if (endsWith(fileext, ".gz")) gzfile(path, "w") else file(path, "w")
  writeLines(c(...), con)
  close(con)
  path
}

test_that("region_genes() lists every gene of the regions, in the order of show", {
  genes <- region_genes(found, show = c(3, 1))
  expect_named(genes, c("region", "genome", "gene", "chr", "start", "end", "strand"))
  expect_equal(unique(genes$region), c(3, 1))
  for (i in c(1, 3)) {
    listed <- genes[genes$region == i, ]
    expect_equal(listed$gene, genes_in(syn$genes, found$regions$region[i])$gene)
    expect_false(is.unsorted(listed$start))
  }
  # 相手のない遺伝子も載る
  expect_false(all(genes$gene %in% tibble::as_tibble(syn$links)$gene1))
  # 1 番は書かなくても入る
  expect_equal(region_genes(found, show = 3), region_genes(found, show = c(1, 3)))
  expect_error(region_genes(syn), "find_regions")
})

test_that("region_genes() adds the eggNOG-mapper columns without adding or losing genes", {
  plain <- region_genes(found)
  genes <- region_genes(found, eggnog = eggnog)
  expect_equal(genes[names(plain)], plain)
  expect_equal(genes$Preferred_name[genes$gene == "spA_g012"], "FLC")
  expect_equal(genes$PFAMs[genes$gene == "spA_g010"], "Pkinase")
  # "-" も、ファイルにない遺伝子も NA
  expect_true(is.na(genes$Preferred_name[genes$gene == "spA_g010"]))
  expect_true(is.na(genes$PFAMs[genes$gene == "spA_g011"]))
})

test_that("region_genes() reads other versions, gzipped files and several files", {
  v2 <- eggnog_file(
    "## emapper-2.1.12",
    "#query\tDescription\tPFAMs",
    "spA_g012\tMADS-box \"protein\"\tSRF-TF\r",
    fileext = ".gz"
  )
  other <- eggnog_file("#query\tPFAMs", "spB_g012\tK-box")
  genes <- region_genes(found, eggnog = c(v2, other))
  expect_equal(genes$Description[genes$gene == "spA_g012"], "MADS-box \"protein\"")
  expect_equal(genes$PFAMs[genes$gene == "spA_g012"], "SRF-TF")
  expect_equal(genes$PFAMs[genes$gene == "spB_g012"], "K-box")
})

test_that("region_genes() rejects or warns about unusable eggnog files", {
  expect_error(region_genes(found, eggnog = 1), "eggnog must be")
  expect_error(region_genes(found, eggnog = "none.annotations"), "not found")
  expect_error(region_genes(found, eggnog = file.path(dir, "example.gff")), "#query")
  expect_error(region_genes(found, eggnog = c(eggnog, eggnog)), "more than one row")
  expect_warning(
    region_genes(found, eggnog = eggnog_file("#query\tPFAMs", "x\tK-box")),
    "IDs must be"
  )
})

test_that("region_genes() adds a table of the user, alone or after eggnog", {
  plain <- region_genes(found)
  own <- data.frame(
    note = c("candidate", "not in the regions"),
    gene = factor(c("spA_g012", "other")),
    start = c(1.5, 2),
    PFAMs = c("own", "own")
  )
  genes <- region_genes(found, annotation = own)
  expect_named(genes, c(names(plain), "note", "start_annotation", "PFAMs"))
  expect_equal(genes[names(plain)], plain)
  expect_equal(genes$note[genes$gene == "spA_g012"], "candidate")
  expect_true(all(is.na(genes$note[genes$gene != "spA_g012"])))
  expect_equal(region_genes(found, annotation = tibble::as_tibble(own)), genes)

  both <- region_genes(found, eggnog = eggnog, annotation = own)
  with_eggnog <- region_genes(found, eggnog = eggnog)
  expect_equal(both[names(with_eggnog)], with_eggnog)
  expect_equal(both$PFAMs_annotation[both$gene == "spA_g012"], "own")

  text <- data.frame(gene = "spA_g012", note = "candidate")
  expect_equal(
    region_genes(found, annotation = polars::as_polars_df(text)),
    region_genes(found, annotation = text)
  )
})

test_that("region_genes() accepts any column names in the user's table", {
  # 関数の中の変数と同じ名前の列
  own <- data.frame(gene = "spA_g012", genes = "a", own = "b", tracks = "c", annotation = "d")
  genes <- region_genes(found, annotation = own)
  expect_equal(nrow(genes), nrow(region_genes(found)))
  expect_equal(as.data.frame(genes[genes$gene == "spA_g012", names(own)]), own)
})

test_that("region_genes() rejects or warns about an unusable annotation table", {
  expect_error(region_genes(found, annotation = "own.tsv"), "data frame")
  expect_error(region_genes(found, annotation = data.frame(id = "spA_g012")), "called gene")
  twice <- data.frame(gene = c("spA_g012", "spA_g012"), domain = c("a", "b"))
  expect_error(region_genes(found, annotation = twice), "more than one row in annotation")
  expect_warning(region_genes(found, annotation = data.frame(gene = "x", note = "y")), "IDs must be")
})
