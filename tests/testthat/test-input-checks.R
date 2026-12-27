example_prefix <- function() {
  file.path(system.file("extdata", package = "MCScanX.gggenomes"), "example")
}

parse_example <- function(prefix = example_prefix()) {
  suppressMessages(parse_MCScanX(prefix, out = withr::local_tempfile()))
}

legend_names <- function(p) {
  p$scales$get_scales("fill")$breaks
}

test_that("flank must be a finite whole number", {
  syn <- parse_example()
  for (flank in list(2.5, Inf, -1, NA_real_, c(1, 2), "4")) {
    expect_error(find_regions(syn, "spA_g012", flank = flank), "whole number")
  }
  expect_no_error(find_regions(syn, "spA_g012", flank = 0))
})

test_that("a region needs digits on both sides, but may have commas", {
  syn <- parse_example()
  expect_error(find_regions(syn, "spA_Chr1:,-10000"), "chromosome:start-end")
  expect_error(find_regions(syn, "spA_Chr1:10000-,"), "chromosome:start-end")
  expect_equal(
    find_regions(syn, "spA_Chr1:45,704-91,698")$regions,
    find_regions(syn, "spA_Chr1:45704-91698")$regions
  )
})

test_that("colours, shorten and labels of the wrong form are errors", {
  found <- find_regions(parse_example(), "spA_g012", flank = 4)
  expect_error(
    plot_synteny(found, colours = c("red", "blue"), font = "sans"),
    "three colours"
  )
  expect_error(
    plot_synteny(found, shorten = "not_a_function", font = "sans"),
    "shorten must be a function"
  )
  for (bad in list(
    "Species a",
    c("Species a", spB_Chr1 = "Species b"),
    c(spA_Chr1 = "Species a", spA_Chr1 = "Species a2")
  )) {
    expect_error(
      plot_synteny(found, labels = bad, font = "sans"),
      "uniquely named by genome"
    )
  }
})

test_that("labels for genomes that do not exist give a warning", {
  found <- find_regions(parse_example(), "spA_g012", flank = 4)
  # ゲノム名は、genome を指定していないので染色体名と同じ
  expect_warning(
    plot_synteny(found, labels = c(spA_Chr1 = "Species a", spA = "Species a"), font = "sans"),
    'no such genome in labels: "spA"',
    fixed = TRUE
  )
  # 図に出ていないゲノムの名前があってもよい
  labels <- c(spA_Chr1 = "Species a", spB_Chr1 = "Species b", spC_Chr1 = "Species c")
  expect_no_warning(plot_synteny(found, show = 1:2, labels = labels, font = "sans"))
})

test_that("the legend names the focal gene as the figure does", {
  found <- find_regions(parse_example(), "spA_g012", flank = 4)
  # spA_g011 と spA_g012 の短縮名が重なるので、どちらも元の ID で表示される
  collide <- \(id) sub("_g01[12]$", "_SAME", id)
  p <- plot_synteny(found, shorten = collide, font = "sans")
  expect_match(legend_names(p), "(spA_g012)", fixed = TRUE, all = FALSE)

  p <- plot_synteny(found, shorten = \(id) sub("^sp._", "", id), font = "sans")
  expect_match(legend_names(p), "(g012)", fixed = TRUE, all = FALSE)
})

test_that("genome must be NULL or a single regular expression", {
  for (bad in list(123, NA_character_, c("^spA", "^spB"))) {
    expect_error(
      parse_MCScanX(example_prefix(), out = withr::local_tempfile(), genome = bad),
      "single regular expression"
    )
  }
})

test_that("pairs of a block without a header are an error", {
  prefix <- withr::local_tempfile()
  for (ext in c(".gff", ".tandem", ".collinearity")) {
    file.copy(paste0(example_prefix(), ext), paste0(prefix, ext))
  }
  expect_no_error(parse_example(prefix))
  cat(
    "999-  0:\tspA_g001\tspB_g005\t  1e-50\n",
    file = paste0(prefix, ".collinearity"),
    append = TRUE
  )
  expect_error(parse_example(prefix), "block 999")
})

test_that("blank lines in .collinearity are ignored", {
  prefix <- withr::local_tempfile()
  for (ext in c(".gff", ".tandem", ".collinearity")) {
    file.copy(paste0(example_prefix(), ext), paste0(prefix, ext))
  }
  cat("\n  \n \t\n", file = paste0(prefix, ".collinearity"), append = TRUE)
  expect_equal(
    tibble::as_tibble(parse_example(prefix)$links),
    tibble::as_tibble(parse_example()$links)
  )
})

test_that("a saved result works if links is a tibble, and otherwise the error says what to do", {
  reload <- function(x) {
    path <- withr::local_tempfile(fileext = ".rds")
    saveRDS(x, path)
    readRDS(path)
  }
  syn <- parse_example()
  found <- find_regions(syn, "spA_g012", flank = 4)
  expect_error(find_regions(reload(syn), "spA_g012"), "run parse_MCScanX() again", fixed = TRUE)
  expect_error(plot_synteny(reload(found), font = "sans"), "run parse_MCScanX() again", fixed = TRUE)

  syn$links <- tibble::as_tibble(syn$links)
  again <- find_regions(reload(syn), "spA_g012", flank = 4)
  expect_equal(again$regions, found$regions)
  expect_no_error(plot_synteny(reload(again), font = "sans"))
})

test_that("prefix and out must be single paths", {
  for (bad in list(123, NA_character_, c("a", "b"))) {
    expect_error(parse_MCScanX(bad, out = NULL), "prefix must be a single path")
    expect_error(parse_MCScanX(example_prefix(), out = bad), "out must be NULL or a single path")
  }
})

test_that("duplicate block numbers in .collinearity are an error", {
  prefix <- withr::local_tempfile()
  for (ext in c(".gff", ".tandem", ".collinearity")) {
    file.copy(paste0(example_prefix(), ext), paste0(prefix, ext))
  }
  collinearity <- paste0(prefix, ".collinearity")
  lines <- readr::read_lines(collinearity)
  # 2 つ目のブロックの番号を 0 に変えて重複させる
  lines <- sub("^## Alignment 1:", "## Alignment 0:", lines)
  readr::write_lines(lines, collinearity)
  expect_error(parse_example(prefix), "duplicate block numbers")
})

test_that("coordinates above the 32-bit integer limit are read and written as whole numbers", {
  prefix <- withr::local_tempfile()
  for (ext in c(".gff", ".tandem", ".collinearity")) {
    file.copy(paste0(example_prefix(), ext), paste0(prefix, ext))
  }
  gff <- paste0(prefix, ".gff")
  offset <- 2.5e9
  genes <- readr::read_tsv(gff, col_names = c("chr", "gene", "start", "end"), col_types = "ccdd")
  genes$start <- genes$start + offset
  genes$end <- genes$end + offset
  readr::write_tsv(genes, gff, col_names = FALSE)

  out <- withr::local_tempfile()
  syn <- suppressMessages(parse_MCScanX(prefix, out = out, genome = "^[^_]+"))
  expect_equal(min(syn$genes$start), min(genes$start))

  # 書き出した TSV の座標列に小数点が付かないことを確認
  coord_cols <- list(
    genes = c("start", "end"),
    blocks = c("start1", "end1", "start2", "end2"),
    links = c("start1", "end1", "start2", "end2")
  )
  for (table in names(coord_cols)) {
    raw <- readr::read_tsv(
      paste0(out, "_", table, ".tsv.gz"),
      col_types = readr::cols(.default = readr::col_character()),
      n_max = 5
    )
    coords <- unlist(raw[coord_cols[[table]]], use.names = FALSE)
    expect_true(all(grepl("^[0-9]+$", coords)))
  }

  found <- find_regions(syn, "spA_g012", flank = 4)
  expect_match(found$regions$region[1], "^spA_Chr1:25000")
})

test_that("tandem arrays never cross chromosome boundaries", {
  genes <- tibble::tibble(
    genome = c("spA", "spA"),
    chr = c("spA_Chr1", "spA_Chr2"),
    order = c(1L, 1L),
    gene = c("g1", "g2"),
    start = c(100, 100),
    end = c(200, 200)
  )
  tandem <- tibble::tibble(gene1 = "g1", gene2 = "g2")
  marked <- mark_tandem_arrays(genes, tandem)
  expect_true(all(is.na(marked$array)))
})

test_that("runs_opposite() handles single pairs, ties and reversed orders", {
  expect_false(runs_opposite(1:5, 1:5, rep("plus", 5)))
  expect_true(runs_opposite(1:5, 5:1, rep("plus", 5)))
  expect_true(runs_opposite(1L, 1L, "minus"))
  expect_false(runs_opposite(1L, 1L, "plus"))
  expect_true(runs_opposite(c(1L, 1L), c(1L, 2L), c("minus", "minus")))
})
