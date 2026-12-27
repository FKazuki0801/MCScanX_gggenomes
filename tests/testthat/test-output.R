dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- parse_MCScanX(
  file.path(dir, "example"),
  out = NULL,
  genome = "^[^_]+",
  strand = file.path(dir, "example.bed")
)
found <- find_regions(syn, "spA_g012", flank = 4)

test_that("gene_pairs() lists each pair between the regions once, with positions", {
  pairs <- gene_pairs(found)
  links <- tibble::as_tibble(syn$links)
  expect_false(any(duplicated(pairs[c("gene1", "gene2")])))
  expect_true(all(paste(pairs$gene1, pairs$gene2) %in% paste(links$gene1, links$gene2)))
  # 領域ごとの遺伝子の数が、一覧の数と合う
  for (i in 2:3) {
    between <- pairs[pairs$region1 == 1 & pairs$region2 == i, ]
    expect_equal(length(unique(between$gene1)), found$regions$n_genes[i])
    expect_equal(length(unique(between$gene2)), found$regions$n_partners[i])
  }
  for (side in 1:2) {
    listed <- pairs[paste0(c("genome", "gene", "chr", "start", "end", "strand"), side)]
    names(listed) <- sub("[12]$", "", names(listed))
    expect_equal(listed, syn$genes[match(listed$gene, syn$genes$gene), names(listed)])
  }
})

test_that("gene_pairs() follows show", {
  pairs <- gene_pairs(found, show = c(3, 1, 2))
  # 例のデータには、2 番と 3 番の領域を直接結ぶペアがない
  expect_equal(unique(paste(pairs$region1, pairs$region2)), c("3 1", "1 2"))
  expect_false(is.unsorted(pairs$start1[pairs$region1 == 3 & pairs$region2 == 1]))
  # 1 番は書かなくても入る
  expect_equal(gene_pairs(found, show = 3), gene_pairs(found, show = c(1, 3)))
  expect_error(gene_pairs(found, show = 9), "region numbers")
  expect_error(gene_pairs(found, show = "2"), "region numbers")
  expect_error(gene_pairs(syn), "find_regions")
})

test_that("gene_pairs() gives an empty table with the same columns if there are no pairs", {
  none <- gene_pairs(found, show = 1)
  expect_equal(nrow(none), 0)
  expect_named(none, names(gene_pairs(found)))
})

test_that("save_synteny() sets the size from the number of tracks", {
  # PNG の先頭にある幅と高さ（ピクセル）を mm に直す
  size_mm <- function(...) {
    path <- withr::local_tempfile(fileext = ".png")
    expect_equal(save_synteny(..., file = path), path)
    pixels <- readBin(readBin(path, "raw", 24)[17:24], "integer", 2, size = 4, endian = "big")
    round(pixels / 300 * 25.4)
  }
  two <- plot_synteny(found, show = 2, font = "sans")
  expect_equal(size_mm(two), c(330, 143))
  expect_equal(size_mm(two + ggplot2::labs(title = "a"), height = 160), c(330, 160))
  expect_equal(size_mm(plot_synteny(found, font = "sans")), c(330, 203))
  expect_equal(figure_height(1), 99)
  expect_equal(figure_height(4), 255)
})

test_that("save_synteny() writes PDF, and rejects other plots and sizes", {
  skip_if_not(has_cairo(), "Cairo is not available")
  p <- plot_synteny(found, show = 2, font = "sans")
  path <- withr::local_tempfile(fileext = ".pdf")
  save_synteny(p, path)
  expect_equal(readBin(path, "raw", 4), charToRaw("%PDF"))
  expect_error(save_synteny(ggplot2::ggplot(), path), "plot_synteny")
  for (height in list(0, Inf, "143", c(1, 2))) {
    expect_error(save_synteny(p, path, height = height), "height must be")
  }
})

test_that("save_synteny() does not leave an old PDF in place without an error if Cairo is missing", {
  p <- plot_synteny(found, show = 2, font = "sans")
  local_mocked_bindings(has_cairo = \() FALSE)
  expect_error(save_synteny(p, withr::local_tempfile(fileext = ".PDF")), "cannot load Cairo")
  expect_no_error(save_synteny(p, withr::local_tempfile(fileext = ".png")))
})
