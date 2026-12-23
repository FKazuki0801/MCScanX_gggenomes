# spA_g011 と spA_g012 はタンデム重複で、MCScanX のペアは代表の spA_g012 にだけある
dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- suppressMessages(parse_MCScanX(
  file.path(dir, "example"),
  out = file.path(tempdir(), "tandem-focus")
))

focal_genes <- function(found, focus = found$focus) {
  tracks <- read_tracks(found, focus = focus)
  sort(unique(focal_partners(tracks$genes, tracks$pairs, focus)$gene))
}

test_that("a tandem copy without pairs of its own has the partners of its array", {
  found <- find_regions(syn, "spA_g011", flank = 4)
  expect_equal(found$regions$has_focus, c(NA, TRUE, TRUE))
  expected <- c("spA_g011", "spA_g012", "spB_g012", "spC_g019")
  expect_equal(focal_genes(found), expected)
  expect_equal(focal_genes(found, "spA_g012"), expected)
})

test_that("a partner is highlighted with its whole tandem array", {
  found <- find_regions(syn, "spB_g012", flank = 4)
  expect_equal(focal_genes(found), c("spA_g011", "spA_g012", "spB_g012"))
})

test_that("a gene without tandem duplicates is highlighted without its neighbours", {
  found <- find_regions(syn, "spA_g013", flank = 4)
  expect_equal(focal_genes(found), c("spA_g013", "spB_g013", "spC_g018"))
})

test_that("the legend tells a focal array from a single focal gene", {
  focal_class <- function(gene, show = 1:3) {
    p <- plot_synteny(find_regions(syn, gene, flank = 4), show, font = "sans")
    grep("^Focal", p$scales$get_scales("fill")$breaks, value = TRUE)
  }
  expect_equal(focal_class("spA_g011"), "Focal tandem array (spA_g011) & collinear partners")
  expect_equal(focal_class("spA_g013"), "Focal gene (spA_g013) & collinear partners")
  # 相手のトラックがないときは、コピーが複数あっても相手があるとは書かない
  expect_equal(focal_class("spA_g011", 1), "Focal tandem array (spA_g011)")
})

test_that("the region around a gene includes its whole tandem array even if flank is small", {
  found <- find_regions(syn, "spA_g011", flank = 0)
  array <- syn$genes[syn$genes$gene %in% c("spA_g011", "spA_g012"), ]
  expect_equal(
    found$regions$region[1],
    paste0("spA_Chr1:", min(array$start), "-", max(array$end))
  )
  expect_equal(found$regions$has_focus, c(NA, TRUE, TRUE))
  # タンデム重複のない遺伝子の範囲は変わらない
  expect_equal(find_regions(syn, "spA_g013", flank = 0)$regions$n_genes, c(NA, 1, 1))
})
