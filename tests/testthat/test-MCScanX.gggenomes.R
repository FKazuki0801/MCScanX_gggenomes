dir <- system.file("extdata", package = "MCScanX.gggenomes")
out <- file.path(tempdir(), "example")
syn <- suppressMessages(parse_MCScanX(
  file.path(dir, "example"),
  out = out
))
tracks <- c(spB = 1, spA = 1, spC = 1)

# 例のファイルを書き換えて試すための、一時フォルダのコピー
local_example <- function(env = parent.frame()) {
  tmp <- withr::local_tempdir(.local_envir = env)
  file.copy(list.files(dir, full.names = TRUE), tmp)
  file.path(tmp, "example")
}

test_that("parse_MCScanX() returns genes with tandem arrays and links in both directions", {
  in_array <- syn$genes$gene[!is.na(syn$genes$array)]
  expect_equal(in_array, c("spA_g011", "spA_g012"))
  expect_equal(unique(syn$genes$genome), c("spA", "spB", "spC"))
  expect_equal(nrow(syn$links), 2 * 54)
  expect_setequal(syn$links$gene1, syn$links$gene2)
})

test_that("parse_MCScanX() writes the three tables", {
  read <- \(table) readr::read_tsv(paste0(out, "_", table, ".tsv.gz"), show_col_types = FALSE)
  expect_equal(nrow(read("genes")), 90)
  expect_equal(nrow(read("links")), 54)
  blocks <- read("blocks")
  expect_equal(blocks$orientation, c("plus", "minus"))
  spC <- syn$genes[syn$genes$genome == "spC" & syn$genes$order %in% c(1:30)[-c(26, 20, 11)], ]
  expect_equal(c(blocks$start2[2], blocks$end2[2]), c(min(spC$start), max(spC$end)))
})

test_that("genome names are the chromosome names without _Chr and the number", {
  prefix <- local_example()
  for (file in paste0(prefix, c(".gff", ".collinearity"))) {
    readr::write_lines(gsub("_Chr1", "01", readr::read_lines(file)), file)
  }
  short <- suppressMessages(parse_MCScanX(prefix))
  expect_equal(unique(short$genes$genome), c("spA", "spB", "spC"))
})

test_that("parse_MCScanX() warns without a tandem file", {
  prefix <- local_example()
  file.remove(paste0(prefix, ".tandem"))
  expect_warning(suppressMessages(parse_MCScanX(prefix)), "tandem")
})

test_that("parse_MCScanX() stops at truncated or mismatched files and writes nothing", {
  prefix <- local_example()
  collinearity <- paste0(prefix, ".collinearity")
  lines <- readr::read_lines(collinearity)
  readr::write_lines(head(lines, -1), collinearity)
  expect_error(parse_MCScanX(prefix), "incomplete block")
  readr::write_lines(sub("spB_g007", "other", lines), collinearity)
  expect_error(parse_MCScanX(prefix), "not in <prefix>.gff, e.g. other")
  expect_length(Sys.glob(paste0(prefix, "_*")), 0)
})

test_that("find_regions() orders the tracks and flips the reversed region", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 4)
  expect_equal(reg$regions$genome, names(tracks))
  expect_equal(reg$regions$flip, c(FALSE, FALSE, TRUE))
})

test_that("the focal range ends at collinear genes", {
  # 7 +/- 2 は 5 番（相手なし）で終わるので、4 番まで広がる
  reg <- find_regions(syn, "spA_g007", tracks, flank = 2)
  expect_equal(range(reg$genes$order[reg$genes$genome == "spA"]), c(4, 9))
})

test_that("a region and a gene focus select the same genes", {
  g <- syn$genes[syn$genes$gene == "spA_g008", ]
  by_region <- find_regions(syn, paste0(g$chr, ":", g$start, "-", g$end), tracks, flank = 3)
  by_gene <- find_regions(syn, "spA_g008", tracks, flank = 3)
  expect_equal(by_region$genes, by_gene$genes)
})

test_that("find_regions() rejects a wrong focus or wrong tracks", {
  expect_error(find_regions(syn, "no_such_gene", tracks), "no gene matches")
  expect_error(find_regions(syn, "spA_g008", c(spB = 1)), "genome of the focus")
  expect_error(find_regions(syn, "spA_g008", c(spX = 1)), "unknown genome")
})

test_that("focal partners, tandem copies and genes without a partner are told apart", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 8)
  focal <- focal_partners(reg$genes, reg$pairs, reg$focus)
  expect_setequal(focal$gene, c("spA_g012", "spB_g012", "spC_g019"))
  genes <- gene_table(reg$genes, reg$pairs, focal, identity, "red")
  priority <- setNames(genes$priority, genes$feat_id)
  expect_equal(unname(priority[c("spA_g012", "spA_g011", "spA_g005")]), 1:3)
})

test_that("colliding short names fall back to the full ID", {
  reg <- find_regions(syn, "spA_g008", tracks, flank = 2)
  genes <- gene_table(reg$genes, reg$pairs, reg$genes[0, c("track", "gene")], \(x) "same", "red")
  expect_equal(genes$short_id, genes$feat_id)
})

test_that("plot_synteny() returns a ggplot that can be saved", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 4)
  p <- plot_synteny(reg, labels = c(spA = "Species a"), font = "sans")
  expect_s3_class(p, "ggplot")
  pdf <- withr::local_tempfile(fileext = ".pdf")
  expect_no_error(ggplot2::ggsave(pdf, p, width = 330, height = 203, units = "mm"))
})

# 染色体ごとの遺伝子数と、ペア（相手の染色体、注目側の順位、相手側の順位）から作る小さなデータ
toy_syn <- function(n, pairs) {
  genes <- tibble::tibble(chr = rep(names(n), n), order = sequence(n)) |>
    dplyr::mutate(
      genome = sub("[0-9]+$", "", chr),
      gene = paste0(chr, "_", order),
      start = order * 1000L,
      end = start + 500L,
      array = NA_integer_
    )
  links <- tibble::tibble(
    block = 0L,
    block_pairs = nrow(pairs),
    orientation = "plus",
    gene1 = paste0("spA1_", pairs$a),
    gene2 = paste0(pairs$chr, "_", pairs$b)
  )
  list(
    genes = genes,
    links = dplyr::bind_rows(links, dplyr::rename(links, gene1 = "gene2", gene2 = "gene1"))
  )
}

test_that("the focal range is not extended by more than max_gap", {
  # 1 番は遠くにあるが、相手は注目領域の相手のすぐ隣にある
  pairs <- data.frame(a = c(1, 296:304), chr = "spB1", b = c(95, 96:104))
  far <- toy_syn(c(spA1 = 400, spB1 = 200), pairs)
  expect_warning(
    reg <- find_regions(far, "spA1_300", c(spB = 1, spA = 1), flank = 10),
    "within max_gap"
  )
  expect_equal(range(reg$genes$order[reg$genes$genome == "spA"]), c(290, 310))
  expect_warning(
    find_regions(far, "spA1_300", c(spB = 1, spA = 1), flank = 4),
    NA
  )
})

test_that("the focal range ends at partners of the drawn region when the ranks change", {
  # flank の範囲では spB1 が 1 位だが、範囲を広げると spB2 が 1 位になる
  pairs <- rbind(
    data.frame(a = c(40, 46:50, 56), chr = "spB1", b = 101:107),
    data.frame(a = c(39, 41:44, 51:54, 57), chr = "spB2", b = 101:110)
  )
  swap <- toy_syn(c(spA1 = 100, spB1 = 200, spB2 = 200), pairs)
  expect_no_warning(
    reg <- find_regions(swap, "spA1_50", c(spB = 1, spA = 1), flank = 5)
  )
  expect_equal(reg$regions$chr, c("spB2", "spA1"))
  focal_track <- reg$genes[reg$genes$genome == "spA", ]
  expect_equal(range(focal_track$order), c(39, 57))
  expect_true(all(c("spA1_39", "spA1_57") %in% reg$pairs$gene2))
})

test_that("a focus without any partner gives only the package's own warnings", {
  alone <- toy_syn(c(spA1 = 50, spB1 = 50), data.frame(a = 1, chr = "spB1", b = 1))
  warnings <- capture_warnings({
    reg <- find_regions(alone, "spA1_30", c(spB = 1, spA = 1), flank = 3)
    plot_synteny(reg, font = "sans")
  })
  expect_match(warnings, "within max_gap|fewer regions", all = TRUE)
  expect_equal(nrow(reg$candidates), 0)
})

test_that("find_regions() rejects more than one focus", {
  expect_error(find_regions(syn, c("spA_g008", "spA_g012"), tracks), "single gene ID")
})

test_that("labels may contain quotes and backslashes", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 4)
  p <- plot_synteny(reg, labels = c(spA = "S. a 'x' \\ y"), font = "sans")
  pdf <- withr::local_tempfile(fileext = ".pdf")
  expect_no_error(ggplot2::ggsave(pdf, p, width = 330, height = 203, units = "mm"))
})

test_that("the scale bar uses the chosen font", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 4)
  p <- plot_synteny(reg, font = "serif")
  expect_equal(p$theme$gggenomes.scalebar.text$family, "serif")
})

test_that("every gene has a black outline", {
  reg <- find_regions(syn, "spA_g012", tracks, flank = 4)
  p <- plot_synteny(reg, font = "sans")
  is_gene <- vapply(p$layers, \(layer) inherits(layer$geom, "GeomGene"), logical(1))
  expect_equal(sum(is_gene), 1)
  drawn <- ggplot2::layer_data(p, which(is_gene))
  expect_equal(nrow(drawn), nrow(reg$genes))
  expect_equal(unique(drawn$colour), "black")
})
