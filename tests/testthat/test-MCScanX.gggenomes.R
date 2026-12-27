dir <- system.file("extdata", package = "MCScanX.gggenomes")
out <- file.path(tempdir(), "example")
syn <- suppressMessages(parse_MCScanX(
  file.path(dir, "example"),
  out = out,
  genome = "^[^_]+"
))
found <- find_regions(syn, "spA_g012", flank = 8)
# 上から spB、spA（注目領域）、spC
show <- match(c("spB", "spA", "spC"), found$regions$genome)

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
  links <- tibble::as_tibble(syn$links)
  expect_equal(nrow(links), 2 * 54)
  expect_setequal(links$gene1, links$gene2)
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

test_that("parse_MCScanX() writes nothing with out = NULL, and returns the same", {
  prefix <- local_example()
  before <- list.files(dirname(prefix))
  expect_no_message(quiet <- parse_MCScanX(prefix, out = NULL, genome = "^[^_]+"))
  expect_equal(list.files(dirname(prefix)), before)
  expect_equal(quiet$genes, syn$genes)
  expect_equal(tibble::as_tibble(quiet$links), tibble::as_tibble(syn$links))
})

test_that("genome names keep chromosome names by default and can be extracted by regex", {
  raw <- suppressMessages(parse_MCScanX(
    file.path(dir, "example"),
    out = withr::local_tempfile()
  ))
  expect_equal(unique(raw$genes$genome), c("spA_Chr1", "spB_Chr1", "spC_Chr1"))

  # デフォルトでは 2 行目の座標ラベルに染色体名を繰り返さない。labels 指定時は染色体名を付ける
  found_raw <- find_regions(raw, "spA_g012", flank = 4)
  seqs_plain <- seq_table(read_tracks(found_raw)$genes, labels = NULL)
  expect_false(any(grepl(":", seqs_plain$range, fixed = TRUE)))
  seqs_labelled <- seq_table(
    read_tracks(found_raw)$genes,
    labels = c(spA_Chr1 = "Species a")
  )
  expect_match(seqs_labelled$range[1], "^spA_Chr1: ")
  expect_false(grepl(":", seqs_labelled$range[2], fixed = TRUE))

  # 正規表現で抽出でき、一致しない染色体はそのまま残る
  partial <- suppressMessages(parse_MCScanX(
    file.path(dir, "example"),
    out = withr::local_tempfile(),
    genome = "^sp[AB]"
  ))
  expect_equal(unique(partial$genes$genome), c("spA", "spB", "spC_Chr1"))

  # どの染色体にも一致しない場合は警告して染色体名を残す
  expect_warning(
    none <- suppressMessages(parse_MCScanX(
      file.path(dir, "example"),
      out = withr::local_tempfile(),
      genome = "^NOMATCH"
    )),
    "matched no chromosome name"
  )
  expect_equal(unique(none$genes$genome), c("spA_Chr1", "spB_Chr1", "spC_Chr1"))
})

test_that("parse_MCScanX() warns without a tandem file", {
  prefix <- local_example()
  file.remove(paste0(prefix, ".tandem"))
  expect_warning(suppressMessages(parse_MCScanX(prefix)), "tandem")
})

test_that("genes that start at the same position are in the order of MCScanX, by ID", {
  prefix <- local_example()
  gff <- paste0(prefix, ".gff")
  genes <- readr::read_tsv(gff, col_names = c("chr", "gene", "start", "end"), show_col_types = FALSE)
  first <- which(genes$gene == "spA_g011")
  # spA_g011 は spA_g012 と同じ位置から始まり、より長い
  genes$start[first + 1] <- genes$start[first]
  genes$end[first] <- genes$end[first + 1] + 100
  readr::write_tsv(genes, gff, col_names = FALSE)
  readr::write_lines("spA_g012,spA_g013", paste0(prefix, ".tandem"))
  tied <- parse_MCScanX(prefix, out = NULL)$genes
  expect_equal(tied$order[match(c("spA_g011", "spA_g012", "spA_g013"), tied$gene)], 11:13)
  expect_equal(tied$gene[!is.na(tied$array)], c("spA_g012", "spA_g013"))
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

# 染色体ごとの遺伝子数と、ペア（block、両側の染色体と順位、向き）から作る小さなデータ
toy_syn <- function(n, pairs) {
  genes <- tibble::tibble(chr = rep(names(n), n), order = sequence(n)) |>
    dplyr::mutate(
      genome = sub("[0-9]+$", "", chr),
      gene = paste0(chr, "_", order),
      start = order * 1000L,
      end = start + 500L,
      strand = NA_character_,
      array = NA_integer_
    )
  links <- tibble::tibble(
    block = pairs$block,
    block_pairs = as.integer(ave(pairs$block, pairs$block, FUN = length)),
    orientation = pairs$orientation,
    gene1 = paste0(pairs$chr1, "_", pairs$i1),
    gene2 = paste0(pairs$chr2, "_", pairs$i2)
  )
  list(
    genes = genes,
    links = dplyr::bind_rows(links, dplyr::rename(links, gene1 = "gene2", gene2 = "gene1"))
  )
}

toy_block <- function(block, chr1, i1, chr2, i2, orientation = "plus") {
  data.frame(block, chr1, i1, chr2, i2, orientation)
}

test_that("find_regions() lists the given region first, then its partner regions", {
  expect_equal(found$regions$genome[1], "spA")
  expect_setequal(found$regions$genome[-1], c("spB", "spC"))
  # spA の 4-20 番のうち、相手がないのは 5、11、20 番
  expect_equal(found$regions$n_genes, c(NA, 14, 14))
  expect_equal(found$regions$has_focus, c(NA, TRUE, TRUE))
  expect_equal(found$regions$orientation[match(c("spB", "spC"), found$regions$genome)], c("plus", "minus"))
  g <- syn$genes[syn$genes$genome == "spA" & syn$genes$order %in% 4:20, ]
  expect_equal(found$regions$region[1], paste0("spA_Chr1:", min(g$start), "-", max(g$end)))
})

test_that("the regions are printed in full on a narrow screen", {
  withr::local_options(width = 40)
  printed <- paste(capture.output(print(found)), collapse = "\n")
  for (region in found$regions$region) expect_match(printed, region, fixed = TRUE)
})

test_that("a region is used as given, and a gene ID stands for the region around it", {
  again <- find_regions(syn, found$regions$region[1])
  expect_equal(again$regions$region, found$regions$region)
  expect_equal(again$regions$n_genes, found$regions$n_genes)
  expect_equal(again$regions$has_focus, c(NA, NA, NA))

  g <- syn$genes[syn$genes$genome == "spA", ]
  # 3 番の途中から 8 番の途中までなので、使うのは 4-7 番（5 番には相手がない）
  bounds <- format(c(g$end[3] - 1, g$start[8] + 1), big.mark = ",", trim = TRUE)
  cut_off <- find_regions(syn, paste0("spA_Chr1:", bounds[1], "-", bounds[2]))
  expect_equal(cut_off$regions$region[1], paste0("spA_Chr1:", g$end[3] - 1, "-", g$start[8] + 1))
  expect_equal(cut_off$regions$n_genes, c(NA, 3, 3))
  expect_equal(read_tracks(cut_off, 1)$genes$order, 4:7)

  expect_warning(find_regions(syn, found$regions$region[1], flank = 3), "flank is ignored")
})

test_that("a block is never split, and only neighbouring blocks are joined", {
  find <- function(...) {
    toy <- toy_syn(c(spA1 = 200, spB1 = 200), rbind(...))
    find_regions(toy, "spA1_100", flank = 5)$regions
  }
  # 1 つの block は、間がどれだけ空いても分けない
  expect_equal(
    find(toy_block(1L, "spA1", 96:104, "spB1", c(1:4, 160:164)))$region[-1],
    "spB1:1000-164500"
  )
  # 別々の block は、間隔が 25 までならつなぐ
  two <- function(i2) find(toy_block(1L, "spA1", 96:99, "spB1", 1:4), toy_block(2L, "spA1", 100:104, "spB1", i2))
  expect_equal(two(29:33)$region[-1], "spB1:1000-33500")
  expect_equal(two(30:34)$region[-1], c("spB1:30000-34500", "spB1:1000-4500"))
  # 大きな block の範囲の中にある block も、間隔にかかわらず同じ領域にする
  nested <- find(
    toy_block(1L, "spA1", c(96, 104), "spB1", c(1, 150)),
    toy_block(2L, "spA1", 100:101, "spB1", 70:71)
  )
  expect_equal(nested$region[-1], "spB1:1000-150500")
  expect_equal(nested$blocks[2], "1,2")
})

test_that("max_gap sets how far apart blocks are joined, but never splits a block", {
  toy <- toy_syn(c(spA1 = 200, spB1 = 200), rbind(
    toy_block(1L, "spA1", 96:99, "spB1", 1:4),
    toy_block(2L, "spA1", 100:104, "spB1", 39:43)
  ))
  find <- function(...) find_regions(toy, "spA1_100", flank = 5, ...)$regions
  expect_equal(nrow(find()), 3)
  expect_equal(nrow(find(max_gap = 34)), 3)
  joined <- find(max_gap = 35)
  expect_equal(joined$region[-1], "spB1:1000-43500")
  expect_equal(joined$n_genes[2], 9)
  expect_equal(joined$blocks[2], "1,2")

  whole <- toy_syn(c(spA1 = 200, spB1 = 200), toy_block(1L, "spA1", 96:104, "spB1", c(1:4, 160:164)))
  expect_equal(nrow(find_regions(whole, "spA1_100", flank = 5, max_gap = 0)$regions), 2)
  for (max_gap in list(2.5, -1, Inf, c(1, 2))) {
    expect_error(find(max_gap = max_gap), "max_gap must be")
  }
})

test_that("a partner region includes all tandem duplicates of its partners", {
  # spB の 14-18 番はタンデム重複で、ペアは代表の 14 番にしかない
  toy <- toy_syn(c(spA1 = 50, spB1 = 50), toy_block(1L, "spA1", 10:14, "spB1", 10:14))
  toy$genes$array[toy$genes$gene %in% paste0("spB1_", 14:18)] <- 1L
  given <- find_regions(toy, "spA1:10000-14500")
  expect_equal(given$regions$region[-1], "spB1:10000-18500")
  one <- find_regions(toy, "spA1_14", flank = 0)
  expect_equal(one$regions$region[-1], "spB1:14000-18500")
  expect_equal(one$regions$n_partners[-1], 1)
  expect_equal(region_genes(one, show = 2)$gene[-1], paste0("spB1_", 14:18))
})

test_that("tandem duplicates do not draw a gene in two regions", {
  # 指定した領域が並びの途中で切れているとき、相手の領域は指定した領域に入り込まない
  toy <- toy_syn(c(spA1 = 50), toy_block(1L, "spA1", 10:12, "spA1", 16:18))
  toy$genes$array[toy$genes$gene %in% paste0("spA1_", 14:16)] <- 1L
  expect_equal(
    find_regions(toy, "spA1:10000-14500")$regions$region,
    c("spA1:10000-14500", "spA1:15000-18500")
  )
  # 1 つの並びにかかる 2 つの block は、max_gap にかかわらず 1 つの領域にする
  toy <- toy_syn(c(spA1 = 50, spB1 = 50), rbind(
    toy_block(1L, "spA1", 1:3, "spB1", 8:10),
    toy_block(2L, "spA1", 4:6, "spB1", 13:15)
  ))
  toy$genes$array[toy$genes$gene %in% paste0("spB1_", 10:13)] <- 1L
  expect_equal(
    find_regions(toy, "spA1:1000-6500", max_gap = 0)$regions$region[-1],
    "spB1:8000-15500"
  )
})

test_that("a block on both sides of the given region gives one region on each side", {
  toy <- toy_syn(c(spA1 = 200), toy_block(1L, "spA1", 98:103, "spA1", c(85:87, 115:117)))
  one <- find_regions(toy, "spA1_100", flank = 5)$regions
  expect_setequal(one$region[-1], c("spA1:85000-87500", "spA1:115000-117500"))
  expect_equal(one$blocks[-1], c("1", "1"))
})

test_that("regions on both sides of the given region stay apart, and are ranked", {
  toy <- toy_syn(c(spA1 = 200, spB1 = 200), rbind(
    toy_block(1L, "spA1", 96:104, "spB1", 1:9),
    toy_block(2L, "spA1", 98:100, "spA1", 87:89),
    toy_block(3L, "spA1", 101:102, "spA1", 108:109)
  ))
  one <- find_regions(toy, "spA1_100", flank = 5)$regions
  expect_equal(one$region, c("spA1:95000-105500", "spB1:1000-9500", "spA1:87000-89500", "spA1:108000-109500"))
  expect_equal(one$n_genes, c(NA, 9, 3, 2))
})

test_that("the orientation follows the genes in the region, not the size of their blocks", {
  # 領域内の 4 ペアは逆向き。残りの 1 ペアは、ほとんどが領域の外にある大きな block のもの
  toy <- toy_syn(c(spA1 = 150, spB1 = 150), rbind(
    toy_block(1L, "spA1", 1:4, "spB1", 14:11, "minus"),
    toy_block(2L, "spA1", c(5, 101:120), "spB1", c(10, 101:120))
  ))
  one <- find_regions(toy, "spA1:1000-5500")
  expect_equal(one$regions$orientation, c(NA, "minus"))
  expect_equal(unique(read_tracks(one)$genes$flip), c(FALSE, TRUE))
})

test_that("a region without any partner gives only the package's own warnings", {
  alone <- toy_syn(c(spA1 = 50, spB1 = 50), toy_block(1L, "spA1", 1, "spB1", 1))
  expect_equal(
    capture_warnings(one <- find_regions(alone, "spA1_30", flank = 3)),
    "no region is collinear with spA1:27000-33500"
  )
  expect_equal(nrow(one$regions), 1)
  expect_no_warning(plot_synteny(one, font = "sans"))
})

test_that("find_regions() rejects wrong arguments", {
  expect_error(find_regions(syn, "no_such_gene"), "no such gene: no_such_gene$")
  for (region in c("spA_Chr1: 10000 - 50000", "spA_Chr1:1e4-5e4", "spA_Chr1:10000")) {
    expect_error(find_regions(syn, region), "Write a region as chromosome:start-end")
  }
  expect_error(find_regions(syn, "spX_Chr1:1-100"), "no such chromosome")
  expect_error(find_regions(syn, "spA_Chr1:1-2"), "no whole gene in the region")
  expect_error(find_regions(syn, c("spA_g008", "spA_g012")), "single region or gene ID")
  expect_error(find_regions(syn, "spA_g008", c(spB = 1, spA = 1)), "flank must be")
  expect_error(find_regions(syn, "spA_g008", flank = -1), "flank must be")
})

test_that("tracks are the chosen regions in the chosen order", {
  tracks <- read_tracks(found, show)
  one_per_track <- dplyr::distinct(tracks$genes, track, genome, flip)
  expect_equal(one_per_track$genome, c("spB", "spA", "spC"))
  expect_equal(one_per_track$flip, c(FALSE, FALSE, TRUE))
  expect_equal(unique(read_tracks(found)$genes$genome), found$regions$genome)
  # 注目遺伝子のあるトラックを基準に、左右の向きを決める
  reversed <- read_tracks(found, show, focus = "spC_g019")
  expect_equal(unique(reversed$genes$flip[reversed$genes$genome == "spA"]), TRUE)
  expect_equal(unique(reversed$genes$flip[reversed$genes$genome == "spC"]), FALSE)
})

test_that("the given region is always drawn, at the top unless show places it", {
  chromosomes <- function(show) unique(read_tracks(found, show)$genes$genome)
  partner <- match(c("spB", "spC"), found$regions$genome)
  expect_equal(chromosomes(partner), c("spA", "spB", "spC"))
  expect_equal(chromosomes(partner[2]), c("spA", "spC"))
  expect_equal(chromosomes(c(partner, 1)), c("spB", "spC", "spA"))
})

test_that("a track without a direct link to the focus is turned by way of another track", {
  toy <- toy_syn(c(spA1 = 20, spB1 = 20, spC1 = 20), rbind(
    toy_block(1L, "spA1", 1:9, "spB1", 9:1, "minus"),
    toy_block(2L, "spB1", 1:9, "spC1", 9:1, "minus")
  ))
  # spB から探すと spA と spC が見つかるが、spA と spC の間に直接のペアはない
  one <- find_regions(toy, "spB1:1-9500")
  show <- match(c("spC", "spB", "spA"), one$regions$genome)
  tracks <- read_tracks(one, show, focus = "spA1_5")
  expect_equal(dplyr::distinct(tracks$genes, track, flip)$flip, c(FALSE, TRUE, FALSE))
})

test_that("plot_synteny() draws only what find_regions() lists", {
  expect_error(plot_synteny(syn), "result of find_regions")
  expect_error(plot_synteny(found, 4), "region numbers")
  expect_error(plot_synteny(found, 0), "region numbers")
  expect_error(plot_synteny(found, c(1, 1)), "region numbers")
  expect_error(plot_synteny(found, "spA_Chr1:1-100"), "region numbers")
  expect_error(plot_synteny(found, focus = "no_such_gene"), "no such gene")
  expect_warning(plot_synteny(found, focus = "spA_g030", font = "sans"), "not in the regions shown")
})

test_that("focal genes with their tandem copies, collinear genes and genes without a partner are told apart", {
  tracks <- read_tracks(found, show)
  focal <- focal_partners(tracks$genes, tracks$pairs, found$focus)
  expect_setequal(focal$gene, c("spA_g011", "spA_g012", "spB_g012", "spC_g019"))
  genes <- gene_table(tracks$genes, tracks$pairs, focal, identity, "red")
  priority <- setNames(genes$priority, genes$feat_id)
  expect_equal(unname(priority[c("spA_g012", "spA_g011", "spA_g010", "spA_g005")]), c(1, 1, 2, 3))
})

test_that("colliding short names fall back to the full ID", {
  tracks <- read_tracks(found, show)
  genes <- gene_table(tracks$genes, tracks$pairs, tracks$genes[0, c("track", "gene")], \(x) "same", "red")
  expect_equal(genes$short_id, genes$feat_id)
})

save_plot <- function(p) {
  pdf <- withr::local_tempfile(fileext = ".pdf")
  ggplot2::ggsave(pdf, p, width = 330, height = 203, units = "mm")
}

test_that("plot_synteny() returns a ggplot that can be saved, with or without a focus", {
  p <- plot_synteny(found, show, labels = c(spA = "Species a"), font = "sans")
  expect_s3_class(p, "ggplot")
  expect_no_error(save_plot(p))
  expect_no_error(save_plot(plot_synteny(found, show, focus = NULL, font = "sans")))
  expect_no_error(save_plot(plot_synteny(found, 1, font = "sans")))
})

test_that("labels may contain quotes and backslashes", {
  p <- plot_synteny(found, show, labels = c(spA = "S. a 'x' \\ y"), font = "sans")
  expect_no_error(save_plot(p))
})

test_that("the scale bar uses the chosen font", {
  p <- plot_synteny(found, show, font = "serif")
  expect_equal(p$theme$gggenomes.scalebar.text$family, "serif")
})

test_that("long names get more space below the bottom track, and only there", {
  y_range <- function(show, shorten) {
    p <- plot_synteny(found, show, shorten = shorten, font = "sans")
    ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y.range
  }
  long <- \(id) paste0("XM_0315", id) # 15 文字。相手のない遺伝子には * も付く
  two <- y_range(2, identity)
  two_long <- y_range(2, long)
  expect_lt(two_long[1], two[1])
  expect_equal(two_long[2], two[2])
  # トラックが多い図では、15 文字の名前は元の余白に収まる
  expect_equal(bottom_space(data.frame(seq_id = as.character(1:5), side = c(1, -1, -1, -1, -1), short_id = "XM_031535029.1*")), 0.68)
  expect_no_error(y_range(2, \(id) paste0(id, strrep("x", 99))))
  expect_no_error(y_range(1, long))
})

test_that("every gene has a black outline", {
  p <- plot_synteny(found, show, font = "sans")
  is_gene <- vapply(p$layers, \(layer) inherits(layer$geom, "GeomGene"), logical(1))
  expect_equal(sum(is_gene), 1)
  drawn <- ggplot2::layer_data(p, which(is_gene))
  expect_equal(nrow(drawn), nrow(read_tracks(found, show)$genes))
  expect_equal(unique(drawn$colour), "black")
})

test_that("ribbons to a reversed track are not twisted", {
  tracks <- read_tracks(found, show)
  flip <- dplyr::distinct(tracks$genes, track, flip)$flip
  expect_equal(tracks$pairs$flip, flip[tracks$pairs$track])
  expect_equal(tracks$pairs$flip2, flip[tracks$pairs$track2])
  # ねじれていなければ、上の端と下の端は同じ向きに並ぶ
  links <- gggenomes::pull_links(plot_synteny(found, show, font = "sans"))
  expect_true(any(links$seq_id2 == "3"))
  expect_equal(links$x < links$xend, links$xmin < links$xmax)
})

test_that("adjacent_only leaves out ribbons across a track, but not the fill of their genes", {
  # spA の 5 番の相手は、間の spB になく、spC だけにある
  toy <- toy_syn(c(spA1 = 50, spB1 = 50, spC1 = 50), rbind(
    toy_block(1L, "spA1", 1:4, "spB1", 1:4),
    toy_block(2L, "spA1", 1:5, "spC1", 1:5)
  ))
  one <- find_regions(toy, "spA1:1000-5500")
  show <- match(c("spA", "spB", "spC"), substr(one$regions$region, 1, 3))
  ends <- function(p) {
    links <- gggenomes::pull_links(p)
    sort(unique(paste(links$seq_id, links$seq_id2)))
  }
  all <- plot_synteny(one, show, font = "sans")
  near <- plot_synteny(one, show, font = "sans", adjacent_only = TRUE)
  expect_true("1 3" %in% ends(all))
  expect_equal(ends(near), "1 2")
  expect_equal(gggenomes::pull_genes(near)$class, gggenomes::pull_genes(all)$class)
  expect_error(plot_synteny(one, adjacent_only = NA), "adjacent_only must be")
})

test_that("a tandem array linked by different copies above and below replaces the direct ribbon", {
  # spA の 4 番は spB の 4 番と、spC の 4 番は spB の 5 番とペアになる
  toy <- toy_syn(c(spA1 = 20, spB1 = 20, spC1 = 20), rbind(
    toy_block(1L, "spA1", c(1:4, 6), "spB1", c(1:4, 6)),
    toy_block(2L, "spB1", c(1:3, 5:6), "spC1", c(1:4, 6)),
    toy_block(3L, "spA1", c(1:4, 6), "spC1", c(1:4, 6))
  ))
  ribbons <- function(toy) {
    one <- find_regions(toy, "spA1:1000-6600")
    show <- match(c("spA", "spB", "spC"), one$regions$genome)
    links <- gggenomes::pull_links(plot_synteny(one, show, font = "sans"))
    c(table(paste(links$seq_id, links$seq_id2)))
  }
  # spB の 4 番と 5 番が別々の遺伝子なら、spA の 4 番と spC の 4 番は直接結ぶ
  expect_equal(ribbons(toy), c("1 2" = 5, "1 3" = 1, "2 3" = 5))
  toy$genes$array[toy$genes$gene %in% c("spB1_4", "spB1_5")] <- 1L
  expect_equal(ribbons(toy), c("1 2" = 5, "2 3" = 5))
})

test_that("genome names are removed from chromosome names literally", {
  expect_equal(
    without_genome(c("a.b_Chr1", "axb_Chr1", "sp(A_Chr1", "Chr1"), c("a.b", "a.b", "sp(A", "Chr1")),
    c("Chr1", "axb_Chr1", "Chr1", "Chr1")
  )
})
