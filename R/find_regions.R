#' Find the regions collinear with a region
#'
#' Looks up the collinear partners of the genes in a region in all genomes and
#' groups them into regions. The result is a numbered list of regions, from which
#' [plot_synteny()] draws those you choose.
#'
#' A region covers the partners of the genes in the given region, with all their tandem
#' duplicates, not whole MCScanX blocks. Partners in the same block are in one region,
#' except when they lie on both sides of the given region: then there is one region on
#' each side. Blocks that overlap or lie within `max_gap` genes of each other are joined,
#' because an inversion, for example, breaks one stretch into several blocks.
#'
#' Regions are ranked by the number of genes with a partner in them. The first one
#' is not necessarily orthologous: blocks left by old whole-genome duplications
#' are collinear, too. Compare `n_genes` and `has_focus`.
#'
#' @param syn Result of [parse_MCScanX()].
#' @param region A region such as `"spA_Chr1:10000-50000"`. Only genes that lie
#'   entirely in it are used. A gene ID stands for the region around that gene.
#' @param flank Number of genes on each side when `region` is a gene ID. The region
#'   is widened, if needed, to include all tandem duplicates of the gene.
#' @param max_gap Largest distance, in genes, between blocks that are joined into one
#'   region. The default is that of MAX GAPS in MCScanX. Raise it to draw blocks
#'   further apart as one track, with the genes between them. A block is never split.
#'
#' @return An object for [plot_synteny()]. It also holds `syn`, from which the genes
#'   and ribbons are drawn, but printing it shows only the list of regions. To save it
#'   with `saveRDS()`, first convert the links as described in [parse_MCScanX()]. For a
#'   result called `found`, the list is the data frame `found$regions`, with one row
#'   per region: the given region in the first row, with only `region` and `genome`
#'   filled in, then the regions collinear with it, best first. The columns are
#'   \describe{
#'     \item{`region`}{The region as `chromosome:start-end`.}
#'     \item{`genome`}{Genome.}
#'     \item{`n_genes`}{Number of genes in the given region that have a partner in
#'       this region.}
#'     \item{`n_partners`}{Number of partner genes in this region.}
#'     \item{`has_focus`}{`TRUE` if the given gene, or a copy in its tandem array,
#'       has a partner here. `NA` if a region was given.}
#'     \item{`orientation`}{`plus` if the region runs in the same direction as the
#'       given region, `minus` if it is reversed.}
#'     \item{`max_block_pairs`}{Number of pairs in the largest MCScanX block
#'       involved.}
#'     \item{`blocks`}{Numbers of the MCScanX blocks involved. For a pair found in
#'       several blocks, only the largest is listed.}
#'   }
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(
#'   file.path(dir, "example"),
#'   out = file.path(tempdir(), "example")
#' )
#' find_regions(syn, "spA_g012", flank = 4)
find_regions <- function(syn, region, flank = 10, max_gap = 25) {
  stopifnot(
    "region must be a single region or gene ID" = is_string(region),
    "flank must be a single whole number of genes, 0 or more" = is_count(flank),
    "max_gap must be a single whole number of genes, 0 or more" = is_count(max_gap)
  )
  focus <- NULL
  if (region %in% syn$genes$gene) {
    focus <- region
    region <- region_around(syn$genes, focus, flank)
  } else if (is.na(str_match(region, REGION)[1])) {
    # 遺伝子 ID にも ":" は使われるので、領域のつもりかどうかは決めつけず、書き方を添える
    hint <- if (grepl(":", region, fixed = TRUE)) {
      "\nWrite a region as chromosome:start-end in whole numbers without spaces, such as Chr1:10000-50000"
    }
    stop("no such gene: ", region, hint, call. = FALSE)
  } else if (!missing(flank)) {
    warning("flank is ignored, because region is not a gene ID", call. = FALSE)
  }

  place <- read_region(region)
  window <- genes_in(syn$genes, region)
  partners <- partner_regions(window, syn, copies_of(syn$genes, focus), max_gap)
  if (nrow(partners) == 0) {
    warning("no region is collinear with ", region, call. = FALSE)
  }

  regions <- tibble(
    genome = window$genome[1],
    chr = place$chr,
    start = place$start,
    end = place$end
  ) |>
    bind_rows(partners) |>
    mutate(region = sprintf("%s:%.0f-%.0f", chr, start, end)) |>
    select(
      "region",
      "genome",
      "n_genes",
      "n_partners",
      "has_focus",
      "orientation",
      "max_block_pairs",
      "blocks"
    ) |>
    # tibble は狭い画面で region を省略して表示し、どの領域か分からなくなる
    as.data.frame()

  structure(
    list(regions = regions, focus = focus, syn = syn),
    class = "found_regions"
  )
}

#' @export
print.found_regions <- function(x, ...) {
  print(x$regions, ...)
  invisible(x)
}

is_string <- function(x) is.character(x) && length(x) == 1 && !is.na(x)
is_count <- function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 0 && x == floor(x)
}

REGION <- "^(.+):([0-9][0-9,]*)-([0-9][0-9,]*)$"

read_region <- function(region) {
  parts <- str_match(region, REGION)
  bounds <- sort(as.numeric(str_remove_all(parts[3:4], ",")))
  list(chr = parts[2], start = bounds[1], end = bounds[2])
}

# ペアはタンデム重複の代表にしか残らないことが多いので、flank が小さくても代表が外れないよう、並び全体を必ず含める
region_around <- function(genes, gene_id, flank) {
  centre <- filter(genes, gene == gene_id)
  copies <- genes$order[genes$gene %in% copies_of(genes, gene_id)]
  around <- filter(
    genes,
    chr == centre$chr,
    between(
      order,
      min(copies, centre$order - flank),
      max(copies, centre$order + flank)
    )
  )
  sprintf("%s:%.0f-%.0f", centre$chr, min(around$start), max(around$end))
}

# 注目遺伝子と、同じタンデム重複の並びにあるコピー。MCScanX は並びの代表とのペアしか残さないことが多いので、
# どのコピーを指定しても相手が見つかるよう、並び全体を注目遺伝子として扱う
copies_of <- function(genes, focus) {
  if (is.null(focus)) {
    return(NULL)
  }
  arrays <- genes$array[genes$gene %in% focus]
  union(focus, genes$gene[genes$array %in% arrays[!is.na(arrays)]])
}

# 領域に完全に収まる遺伝子。端にかかるだけの遺伝子は、指定していない範囲まで描くことになるので除く
genes_in <- function(genes, region) {
  place <- read_region(region)
  if (!place$chr %in% genes$chr) {
    stop("no such chromosome: ", place$chr, call. = FALSE)
  }
  inside <- filter(
    genes,
    chr == place$chr,
    start >= place$start,
    end <= place$end
  )
  if (nrow(inside) == 0) {
    stop("no whole gene in the region: ", region, call. = FALSE)
  }
  inside
}

# MCScanX が 1 つの並びとした block は分けない。逆位などで並びが複数の block に切れても 1 つの領域として描けるよう、
# 重なる block と、間隔が max_gap 以内の block はまとめる
partner_regions <- function(window, syn, focus, max_gap) {
  partners <- links_from(syn$links, window$gene) |>
    filter(!gene2 %in% window$gene) |>
    inner_join(syn$genes, by = c(gene2 = "gene")) |>
    mutate(order1 = window$order[match(gene1, window$gene)])
  if (nrow(partners) == 0) {
    return(tibble(
      n_genes = integer(),
      n_partners = integer(),
      has_focus = logical(),
      orientation = character(),
      max_block_pairs = integer(),
      blocks = character()
    ))
  }
  # 同じ染色体の重複領域が指定した領域の前後にあるとき、指定した領域をまたいで 1 つにまとめない
  mark_after <- function(genes) {
    mutate(genes, after = chr == window$chr[1] & order > max(window$order))
  }
  # ペアはタンデム重複の代表にしか残らないので、相手の領域の端でコピーが欠けて数を見誤らないよう、並び全体を含める。
  # 指定した領域の中のコピーは、そちらのトラックに描くので除く
  arrays <- syn$genes |>
    filter(!is.na(array), array %in% partners$array, !gene %in% window$gene) |>
    mark_after() |>
    summarise(
      array_from = min_or_na(order),
      array_to = max_or_na(order),
      array_start = min_or_na(start),
      array_end = max_or_na(end),
      .by = c(array, after)
    )
  partners |>
    arrange(chr, order) |>
    mark_after() |>
    left_join(arrays, by = c("array", "after")) |>
    mutate(
      start = coalesce(array_start, start),
      end = coalesce(array_end, end)
    ) |>
    mutate(
      from = min(coalesce(array_from, order)),
      to = max(coalesce(array_to, order)),
      .by = c(chr, after, block)
    ) |>
    arrange(chr, after, from) |>
    mutate(
      cluster = cumsum(from - lag(cummax(to), default = first(from)) > max_gap),
      .by = c(chr, after)
    ) |>
    summarise(
      start = min(start),
      end = max(end),
      n_genes = n_distinct(gene1),
      n_partners = n_distinct(gene2),
      has_focus = if (is.null(focus)) NA else any(gene1 %in% focus),
      orientation = if_else(
        runs_opposite(order1, order, orientation),
        "minus",
        "plus"
      ),
      max_block_pairs = max(block_pairs),
      blocks = str_flatten(sort(unique(block)), ","),
      .by = c(genome, chr, after, cluster)
    ) |>
    # n_genes が同数のときは、注目遺伝子の有無・相手遺伝子数・親 block の大きさ・領域のコンパクトさで順位を決める
    arrange(
      desc(n_genes),
      desc(has_focus),
      desc(n_partners),
      desc(max_block_pairs),
      end - start,
      chr,
      start
    )
}

# 2 つの領域が逆向きに並ぶか。領域に一部だけかかる大きな block や局所逆位に引きずられないよう、
# 領域内の遺伝子の並びで決める（Kendall の順位相関の符号）。ペアが 1 つなどで決まらなければ、block の向きに従う
runs_opposite <- function(order1, order2, orientation) {
  same <- if (n_distinct(order1) >= 2 && n_distinct(order2) >= 2) {
    stats::cor(order1, order2, method = "kendall")
  } else {
    0
  }
  if (is.na(same) || same == 0) {
    same <- sum(if_else(orientation == "minus", -1, 1))
  }
  same < 0
}
