#' Find the regions collinear with a focal gene or region
#'
#' Takes the genes around the focus, looks up their collinear partners and groups
#' the partners into regions. The focal range is then extended outwards until
#' both ends are genes collinear with a region that is drawn.
#'
#' Regions are ranked by the number of focal genes with a partner in them. The
#' first one is not necessarily orthologous: blocks left by old whole-genome
#' duplications are collinear, too. Compare the ranks in `candidates`.
#'
#' @param syn Result of [parse_MCScanX()].
#' @param focus A gene ID, or a region such as `"spA_Chr1:10000-50000"`.
#' @param tracks Number of regions to draw per genome, named by genome and in the
#'   order from top to bottom, e.g. `c(spB = 1, spA = 1)`. The genome of the
#'   focus must be included; its first region is the focus itself, further ones
#'   are paralogous regions.
#' @param flank Number of genes added on each side of the focus.
#' @param max_gap Partner genes further apart than this number of genes are
#'   separate regions.
#'
#' @return A list for [plot_synteny()]: `focus`, `candidates` (all partner
#'   regions found, best first within each genome), `regions` (those to draw),
#'   `genes` (genes in them) and `pairs` (collinear pairs between them).
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(
#'   file.path(dir, "example"),
#'   out = file.path(tempdir(), "example")
#' )
#' reg <- find_regions(syn, "spA_g012", c(spB = 1, spA = 1, spC = 1), flank = 4)
#' reg$candidates
find_regions <- function(syn, focus, tracks, flank = 10, max_gap = 50) {
  genes <- syn$genes
  links <- syn$links
  stopifnot(
    "tracks must be named by genome" = length(tracks) > 0 &&
      !is.null(names(tracks)),
    "duplicate genome in tracks" = !anyDuplicated(names(tracks)),
    "unknown genome in tracks" = all(names(tracks) %in% genes$genome),
    "tracks must be positive numbers of regions" = all(tracks >= 1),
    "flank must not be negative" = flank >= 0
  )

  core <- focal_genes(genes, focus)
  home <- core$genome[1]
  stopifnot(
    "tracks must include the genome of the focus" = home %in% names(tracks)
  )
  home_genes <- filter(genes, chr == core$chr[1])
  window <- filter(
    home_genes,
    between(order, min(core$order) - flank, max(core$order) + flank)
  )
  # 注目領域そのものが 1 トラックを使う
  n_partners_drawn <- tracks - (names(tracks) == home)
  best <- function(candidates) {
    filter(candidates, row_number() <= n_partners_drawn[genome], .by = genome)
  }

  # 図の両端が共線性ペアになるよう、注目範囲を外へ広げる
  partner_genes <- filter(genes, genome %in% names(tracks))
  nearby <- best(find_candidates(window, links, partner_genes, focus, max_gap))
  ends <- collinear_ends(window, home_genes, links, genes, nearby, max_gap)
  window <- filter(home_genes, between(order, ends[1], ends[2]))
  candidates <- find_candidates(window, links, partner_genes, focus, max_gap)

  regions <- window |>
    summarise(
      from = min(order),
      to = max(order),
      flip = FALSE,
      .by = c(genome, chr)
    ) |>
    bind_rows(select(best(candidates), "genome", "chr", "from", "to", "flip")) |>
    arrange(match(genome, names(tracks))) |>
    mutate(track = row_number())
  if (nrow(regions) < sum(tracks)) {
    warning("fewer regions found than requested in tracks", call. = FALSE)
  }

  shown <- regions |>
    inner_join(
      genes,
      by = join_by(genome, chr, from <= order, to >= order)
    ) |>
    arrange(track, start, end)
  warn_overlaps(shown)

  list(
    focus = focus,
    candidates = candidates,
    regions = regions,
    genes = shown,
    pairs = pairs_between_tracks(shown, links)
  )
}

focal_genes <- function(genes, focus) {
  region <- str_match(focus, "^(.+):([0-9,]+)-([0-9,]+)$")
  core <- if (is.na(region[1])) {
    filter(genes, gene == focus)
  } else {
    bounds <- sort(as.numeric(str_remove_all(region[3:4], ",")))
    filter(genes, chr == region[2], end >= bounds[1], start <= bounds[2])
  }
  if (nrow(core) == 0) {
    stop("no gene matches the focus: ", focus, call. = FALSE)
  }
  core
}

# 逆位やトランスポゾン挿入で block が切れても 1 つの相同領域として描けるよう、相手側の遺伝子順の近さでまとめる
find_candidates <- function(window, links, partner_genes, focus, max_gap) {
  links |>
    filter(gene1 %in% window$gene, !gene2 %in% window$gene) |>
    inner_join(partner_genes, by = c(gene2 = "gene")) |>
    arrange(genome, chr, order) |>
    # 同じ染色体の重複領域が注目領域の前後にあるとき、注目領域をまたいで 1 つにまとめない
    mutate(after = chr == window$chr[1] & order > max(window$order)) |>
    mutate(
      cluster = cumsum(order - lag(order, default = first(order)) > max_gap),
      .by = c(genome, chr, after)
    ) |>
    summarise(
      n_genes = n_distinct(gene1),
      n_partners = n_distinct(gene2),
      has_focus = any(gene1 == focus),
      max_block_pairs = if (n() > 0L) max(block_pairs) else 0L,
      start = min(start),
      end = max(end),
      from = min(order),
      to = max(order),
      # 注目領域と逆向きに並ぶ領域は左右を反転して描き、リボンの交差を減らす
      # 小さな局所逆位 block に引きずられないよう、親 block のペア数で重みづけして向きを決める
      flip = sum(block_pairs * (orientation == "minus")) >
        sum(block_pairs * (orientation == "plus")),
      blocks = str_flatten(sort(unique(block)), ","),
      .by = c(genome, chr, after, cluster)
    ) |>
    # n_genes が同数のときは、注目遺伝子の有無・相手遺伝子数・親 block の大きさ・領域のコンパクトさで順位を決める
    arrange(
      genome,
      desc(n_genes),
      desc(has_focus),
      desc(n_partners),
      desc(max_block_pairs),
      to - from,
      chr,
      from
    ) |>
    select(-"after", -"cluster")
}

# 表示する相手領域（とその前後 max_gap 遺伝子）にペアをもつ、注目範囲のすぐ外の遺伝子の順位を返す
collinear_ends <- function(window, home_genes, links, genes, nearby, max_gap) {
  anchors <- links |>
    inner_join(
      select(home_genes, gene1 = "gene", order1 = "order"),
      by = "gene1"
    ) |>
    inner_join(
      select(genes, gene2 = "gene", "genome", "chr", "order"),
      by = "gene2"
    ) |>
    inner_join(
      select(nearby, "genome", "chr", "from", "to"),
      by = c("genome", "chr"),
      relationship = "many-to-many"
    ) |>
    filter(order >= from - max_gap, order <= to + max_gap) |>
    pull(order1)
  old <- range(window$order)
  new <- c(
    max(anchors[anchors <= old[1]], -Inf),
    min(anchors[anchors >= old[2]], Inf)
  )
  if (any(is.infinite(new))) {
    warning("no collinear gene found beyond one end of the focus", call. = FALSE)
  }
  if_else(is.finite(new), new, old)
}

# 入れ子や大きな重なり（遺伝子予測の誤りや代替転写産物の混入）は、図では重なって見えにくいので警告する
warn_overlaps <- function(shown) {
  overlaps <- shown |>
    mutate(
      len = end - start + 1,
      longest = lag(match(cummax(end), end)),
      pair = str_c(gene[longest], " / ", gene),
      overlap = end[longest] - start + 1,
      shorter = pmin(len, len[longest]),
      .by = track
    ) |>
    filter(overlap > 0.5 * shorter)
  if (nrow(overlaps) > 0) {
    warning(
      "overlapping genes (>50% of shorter gene): ",
      str_flatten_comma(overlaps$pair),
      call. = FALSE
    )
  }
}

pairs_between_tracks <- function(shown, links) {
  position <- select(shown, "gene", "track", "start", "end", "flip")
  links |>
    distinct(gene1, gene2) |>
    inner_join(
      position,
      by = c(gene1 = "gene"),
      relationship = "many-to-many"
    ) |>
    inner_join(
      position,
      by = c(gene2 = "gene"),
      suffix = c("", "2"),
      relationship = "many-to-many"
    ) |>
    filter(track < track2)
}
