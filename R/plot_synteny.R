#' Draw collinear regions
#'
#' Draws regions listed by [find_regions()], one track each. All tracks share one
#' physical scale, so gene lengths and distances can be compared between them.
#'
#' * Genes are arrows that point in the direction of transcription if their strand
#'   was given to [parse_MCScanX()]. Genes of unknown strand are boxes.
#' * Filled genes have a collinear partner in another track that is drawn.
#' * White genes, marked with `*`, have none there; they may still have homologs
#'   elsewhere.
#' * A focal gene and its partners, including those linked to it by way of another
#'   track, are drawn in the third colour together with the other copies in their
#'   tandem arrays. When a gene matches several tandem duplicates, MCScanX keeps
#'   only one representative pair.
#' * A black line joins the names of tandem duplicates, and one ribbon spans the
#'   whole array.
#' * "(rev.)" marks regions drawn right to left because they run opposite to the
#'   region with the focal gene, or to the top one if there is none. This alone
#'   does not show an inversion.
#'
#' The gene names are spaced for the size that [save_synteny()] gives the figure.
#' [gene_pairs()] lists the gene pairs behind the ribbons.
#'
#' @param found Result of [find_regions()].
#' @param show Numbers of the regions to draw, from top to bottom, as printed in
#'   `found`. By default all of them. Region 1, the one given to
#'   [find_regions()], is always drawn: at the top, unless `show` places it.
#' @param focus ID of the gene to highlight together with its tandem duplicates and
#'   partners. By default the gene given to [find_regions()]; `NULL` highlights
#'   none.
#' @param labels Species names by genome, drawn in italics, e.g.
#'   `c(spA = "Species a")`. Other genomes keep their own name, upright. A name that is
#'   not a genome in the data gives a warning.
#' @param shorten Function that shortens gene IDs for display. IDs that would
#'   become the same within a genome are kept in full.
#' @param colours Three colours: collinear genes, genes without a partner, and
#'   the focal gene with its partners.
#' @param ribbon_colour Colour of the ribbons.
#' @param curve Curvature of the ribbons; 0 draws them straight.
#' @param font Font family.
#' @param adjacent_only If `TRUE`, ribbons join only neighbouring tracks. By default,
#'   a gene without a partner in the next track is joined to its partner further
#'   down, across the tracks between them. The fill of the genes is the same in both
#'   cases.
#'
#' @return A `gggenomes` (and `ggplot2`) object. Additional features, links, or
#'   tracks can be layered onto it with `gggenomes` (tracks are indexed from top
#'   to bottom as `seq_id = "1"`, `"2"`, ...; see [gggenomes::pull_seqs()]) and
#'   styled with `ggplot2`.
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(
#'   file.path(dir, "example"),
#'   out = file.path(tempdir(), "example"),
#'   genome = "^[^_]+",
#'   strand = file.path(dir, "example.bed")
#' )
#' found <- find_regions(syn, "spA_g012", flank = 4)
#' found
#' plot_synteny(
#'   found,
#'   show = c(2, 3),
#'   labels = c(spA = "Species a"),
#'   font = "sans"
#' )
plot_synteny <- function(
  found,
  show = seq_len(nrow(found$regions)),
  focus = found$focus,
  labels = NULL,
  shorten = identity,
  # Paul Tol "vibrant" / "light" https://sronpersonalpages.nl/~pault/
  colours = c("#009988", "#FFFFFF", "#CC3311"),
  ribbon_colour = "#44BB99",
  curve = 5,
  font = "Helvetica Neue",
  adjacent_only = FALSE
) {
  stopifnot(
    "shorten must be a function" = is.function(shorten),
    "colours must be three colours" = length(colours) == 3,
    "labels must be uniquely named by genome, such as c(spA = \"Species a\")" =
      is.null(labels) || (
        is.character(labels) &&
          !is.null(names(labels)) &&
          all(nzchar(names(labels))) &&
          !anyDuplicated(names(labels))
      ),
    "adjacent_only must be TRUE or FALSE" = isTRUE(adjacent_only) || isFALSE(adjacent_only)
  )
  tracks <- read_tracks(found, show, focus)
  shown <- tracks$genes
  pairs <- tracks$pairs
  warn_overlaps(shown)
  unknown <- setdiff(names(labels), found$syn$genes$genome)
  if (length(unknown) > 0) {
    warning(
      "no such genome in labels: ",
      str_flatten_comma(str_c('"', unknown, '"')),
      "; the genomes shown are ",
      str_flatten_comma(str_c('"', unique(shown$genome), '"')),
      call. = FALSE
    )
  }
  if (!is.null(focus) && !focus %in% shown$gene) {
    warning("the focal gene is not in the regions shown: ", focus, call. = FALSE)
  }
  focal <- focal_partners(shown, pairs, focus)
  # 遺伝子の色は、リボンを省いた相手も含めて決める。隣のトラックに相手がないだけの遺伝子を、対応なしと見せないため
  joined <- if (adjacent_only) filter(pairs, track2 == track + 1) else pairs
  ribbons <- ribbon_table(shown, joined, focal, ribbon_colour, colours[3])
  genes <- gene_table(shown, pairs, focal, shorten, colours[3])

  # 短縮名が重なる遺伝子は図では元の ID で書くので、凡例もそれに合わせる
  focus_label <- if (!is.null(focus)) {
    coalesce(genes$short_id[match(focus, genes$feat_id)], shorten(focus))
  }
  focus_copies <- copies_of(shown, focus)
  classes <- c(
    "Collinear with another shown track",
    "No collinear link to shown tracks (*)",
    str_c(
      if (length(focus_copies) > 1) "Focal tandem array" else "Focal gene",
      if (!is.null(focus)) str_c(" (", focus_label, ")"),
      if (!all(focal$gene %in% focus_copies)) " & collinear partners"
    )
  )
  genes$class <- factor(classes[c(3, 1, 2)[genes$priority]], levels = classes)
  drawn_classes <- classes[classes %in% genes$class]

  p <- gggenomes::gggenomes(
    genes = genes,
    seqs = seq_table(shown, labels)
  ) |>
    gggenomes::align(.track_id = "seqs", .justify = "center")
  if (nrow(ribbons) > 0) {
    # align() は隣どうしでないトラックを結ぶリボンを捨てるので、リボンは後から足す
    p <- gggenomes::add_links(p, links = ribbons, .adjacent_only = FALSE)
  }

  # ---- Gene names ----
  seqs_drawn <- gggenomes::pull_seqs(p)
  mm <- max(abs(seqs_drawn$xend - seqs_drawn$x)) / PANEL_MM # bp per mm
  names_drawn <- gggenomes::pull_genes(p) |>
    mutate(
      mid = (x + xend) / 2,
      short_id = if_else(priority == 3L, str_c(short_id, "*"), short_id), # 対応のない遺伝子を、名前だけでも見分けられるようにする
      side = if_else(seq_id == "1", 1, -1) # いちばん上のトラックだけ上に書き、リボンの上に来る文字を減らす
    ) |>
    arrange(mid) |>
    mutate(label_x = spread(mid, LABEL_GAP * mm), .by = seq_id)
  if (max(table(names_drawn$seq_id)) * LABEL_GAP > PANEL_MM) {
    warning("too many genes in a track: gene names may overlap", call. = FALSE)
  }
  tandem_bars <- names_drawn |>
    filter(!is.na(array)) |>
    filter(n() > 1, .by = c(seq_id, array)) |>
    summarise(
      x = min_or_na(label_x) - 1.2 * mm,
      xend = max_or_na(label_x) + 1.2 * mm,
      y = first(y + side * 0.205),
      .by = c(seq_id, array)
    )

  # ---- Figure ----
  if (nrow(ribbons) > 0) {
    p <- p +
      gggenomes::geom_link(
        aes(fill = I(ribbon_fill), colour = I(ribbon_edge)),
        linewidth = 0.25,
        offset = 0.09,
        curve = curve
      )
  }
  # gggenomes の既定の scale を置き換えるときの通知を消す
  suppressMessages(
    p +
      gggenomes::geom_seq(colour = "black", linewidth = 0.55) +
      gene_layers(genes) +
      gggenomes::geom_bin_label(
        aes(
          x = min(c(x, xend)) - 0.02 * diff(range(c(x, xend))),
          y = y + 0.06,
          label = name
        ),
        data = gggenomes::seqs(),
        parse = TRUE,
        expand_left = NA,
        size = 11.5 / .pt,
        family = font,
        colour = "black"
      ) +
      gggenomes::geom_bin_label(
        aes(
          x = min(c(x, xend)) - 0.02 * diff(range(c(x, xend))),
          y = y - 0.06,
          label = range
        ),
        data = gggenomes::seqs(),
        expand_left = NA,
        size = (TEXT_PT - 0.5) / .pt,
        family = font,
        colour = "black"
      ) +
      geom_segment(
        aes(
          x = mid,
          xend = label_x,
          y = y + side * 0.07,
          yend = y + side * 0.195
        ),
        data = names_drawn,
        colour = "black",
        linewidth = 0.2
      ) +
      # リボンの上の名前も読めるように、リボンの行き先が透けて見える白い下地を敷く。隣の名前を隠さないよう、文字より先に下地だけを描く
      geom_label(
        aes(
          x = label_x,
          y = y + side * 0.23,
          label = short_id,
          hjust = (1 - side) / 2,
          fontface = label_face
        ),
        data = names_drawn,
        angle = 90,
        vjust = 0.5,
        size = LABEL_PT / .pt,
        family = font,
        colour = NA,
        fill = alpha("white", 0.8),
        label.padding = unit(0.25, "mm"),
        label.r = unit(0.4, "mm"),
        show.legend = FALSE
      ) +
      geom_text(
        aes(
          x = label_x,
          y = y + side * 0.23,
          label = short_id,
          hjust = (1 - side) / 2,
          colour = I(label_colour),
          fontface = label_face
        ),
        data = names_drawn,
        angle = 90,
        vjust = 0.5,
        size = LABEL_PT / .pt,
        family = font,
        show.legend = FALSE
      ) +
      geom_segment(
        aes(x = x, xend = xend, y = y, yend = y, linetype = "Tandem duplicates"),
        data = tandem_bars,
        colour = "black",
        linewidth = 0.65
      ) +
      scale_linetype_manual(values = "solid", name = NULL) +
      gggenomes::scale_x_genomic(expand = expansion(mult = c(0.22, 0.03))) +
      scale_fill_manual(
        values = stats::setNames(colours, classes),
        breaks = drawn_classes,
        name = NULL
      ) +
      guides(
        fill = guide_legend(override.aes = list(linewidth = 0.4), order = 1),
        linetype = guide_legend(order = 2)
      ) +
      scale_y_continuous(expand = expansion(add = c(bottom_space(names_drawn), 0.86))) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = NULL) +
      gggenomes::theme_gggenomes_clean(base_family = font, base_size = TEXT_PT) +
      # 完成済みの theme は scale bar の設定を消すので、その後に足す
      gggenomes::axis_scalebar(
        length = 0.12,
        just = "left",
        label_position = "below",
        colour = "black",
        text_colour = "black",
        text_size = TEXT_PT,
        family = font,
        linewidth = 0.7,
        tick_height = unit(1.2, "mm")
      ) +
      theme(
        text = element_text(family = font, colour = "black"),
        axis.line.x = element_blank(),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.text = element_text(size = TEXT_PT, colour = "black"),
        legend.key.size = unit(4.2, "mm"),
        legend.key.spacing.x = unit(5, "mm"),
        plot.margin = margin(4, 6, 4, 6, unit = "mm")
      )
  )
}

# 転写の向きが分かる遺伝子は矢印、分からない遺伝子は向きがあるように見えない箱で描く
gene_layers <- function(genes) {
  layer <- function(data, shape) {
    gggenomes::geom_gene(
      aes(fill = class),
      data = data,
      colour = "black", # 隣り合う遺伝子の境目を見分けられるよう、すべての遺伝子に枠を付ける
      size = GENE_SIZE,
      shape = shape,
      stroke = 0.4,
      key_glyph = "polygon" # "rect" は枠線を描かず、白抜きの凡例が見えなくなる
    )
  }
  list(
    if (!all(genes$has_strand)) layer(gggenomes::genes(!has_strand), 0),
    if (any(genes$has_strand)) layer(gggenomes::genes(has_strand), c(GENE_SIZE, ARROW_SIZE))
  )
}

GENE_SIZE <- 4.5
ARROW_SIZE <- 3 # 矢じりの長さ。gggenomes は半分にして描くので、図では 1.5 mm
TEXT_PT <- 10.5
LABEL_PT <- 9.5
LABEL_GAP <- 3.7 # mm between neighbouring gene names
PANEL_MM <- 254 # width of the longest track in a figure FIGURE_MM wide

# すべての遺伝子名を出すため、並び順を保ったまま gap 以上あけて横にずらす（元の位置からのずれの二乗和が最小になる配置）
spread <- function(x, gap) {
  i <- seq_along(x) * gap
  stats::isoreg(x - i)$yf + i
}

# 一番下のトラックの遺伝子名がスケールバーに届かないだけの、下の余白（単位はトラックの間隔）。
# 推奨の大きさの図で計算する。余白を広げるとトラックの間隔が縮むので、縮んだ後の間隔で名前が収まるように解く
bottom_space <- function(names_drawn) {
  n_tracks <- n_distinct(names_drawn$seq_id)
  below <- names_drawn$short_id[names_drawn$side == -1 & names_drawn$seq_id == n_tracks]
  if (length(below) == 0) {
    return(0.68)
  }
  # 数字の幅は文字の大きさの 0.556 倍（Helvetica）。2.5 mm は名前とスケールバーの間隔
  name_mm <- max(nchar(below)) * 0.556 * LABEL_PT / .pt + 2.5
  # 凡例などを除いたパネルの高さ
  panel_mm <- figure_height(n_tracks) - 25
  name_mm <- min(name_mm, panel_mm / 2)
  # 名前は余白の上端から始まる。パネルの高さは、トラックの間隔の n_tracks + 0.32 + 余白 倍
  # （トラックの間が n_tracks - 1、上下の名前の位置までが 0.23 ずつ、上の余白が 0.86）
  max(0.68, name_mm * (n_tracks + 0.32) / (panel_mm - name_mm))
}

# 一覧から選ばれた領域を上から順に 1 トラックずつとし、その中の遺伝子と、トラックの間のペアを取り出す
read_tracks <- function(
  found,
  show = seq_len(nrow(found$regions)),
  focus = found$focus
) {
  stopifnot(
    "the first argument must be a result of find_regions()" =
      inherits(found, "found_regions"),
    "show must be different region numbers from the list in found" =
      is.numeric(show) &&
        length(show) > 0 &&
        all(show %in% seq_len(nrow(found$regions))) &&
        !anyDuplicated(show),
    "focus must be a single gene ID" = is.null(focus) || is_string(focus)
  )
  # 指定した領域（1 番）は、書き忘れても必ず描く
  if (!1 %in% show) {
    show <- c(1, show)
  }
  syn <- found$syn
  if (!is.null(focus) && !focus %in% syn$genes$gene) {
    stop("no such gene: ", focus, call. = FALSE)
  }
  shown <- lapply(found$regions$region[show], \(region) genes_in(syn$genes, region)) |>
    bind_rows(.id = "track") |>
    mutate(track = as.integer(track)) |>
    arrange(track, start, end)

  pairs <- pairs_between_tracks(shown, syn$links)
  # 左から右へ描く基準は、注目遺伝子のある領域。なければ一番上の領域
  reference <- coalesce(shown$track[shown$gene %in% focus][1], 1L)
  # 列名と同じ flip にすると、下の flip2 が直前に作った列 flip から取られ、反転したトラックへのリボンがねじれる
  turned <- flipped_tracks(pairs, length(show), reference)
  list(
    show = show,
    genes = mutate(shown, flip = turned[track]),
    pairs = mutate(pairs, flip = turned[track], flip2 = turned[track2])
  )
}

pairs_between_tracks <- function(shown, links) {
  position <- select(shown, "gene", "track", "order", "start", "end")
  links_from(links, shown$gene) |>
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

# 基準のトラックと逆向きに並ぶトラックは左右を反転して描き、リボンの交差を減らす
# 基準と直接のペアがないトラックは、向きが決まったトラックのうちペアの多いものに合わせる
flipped_tracks <- function(pairs, n_tracks, reference) {
  votes <- pairs |>
    summarise(
      n_pairs = n(),
      opposite = runs_opposite(order, order2, orientation),
      .by = c(track, track2)
    )
  votes <- bind_rows(votes, rename(votes, track = "track2", track2 = "track"))
  flip <- rep(NA, n_tracks)
  flip[reference] <- FALSE
  repeat {
    nearest <- votes |>
      filter(!is.na(flip[track]), is.na(flip[track2])) |>
      arrange(track != reference, desc(n_pairs)) |>
      slice_head(n = 1)
    if (nrow(nearest) == 0) {
      return(coalesce(flip, FALSE))
    }
    flip[nearest$track2] <- xor(flip[nearest$track], nearest$opposite)
  }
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

# タンデム重複やリボンが 1 つもないとき、空のベクトルで評価される min() と max() の警告を避ける
min_or_na <- function(x) if (length(x) > 0) min(x) else x[NA_integer_]
max_or_na <- function(x) if (length(x) > 0) max(x) else x[NA_integer_]

# 上位ヒット数の上限などで遠縁種との直接ペアが落ちることがあるため、注目トラックから上下方向へ単調にペアをたどり、
# 折り返しで隣接パラログを巻き込まずに、注目遺伝子とつながる遺伝子を拾う。
# ペアは並びの代表にしか残らないことが多いので、どのトラックでもタンデム重複の並び全体に広げてからたどる
focal_partners <- function(shown, pairs, focus) {
  start <- shown |>
    filter(gene %in% focus) |>
    select("track", "gene")
  edges <- select(pairs, "track", "gene1", "track2", "gene2")
  upwards <- rename(
    edges,
    track = "track2",
    gene1 = "gene2",
    track2 = "track",
    gene2 = "gene1"
  )
  distinct(bind_rows(
    follow(start, upwards, shown),
    follow(start, edges, shown)
  ))
}

follow <- function(nodes, edges, shown) {
  nodes <- add_copies(nodes, shown)
  repeat {
    step <- edges |>
      inner_join(nodes, by = c("track", gene1 = "gene")) |>
      select(track = "track2", gene = "gene2")
    merged <- add_copies(distinct(bind_rows(nodes, step)), shown)
    if (nrow(merged) == nrow(nodes)) {
      return(nodes)
    }
    nodes <- merged
  }
}

# 同じトラックに表示される、同じ並びのコピーを加える
add_copies <- function(nodes, shown) {
  in_array <- filter(shown, !is.na(array))
  arrays <- semi_join(in_array, nodes, by = c("track", "gene"))
  copies <- semi_join(in_array, arrays, by = c("track", "array"))
  distinct(bind_rows(nodes, select(copies, "track", "gene")))
}

# 間のトラックの遺伝子を経由してつながる組（何段経由でも）。直接のリボンを省くのに使う。
# 上のトラックと下のトラックで、同じ並びの別のコピーが代表に選ばれることがある。
# リボンは並び全体を覆うので、遺伝子ではなく並びを単位にたどる
indirect_pairs <- function(pairs) {
  edges <- distinct(pairs, track, gene1 = unit1, track2, gene2 = unit2)
  reach <- edges
  via <- edges[0, ]
  while (nrow(reach) > 0) {
    reach <- reach |>
      rename(mid_track = "track2", middle = "gene2") |>
      inner_join(
        rename(edges, mid_track = "track", middle = "gene1"),
        by = c("mid_track", "middle"),
        relationship = "many-to-many"
      ) |>
      distinct(track, gene1, track2, gene2)
    via <- distinct(bind_rows(via, reach))
  }
  rename(via, unit1 = "gene1", unit2 = "gene2")
}

ribbon_table <- function(shown, pairs, focal, ribbon_colour, focal_colour) {
  # リボンの端を、代表の遺伝子だけでなくタンデム重複の並び全体（表示範囲内のコピー）の幅に広げる
  array_spans <- shown |>
    filter(!is.na(array)) |>
    mutate(
      array_start = min_or_na(start),
      array_end = max_or_na(end),
      .by = c(track, array)
    ) |>
    select("track", "gene", "array_start", "array_end")

  # タンデム重複は並びを、それ以外は遺伝子を単位とする。ID に使えない空白を入れ、遺伝子 ID と重ならないようにする
  array <- shown$array[match(c(pairs$gene1, pairs$gene2), shown$gene)]
  unit <- coalesce(str_c("array ", array), c(pairs$gene1, pairs$gene2))
  pairs <- mutate(
    pairs,
    unit1 = unit[seq_len(n())],
    unit2 = unit[n() + seq_len(n())]
  )

  pairs |>
    anti_join(
      indirect_pairs(pairs),
      by = c("track", "unit1", "track2", "unit2")
    ) |>
    left_join(array_spans, by = c("track", gene1 = "gene")) |>
    left_join(
      array_spans,
      by = c(track2 = "track", gene2 = "gene"),
      suffix = c("", "2")
    ) |>
    left_join(mutate(focal, focal1 = TRUE), by = c("track", gene1 = "gene")) |>
    left_join(
      mutate(focal, focal2 = TRUE),
      by = c(track2 = "track", gene2 = "gene")
    ) |>
    mutate(
      start = coalesce(array_start, start),
      end = coalesce(array_end, end),
      start2 = coalesce(array_start2, start2),
      end2 = coalesce(array_end2, end2),
      seq_id = as.character(track),
      seq_id2 = as.character(track2),
      strand = if_else(flip == flip2, "+", "-"), # 片方だけ反転したトラックの間でも、リボンをねじらない
      is_focal = coalesce(focal1 & focal2, FALSE),
      ribbon_fill = if_else(
        is_focal,
        alpha(focal_colour, 0.8),
        alpha(ribbon_colour, 0.8)
      ),
      ribbon_edge = if_else(is_focal, alpha(focal_colour, 0.85), ribbon_colour)
    ) |>
    # 同じ並びどうしを結ぶペアが複数あるとき、同じ帯を重ねて描かない
    arrange(desc(is_focal)) |>
    distinct(track, start, end, track2, start2, end2, .keep_all = TRUE) |>
    arrange(is_focal)
}

# priority: 1 = 注目遺伝子とその相手（それぞれのタンデム重複を含む）、2 = 対応のある遺伝子、3 = 対応のない遺伝子
gene_table <- function(shown, pairs, focal, shorten, focal_colour) {
  collinear <- bind_rows(
    select(pairs, "track", gene = "gene1"),
    select(pairs, track = "track2", gene = "gene2")
  ) |>
    distinct() |>
    mutate(is_collinear = TRUE)

  shown |>
    left_join(mutate(focal, is_focal = TRUE), by = c("track", "gene")) |>
    left_join(collinear, by = c("track", "gene")) |>
    mutate(is_collinear = coalesce(is_collinear, FALSE)) |>
    # タンデム重複のコピーは、並びのどれかに対応があれば対応のある遺伝子とする
    mutate(
      is_collinear = is_collinear | (!is.na(array) & any(is_collinear)),
      .by = c(track, array)
    ) |>
    mutate(short_id = shorten(gene)) |>
    mutate(
      short_id = if (n_distinct(gene) > 1) gene else short_id,
      .by = c(genome, short_id)
    ) |>
    mutate(
      priority = case_when(is_focal ~ 1L, is_collinear ~ 2L, .default = 3L)
    ) |>
    # geom_gene() は後の行ほど手前に描くため、対応なし -> 対応あり -> 注目遺伝子の順に並べる
    arrange(track, desc(priority), start) |>
    transmute(
      seq_id = as.character(track),
      type = "CDS",
      feat_id = gene,
      short_id,
      start,
      end,
      has_strand = !is.na(strand),
      strand = coalesce(strand, "+"), # gggenomes が必要とする列。向きの分からない遺伝子は箱で描くので、図には出ない
      priority,
      array,
      label_colour = if_else(priority == 1L, focal_colour, "black"),
      label_face = if_else(priority == 1L, "bold", "plain")
    )
}

# 名前に含まれる ' を、plotmath の文字列の終わりと解釈させない
plotmath_string <- function(x) encodeString(unname(x), quote = "'")

# ゲノム名には . や ( も使われるので、正規表現にせず文字のまま比べる
without_genome <- function(chr, genome) {
  prefix <- str_c(genome, "_")
  if_else(startsWith(chr, prefix), substring(chr, nchar(prefix) + 1), chr)
}

seq_table <- function(shown, labels) {
  shown |>
    summarise(
      start = min(start),
      end = max(end),
      .by = c(track, genome, chr, flip)
    ) |>
    mutate(
      copy = if (n() > 1) str_c(" (", row_number(), ")") else "",
      .by = genome
    ) |>
    mutate(
      seq_id = as.character(track),
      bin_id = seq_id,
      length = end,
      strand = if_else(flip, "-", "+"),
      # 学名だけをイタリックにし、(1) などは立体のままにする（plotmath）
      name = if_else(
        genome %in% names(labels),
        str_c("italic(", plotmath_string(c(character(), labels)[genome]), ")"),
        plotmath_string(genome)
      ),
      name = str_c(name, "*'", copy, "'"),
      # ゲノム名が染色体名そのままで種名ラベルもないときは、2 行目で染色体名を繰り返さない
      chr_prefix = if_else(
        genome == chr & !genome %in% names(labels),
        "",
        str_c(without_genome(chr, genome), ": ")
      ),
      span_bp = end - start,
      digits = if_else(span_bp < 5e4, 3L, 2L),
      left_mb = if_else(flip, end, start) / 1e6,
      right_mb = if_else(flip, start, end) / 1e6,
      range = str_c(
        chr_prefix,
        sprintf(str_c("%.", digits, "f-%.", digits, "f Mb"), left_mb, right_mb),
        if_else(flip, " (rev.)", "")
      )
    )
}
