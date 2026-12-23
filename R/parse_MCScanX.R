#' Parse MCScanX results
#'
#' Reads the input and output files of an MCScanX run, writes them as three
#' tables, and returns the data that [find_regions()] needs.
#'
#' The files read are `<prefix>.gff` (the gene positions given to MCScanX),
#' `<prefix>.collinearity`, and `<prefix>.tandem`. Without `<prefix>.tandem`
#' (MCScanX run with `-a`), a warning is given and tandem duplicates are not
#' marked.
#'
#' The files written, replacing any that exist, are
#' * `<out>_genes.tsv.gz`: one row per gene, with its rank along the chromosome
#'   (`order`);
#' * `<out>_blocks.tsv.gz`: one row per collinear block;
#' * `<out>_links.tsv.gz`: one row per collinear gene pair.
#'
#' By default, each chromosome keeps its own name as `genome`. Give a regular
#' expression to `genome` to extract the genome name from chromosome names, e.g.
#' `"^[^_]+"` turns `spA_Chr01` into `spA`. Chromosome names that do not match
#' are kept as they are.
#'
#' @param prefix Path and prefix given to MCScanX, e.g. `"MCScanX"`.
#' @param out Path and prefix of the files to write.
#' @param genome Optional regular expression matching the genome name inside
#'   each chromosome name, e.g. `"^[^_]+"`. If `NULL` (default), chromosome
#'   names are used as they are.
#'
#' @return A list of two tibbles: `genes` (one row per gene; `array` numbers the
#'   tandem arrays) and `links` (one row per collinear pair and direction; a pair
#'   found in several blocks is kept once, from the largest block).
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(
#'   file.path(dir, "example"),
#'   out = file.path(tempdir(), "example"),
#'   genome = "^[^_]+"
#' )
#' syn$genes
parse_MCScanX <- function(prefix, out = prefix, genome = NULL) {
  stopifnot(
    "genome must be NULL or a single regular expression" =
      is.null(genome) || is_string(genome)
  )
  genes <- read_genes(str_c(prefix, ".gff"), genome = genome)
  collinearity <- read_collinearity(str_c(prefix, ".collinearity"), genes)
  tandem <- read_tandem(str_c(prefix, ".tandem"))

  tables <- list(
    genes = genes,
    blocks = collinearity$blocks,
    links = collinearity$links
  )
  for (table in names(tables)) {
    path <- str_c(out, "_", table, ".tsv.gz")
    readr::write_tsv(tables[[table]], path, na = "", progress = FALSE)
    message("Wrote ", path)
  }

  list(
    genes = mark_tandem_arrays(genes, tandem),
    links = both_directions(collinearity$links)
  )
}

# 染色体の上での順位（order）を付ける。相手領域のまとまりや flank は、距離ではなく遺伝子の数で数えるため
read_genes <- function(path, genome = NULL) {
  genes <- readr::read_tsv(
    path,
    col_names = c("chr", "gene", "start", "end"),
    col_types = "ccii",
    progress = FALSE
  )
  stopifnot(
    "missing or invalid values in <prefix>.gff" = !anyNA(genes),
    "gene start must be <= end in <prefix>.gff" = all(genes$start <= genes$end),
    "duplicate gene IDs in <prefix>.gff" = !anyDuplicated(genes$gene)
  )
  extracted <- extract_genome(genes$chr, genome)
  genes |>
    mutate(genome = extracted) |>
    arrange(genome, chr, start, end) |>
    mutate(order = row_number(), .by = chr) |>
    select("genome", "chr", "order", "gene", "start", "end")
}

# 正規表現が指定されたときは染色体名からゲノム名を抜き出し、一致しない染色体はそのまま残す
extract_genome <- function(chr, pattern) {
  if (is.null(pattern)) {
    return(chr)
  }
  matched <- na_if(str_extract(chr, pattern), "")
  if (all(is.na(matched))) {
    warning("genome pattern matched no chromosome name: ", pattern, call. = FALSE)
  }
  coalesce(matched, chr)
}

read_collinearity <- function(path, genes) {
  # "## Alignment 0: score=1350.0 e_value=1e-100 N=27 spA_Chr1&spB_Chr1 plus"
  lines <- readr::read_lines(path, progress = FALSE)
  header <- str_match(
    lines[startsWith(lines, "## Alignment ")],
    "^## Alignment (\\d+): score=(\\S+) e_value=(\\S+) N=(\\d+) \\S+ (plus|minus)"
  )
  stopifnot(
    "no '## Alignment' line in <prefix>.collinearity" = nrow(header) > 0,
    "unreadable '## Alignment' line in <prefix>.collinearity" = !anyNA(header)
  )
  # score と e_value は、桁落ちや表記の変化を避けるため文字のまま写す
  headers <- tibble(
    block = as.integer(header[, 2]),
    score = header[, 3],
    e_value = header[, 4],
    n_pairs = as.integer(header[, 5]),
    orientation = header[, 6]
  )

  # "  0-  0:<TAB>spA_g001<TAB>spB_g001<TAB>  1e-50"
  pairs <- readr::read_tsv(
    path,
    col_names = c("block", "gene1", "gene2", "e_value"),
    col_types = "cccc",
    comment = "#",
    progress = FALSE
  ) |>
    mutate(block = as.integer(str_remove(block, "-.*")))
  unknown <- setdiff(c(pairs$gene1, pairs$gene2), genes$gene)
  if (length(unknown) > 0) {
    stop(
      length(unknown),
      " genes in <prefix>.collinearity are not in <prefix>.gff, e.g. ",
      unknown[1],
      call. = FALSE
    )
  }
  # ヘッダーのない block のペアは向きが分からず、下のペア数の照合でも数えられない
  stray <- setdiff(pairs$block, headers$block)
  if (length(stray) > 0) {
    stop(
      "pairs without an '## Alignment' line in <prefix>.collinearity: block ",
      stray[1],
      call. = FALSE
    )
  }
  # ペアの数がヘッダーの N= と違えば、ファイルが途中で切れている
  n_read <- tabulate(match(pairs$block, headers$block), nrow(headers))
  if (any(n_read != headers$n_pairs)) {
    stop(
      "incomplete block in <prefix>.collinearity: ",
      headers$block[n_read != headers$n_pairs][1],
      call. = FALSE
    )
  }

  side <- function(ids, n) {
    rename_with(genes[match(ids, genes$gene), ], \(column) str_c(column, n))
  }
  links <- bind_cols(
    block = pairs$block,
    orientation = headers$orientation[match(pairs$block, headers$block)],
    side(pairs$gene1, 1),
    side(pairs$gene2, 2),
    e_value = pairs$e_value
  )
  spans <- links |>
    summarise(
      genome1 = first(genome1),
      chr1 = first(chr1),
      start1 = min(start1),
      end1 = max(end1),
      genome2 = first(genome2),
      chr2 = first(chr2),
      start2 = min(start2),
      end2 = max(end2),
      .by = block
    )
  list(blocks = left_join(headers, spans, by = "block"), links = links)
}

# MCScanX はタンデム重複のうち代表の 1 ペアだけを共線性ペアに残すので、残りのコピーを <prefix>.tandem から補う
read_tandem <- function(path) {
  if (!file.exists(path)) {
    warning(path, " not found: tandem duplicates are not marked", call. = FALSE)
    return(tibble(gene1 = character(), gene2 = character()))
  }
  readr::read_csv(
    path,
    col_names = c("gene1", "gene2"),
    col_types = "cc",
    progress = FALSE
  )
}

# 隣どうしがタンデム重複のペアである限り 1 つの並び（array）とする。重複のない遺伝子は NA
mark_tandem_arrays <- function(genes, tandem) {
  tandem_ids <- c(
    str_c(tandem$gene1, tandem$gene2, sep = " "),
    str_c(tandem$gene2, tandem$gene1, sep = " ")
  )
  genes |>
    arrange(chr, order) |>
    mutate(
      array = cumsum(
        !str_c(lag(gene, default = ""), gene, sep = " ") %in% tandem_ids
      )
    ) |>
    mutate(array = if (n() > 1) array else NA_integer_, .by = array)
}

both_directions <- function(links) {
  # 複数の block に同じ遺伝子ペアが現れる場合、最大の block の向きを採用する
  links <- links |>
    filter(gene1 != gene2) |>
    mutate(block_pairs = n(), .by = block) |>
    mutate(pair_lo = pmin(gene1, gene2), pair_hi = pmax(gene1, gene2)) |>
    arrange(desc(block_pairs), block) |>
    distinct(pair_lo, pair_hi, .keep_all = TRUE) |>
    select("block", "block_pairs", "orientation", "gene1", "gene2")
  # MCScanX はペアを片方向だけに書くので、どちらの遺伝子からも相手を引けるよう両方向にする
  bind_rows(links, rename(links, gene1 = "gene2", gene2 = "gene1"))
}
