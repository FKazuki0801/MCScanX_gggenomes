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
#' The input of MCScanX does not contain the direction of transcription. To draw
#' genes as arrows, give the GFF3 or BED files of the genomes to `strand`. Genes
#' are matched by ID: in GFF3 by the attributes `ID`, `Name`, `gene_id`,
#' `transcript_id`, `protein_id`, `locus_tag` and `gene`, with or without a prefix
#' such as `gene:` or `rna-`; in BED by the fourth column. Genes that are not found,
#' or that are found on both strands, get `NA` and a warning is given.
#'
#' @param prefix Path and prefix given to MCScanX, e.g. `"MCScanX"`.
#' @param out Path and prefix of the files to write. If `NULL`, no files are written,
#'   which saves time with large results.
#' @param genome Optional regular expression matching the genome name inside
#'   each chromosome name, e.g. `"^[^_]+"`. If `NULL` (default), chromosome
#'   names are used as they are.
#' @param strand Optional paths of GFF3 files, or BED files with at least six
#'   columns, from which to read the strand of the genes, e.g.
#'   `c("At.gff3.gz", "Al.gff3.gz")`.
#'
#' @return A list of two tables: `genes` (one row per gene; `strand` is `+`, `-`, or
#'   `NA` if unknown, and `array` numbers the tandem arrays) and `links` (one row per collinear pair and direction; a pair
#'   found in several blocks is kept once, from the largest block). `links` is a polars
#'   data frame, because it can have millions of rows; `tibble::as_tibble()` converts it.
#'   Convert it before you save the result with `saveRDS()`:
#'   `syn$links <- tibble::as_tibble(syn$links)`. [find_regions()] accepts both.
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(
#'   file.path(dir, "example"),
#'   out = file.path(tempdir(), "example"),
#'   genome = "^[^_]+",
#'   strand = file.path(dir, "example.bed")
#' )
#' syn$genes
parse_MCScanX <- function(prefix, out = prefix, genome = NULL, strand = NULL) {
  stopifnot(
    "prefix must be a single path" = is_string(prefix),
    "out must be NULL or a single path" = is.null(out) || is_string(out),
    "genome must be NULL or a single regular expression" =
      is.null(genome) || is_string(genome),
    "strand must be NULL or paths of GFF3 or BED files" =
      is.null(strand) || (is.character(strand) && length(strand) > 0 && !anyNA(strand))
  )
  genes <- read_genes(str_c(prefix, ".gff"), genome = genome)
  collinearity <- read_collinearity(str_c(prefix, ".collinearity"), genes)
  tandem <- read_tandem(str_c(prefix, ".tandem"))
  genes <- add_strand(genes, strand)

  if (!is.null(out)) {
    write_tables(list(
      # 2.14 Gb 超の染色体座標を R 側では double で持つため、TSV 出力時は Int64 に戻して小数点が付かないようにする
      genes = polars::as_polars_df(genes)$with_columns(pl$col(c("start", "end"))$cast(pl$Int64)),
      blocks = polars::as_polars_df(collinearity$blocks)$with_columns(
        pl$col(c("start1", "end1", "start2", "end2"))$cast(pl$Int64)
      ),
      links = collinearity$links
    ), out)
  }

  list(
    genes = mark_tandem_arrays(genes, tandem),
    links = both_directions(collinearity$links)
  )
}

write_tables <- function(tables, out) {
  for (table in names(tables)) {
    path <- str_c(out, "_", table, ".tsv.gz")
    tables[[table]]$write_csv(path.expand(path), separator = "\t", compression = "gzip")
    message("Wrote ", path)
  }
}

# 列の数がそろわない行のあるファイルを、すべて文字のまま読む。足りない列は null になる。
# 全対全の比較では .collinearity が 1 GB 近くになるので、必要な行だけを取り出せる lazy で読む。
# 注釈文に UTF-8 でない文字（Latin-1 など）のある GFF3 も読めるよう、不正なバイトは置き換える
scan_tsv <- function(path, columns) {
  pl$scan_csv(
    path.expand(path),
    separator = "\t",
    has_header = FALSE,
    schema = stats::setNames(rep(list(pl$String), length(columns)), columns),
    quote_char = NULL,
    encoding = "utf8-lossy",
    truncate_ragged_lines = TRUE,
    missing_columns = "insert",
    glob = FALSE
  )
}

# 染色体の上での順位（order）を付ける。相手領域のまとまりや flank は、距離ではなく遺伝子の数で数えるため
# 巨大ゲノム（2.14 Gb 超の染色体）で 32-bit 整数があふれないよう、座標は double で読む
read_genes <- function(path, genome = NULL) {
  genes <- readr::read_tsv(
    path,
    col_names = c("chr", "gene", "start", "end"),
    col_types = "ccdd",
    progress = FALSE
  )
  stopifnot(
    "missing or invalid values in <prefix>.gff" = !anyNA(genes),
    "gene coordinates must be whole numbers in <prefix>.gff" =
      all(
        is.finite(genes$start),
        is.finite(genes$end),
        genes$start == floor(genes$start),
        genes$end == floor(genes$end)
      ),
    "gene start must be <= end in <prefix>.gff" = all(genes$start <= genes$end),
    "duplicate gene IDs in <prefix>.gff" = !anyDuplicated(genes$gene)
  )
  extracted <- extract_genome(genes$chr, genome)
  genes |>
    mutate(genome = extracted) |>
    # 開始位置が同じ遺伝子は、MCScanX と同じ ID 順にする。順位がずれると、隣どうしのタンデム重複を見落とす
    arrange(genome, chr, start, gene) |>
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

# MCScanX の入力には転写の向きがないので、元のアノテーションから補う。
# 向きを推測で埋めると局所逆位に見えてしまうため、分からない遺伝子は NA のまま残して警告する
add_strand <- function(genes, paths) {
  if (is.null(paths)) {
    return(mutate(genes, strand = NA_character_))
  }
  found <- lapply(paths, read_strand, ids = genes$gene) |>
    bind_rows() |>
    distinct()
  if (nrow(found) == 0) {
    stop(
      "no gene ID of <prefix>.gff is in the strand files; IDs must be the same, e.g. ",
      genes$gene[1],
      call. = FALSE
    )
  }
  # trans-splicing の遺伝子や、別の遺伝子と重なる名前は、両方の鎖に現れる
  known <- filter(found, !id %in% id[duplicated(id)])
  genes <- mutate(genes, strand = known$strand[match(gene, known$id)])
  unknown <- genes$gene[is.na(genes$strand)]
  if (length(unknown) > 0) {
    warning(
      "strand unknown for ",
      length(unknown),
      " of ",
      nrow(genes),
      " genes, which are drawn as boxes, e.g. ",
      unknown[1],
      call. = FALSE
    )
  }
  genes
}

# MCScanX の遺伝子 ID は、アノテーションの gene・mRNA・CDS のどの ID から取られたか決まっていないので、どの行のどの属性とも照合する
GFF3_IDS <- c("ID", "Name", "gene_id", "transcript_id", "protein_id", "locus_tag", "gene")
GFF3_ID_PREFIX <- "^(gene|transcript|mRNA|rna|CDS|cds|protein)[:-]"

read_strand <- function(path, ids) {
  if (!file.exists(path)) {
    stop("strand file not found: ", path, call. = FALSE)
  }
  lines <- scan_tsv(path, str_c("X", 1:9))$
    with_columns(pl$all()$fill_null("")$str$strip_chars_end("\r"))$
    # GFF3 の末尾に付くことのある塩基配列は、1 列目にしか値がない。その見出し（>）の説明にはタブもありうる
    filter(
      pl$col("X1")$str$contains("^[#>]")$not(),
      pl$any_horizontal(pl$col(str_c("X", 2:9)) != "")
    )$
    collect()
  form <- lines$select(
    gff3 = (pl$col("X4")$str$contains("^[0-9]+$") &
      pl$col("X5")$str$contains("^[0-9]+$") &
      pl$col("X7")$is_in(list(c("+", "-", ".", "?"))))$all(),
    bed = (pl$col("X2")$str$contains("^[0-9]+$") &
      pl$col("X3")$str$contains("^[0-9]+$") &
      pl$col("X6")$is_in(list(c("+", "-", "."))))$all()
  ) |>
    tibble::as_tibble()
  if (nrow(lines) == 0 || !(form$gff3 || form$bed)) {
    stop("not a GFF3 file or a BED file with six columns: ", path, call. = FALSE)
  }

  if (form$gff3) {
    found <- lapply(GFF3_IDS, \(key) {
      lines$lazy()$select(
        id = pl$col("X9")$str$extract(str_c("(?:^|;)\\s*", key, "=([^;]+)")),
        strand = pl$col("X7")
      )
    })
    found <- do.call(pl$concat, found)$drop_nulls("id")
    found <- pl$concat(
      found,
      found$with_columns(pl$col("id")$str$replace(GFF3_ID_PREFIX, ""))
    )
  } else {
    found <- lines$lazy()$select(id = pl$col("X4"), strand = pl$col("X6"))
  }
  found$
    filter(pl$col("strand")$is_in(list(c("+", "-"))))$
    join(polars::as_polars_lf(tibble(id = ids)), on = "id", how = "semi")$
    unique()$
    collect() |>
    tibble::as_tibble()
}

read_collinearity <- function(path, genes) {
  lines <- scan_tsv(path, c("block", "gene1", "gene2", "e_value"))
  # "## Alignment 0: score=1350.0 e_value=1e-100 N=27 spA_Chr1&spB_Chr1 plus"
  header <- lines$filter(pl$col("block")$str$starts_with("## Alignment "))$collect()
  header <- str_match(
    as.vector(header[["block"]]),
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
  stopifnot(
    "duplicate block numbers in <prefix>.collinearity" = !anyDuplicated(headers$block)
  )

  # "  0-  0:<TAB>spA_g001<TAB>spB_g001<TAB>  1e-50"。空白だけの行は、ペアではないので除く
  pairs <- lines$
    filter(pl$col("block")$str$contains("^\\s*(#|$)")$not())$
    with_columns(
      pl$col("block")$str$extract("^\\s*(\\d+)-")$cast(pl$Int32),
      pl$col(c("gene1", "gene2", "e_value"))$str$strip_chars()
    )$
    collect()
  positions <- polars::as_polars_lf(genes[c("genome", "chr", "order", "gene", "start", "end")])$
    with_columns(pl$col(c("start", "end"))$cast(pl$Int64))
  unknown <- pl$concat(
    pairs$lazy()$select(gene = "gene1"),
    pairs$lazy()$select(gene = "gene2")
  )$unique(maintain_order = TRUE)$
    join(positions, on = "gene", how = "anti", maintain_order = "left")$
    collect()
  if (nrow(unknown) > 0) {
    stop(
      nrow(unknown),
      " genes in <prefix>.collinearity are not in <prefix>.gff, e.g. ",
      as.vector(unknown[["gene"]])[1],
      call. = FALSE
    )
  }

  side <- function(n) {
    positions$rename(!!!stats::setNames(
      as.list(str_c(c("genome", "chr", "order", "gene", "start", "end"), n)),
      c("genome", "chr", "order", "gene", "start", "end")
    ))
  }
  links <- pairs$lazy()$
    join(side(1), on = "gene1", how = "left", maintain_order = "left")$
    join(side(2), on = "gene2", how = "left", maintain_order = "left")$
    join(
      polars::as_polars_lf(headers[c("block", "orientation")]),
      on = "block",
      how = "left",
      maintain_order = "left"
    )$
    select(
      "block", "orientation",
      "genome1", "chr1", "order1", "gene1", "start1", "end1",
      "genome2", "chr2", "order2", "gene2", "start2", "end2",
      "e_value"
    )$
    collect()
  spans <- links$lazy()$
    group_by("block", .maintain_order = TRUE)$
    agg(
      pl$col(c("genome1", "chr1"))$first(),
      pl$col("start1")$min(),
      pl$col("end1")$max(),
      pl$col(c("genome2", "chr2"))$first(),
      pl$col("start2")$min(),
      pl$col("end2")$max(),
      n_read = pl$len()$cast(pl$Int32)
    )$
    collect() |>
    tibble::as_tibble()
  # ヘッダーのない block のペアは向きが分からず、下のペア数の照合でも数えられない
  stray <- setdiff(spans$block, headers$block)
  if (length(stray) > 0) {
    stop(
      "pairs without an '## Alignment' line in <prefix>.collinearity: block ",
      stray[1],
      call. = FALSE
    )
  }
  # ペアの数がヘッダーの N= と違えば、ファイルが途中で切れている
  n_read <- coalesce(spans$n_read[match(headers$block, spans$block)], 0L)
  if (any(n_read != headers$n_pairs)) {
    stop(
      "incomplete block in <prefix>.collinearity: ",
      headers$block[n_read != headers$n_pairs][1],
      call. = FALSE
    )
  }
  list(
    blocks = left_join(headers, select(spans, -"n_read"), by = "block"),
    links = links
  )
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
    str_c(tandem$gene1, tandem$gene2, sep = "\t"),
    str_c(tandem$gene2, tandem$gene1, sep = "\t")
  )
  genes |>
    arrange(chr, order) |>
    mutate(
      # 異なる染色体の端どうしが誤って同じ array にならないよう、同一染色体であることを確認する
      array = cumsum(!(
        chr == lag(chr, default = "") &
          str_c(lag(gene, default = ""), gene, sep = "\t") %in% tandem_ids
      ))
    ) |>
    mutate(
      array = if_else(duplicated(array) | duplicated(array, fromLast = TRUE), array, NA_integer_)
    )
}

# 図に出るのは一部のペアだけなので、R の表には変換せず polars のまま持つ（links_from() で取り出す）
both_directions <- function(links) {
  # 複数の block に同じ遺伝子ペアが現れる場合、最大の block の向きを採用する
  links <- links$lazy()$
    filter(pl$col("gene1") != pl$col("gene2"))$
    with_columns(
      block_pairs = pl$len()$over("block")$cast(pl$Int32),
      pair_lo = pl$min_horizontal("gene1", "gene2"),
      pair_hi = pl$max_horizontal("gene1", "gene2")
    )$
    sort("block_pairs", "block", descending = c(TRUE, FALSE), maintain_order = TRUE)$
    unique(c("pair_lo", "pair_hi"), keep = "first", maintain_order = TRUE)$
    select("block", "block_pairs", "orientation", "gene1", "gene2")
  # MCScanX はペアを片方向だけに書くので、どちらの遺伝子からも相手を引けるよう両方向にする
  pl$concat(
    links,
    links$select(
      "block", "block_pairs", "orientation",
      gene1 = pl$col("gene2"),
      gene2 = pl$col("gene1")
    )
  )$collect()
}

# gene1 が genes に含まれるペアを、R の表として取り出す
links_from <- function(links, genes) {
  # polars の表は R の外のメモリにあり、saveRDS() では中身が保存されない
  links <- tryCatch(
    polars::as_polars_df(links)$lazy(),
    error = \(e) {
      stop(
        "the links cannot be read, probably because the result was saved and loaded again; ",
        "run parse_MCScanX() again, and before saving, convert them with ",
        "syn$links <- tibble::as_tibble(syn$links)",
        call. = FALSE
      )
    }
  )
  links$filter(pl$col("gene1")$is_in(list(genes)))$collect() |>
    tibble::as_tibble()
}
