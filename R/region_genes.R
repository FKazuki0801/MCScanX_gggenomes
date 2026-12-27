#' List the genes in regions, with their annotation
#'
#' Lists every gene in the regions drawn by [plot_synteny()], also those without a
#' collinear partner, and adds their annotation from eggNOG-mapper, from a table of your
#' own, or from both. Give the same `show` to both functions.
#'
#' The columns of the annotation depend on the version of eggNOG-mapper. Version 2, for
#' example, writes a `Description`, but version 3.0.0-beta6 does not. The proteins given to
#' eggNOG-mapper must have the same IDs as the genes in `<prefix>.gff`.
#'
#' If a gene in the regions has more than one row in `annotation`, for example one for
#' each InterProScan domain, the function stops with an error. Combine the rows of each
#' gene first. If no gene in the regions is found in `eggnog` or in `annotation`, a
#' warning is given, because the IDs probably differ.
#'
#' @param found Result of [find_regions()].
#' @param show Numbers of the regions, as printed in `found`. By default all of them.
#'   Region 1, the one given to [find_regions()], is always included.
#' @param eggnog Optional paths of `.emapper.annotations` files from eggNOG-mapper, which
#'   may be gzipped, e.g. one for each genome.
#' @param annotation Optional data frame with annotation of your own: the gene IDs, as in
#'   `<prefix>.gff`, in a column called `gene`, one row per gene, and any other columns.
#'
#' @return A tibble with one row per gene, in the order of `show` and then by position.
#'   A gene that lies in two of the regions is listed in both. The columns are
#'   \describe{
#'     \item{`region`}{Number of the region in `found`.}
#'     \item{`genome`, `gene`, `chr`, `start`, `end`, `strand`}{The gene, with its
#'       position. The strand is `NA` if unknown.}
#'   }
#'   followed by all columns of the `eggnog` files except the query, as text. They are
#'   `NA` where eggNOG-mapper wrote `-`, and for genes that are not in the files. The
#'   other columns of `annotation` come last. Those whose name is already taken get the
#'   suffix `_annotation`.
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(file.path(dir, "example"), out = NULL)
#' found <- find_regions(syn, "spA_g012", flank = 4)
#' region_genes(found, show = 2, eggnog = file.path(dir, "example.emapper.annotations"))
#'
#' # Annotation of your own
#' own <- data.frame(gene = c("spA_g012", "spA_g013"), note = c("candidate", "low expression"))
#' region_genes(found, show = 2, annotation = own)
region_genes <- function(
  found,
  show = seq_len(nrow(found$regions)),
  eggnog = NULL,
  annotation = NULL
) {
  stopifnot(
    "eggnog must be NULL or paths of .emapper.annotations files" =
      is.null(eggnog) ||
        (is.character(eggnog) && length(eggnog) > 0 && !anyNA(eggnog)),
    "annotation must be NULL or a data frame with a column called gene" =
      is.null(annotation) ||
        ((is.data.frame(annotation) || inherits(annotation, "polars_data_frame")) &&
          "gene" %in% names(annotation))
  )
  tracks <- read_tracks(found, show, focus = NULL)
  genes <- tracks$genes |>
    mutate(region = tracks$show[track]) |>
    select("region", "genome", "gene", "chr", "start", "end", "strand")
  if (!is.null(eggnog)) {
    found_by_eggnog <- lapply(eggnog, read_eggnog, ids = genes$gene) |>
      bind_rows()
    genes <- add_annotation(genes, found_by_eggnog, "the eggnog files")
  }
  if (!is.null(annotation)) {
    own <- tibble::as_tibble(annotation)
    own$gene <- as.character(own$gene)
    # filter() では、annotation に genes という列があると、genes$gene がその列を指してしまう
    own <- own[own$gene %in% genes$gene, ]
    genes <- add_annotation(genes, own, "annotation")
  }
  genes
}

# 1 遺伝子に複数の行（ドメインごとの行など）があると、遺伝子の数が実際より多く見える表になるので止める
add_annotation <- function(genes, annotation, source) {
  repeated <- annotation$gene[duplicated(annotation$gene)]
  if (length(repeated) > 0) {
    stop("more than one row in ", source, " for ", repeated[1], call. = FALSE)
  }
  if (nrow(annotation) == 0) {
    warning(
      "no gene in these regions is in ",
      source,
      "; IDs must be the same, e.g. ",
      genes$gene[1],
      call. = FALSE
    )
  }
  left_join(genes, annotation, by = "gene", suffix = c("", "_annotation"))
}

# 列の名前と数は eggNOG-mapper の版によって違うので、見出し行（#query）から読む。
# 全ゲノムの結果は 100 万行近くになることもあるので、必要な遺伝子の行だけを取り出す
read_eggnog <- function(path, ids) {
  if (!file.exists(path)) {
    stop("eggnog file not found: ", path, call. = FALSE)
  }
  header <- grep("^#query", readLines(path, n = 1000, warn = FALSE), value = TRUE)
  if (length(header) == 0) {
    stop("not an .emapper.annotations file (no line starts with #query): ", path, call. = FALSE)
  }
  columns <- strsplit(sub("\r$", "", header[1]), "\t", fixed = TRUE)[[1]]
  columns[1] <- "gene"
  scan_tsv(path, columns)$
    join(polars::as_polars_lf(tibble(gene = unique(ids))), on = "gene", how = "semi")$
    collect() |>
    tibble::as_tibble() |>
    mutate(across(-"gene", \(value) na_if(sub("\r$", "", value), "-")))
}
