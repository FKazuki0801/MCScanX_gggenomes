#' List the collinear gene pairs between regions
#'
#' Lists the gene pairs behind the ribbons of [plot_synteny()], for example for a
#' supplementary table. Give the same `show` to both functions.
#'
#' The table has every pair between the chosen regions, also those whose ribbons
#' [plot_synteny()] leaves out with `adjacent_only = TRUE`. When a gene matches
#' several tandem duplicates, MCScanX keeps only one representative pair. Only that
#' pair is listed, although the ribbon covers the whole array.
#'
#' @param found Result of [find_regions()].
#' @param show Numbers of the regions, as printed in `found`. By default all of them.
#'   Region 1, the one given to [find_regions()], is always included.
#'
#' @return A tibble with one row per pair, sorted by region and position. Gene 1 is
#'   in the region that comes first in `show`. The columns are
#'   \describe{
#'     \item{`region1`, `region2`}{Numbers of the two regions in `found`.}
#'     \item{`genome1`, `gene1`, `chr1`, `start1`, `end1`, `strand1`}{Gene 1, with its
#'       position. The strand is `NA` if unknown.}
#'     \item{`genome2`, `gene2`, `chr2`, `start2`, `end2`, `strand2`}{The same for
#'       gene 2.}
#'     \item{`block`}{Number of the MCScanX block. For a pair found in several blocks,
#'       the largest.}
#'     \item{`orientation`}{Orientation of that block in MCScanX, `plus` or `minus`.}
#'   }
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(file.path(dir, "example"), out = NULL)
#' found <- find_regions(syn, "spA_g012", flank = 4)
#' gene_pairs(found, show = 2)
gene_pairs <- function(found, show = seq_len(nrow(found$regions))) {
  tracks <- read_tracks(found, show, focus = NULL)
  # 同じ遺伝子が 2 つの領域に入ることもあるので、遺伝子とトラックの組で引く
  side <- function(track, gene, n) {
    genes <- tracks$genes
    at <- match(str_c(track, gene, sep = " "), str_c(genes$track, genes$gene, sep = " "))
    genes[at, c("genome", "gene", "chr", "start", "end", "strand")] |>
      mutate(region = tracks$show[track], .before = 1) |>
      rename_with(\(column) str_c(column, n))
  }
  pairs <- arrange(tracks$pairs, track, track2, start, start2)
  bind_cols(
    side(pairs$track, pairs$gene1, 1),
    side(pairs$track2, pairs$gene2, 2),
    pairs[c("block", "orientation")]
  )
}
