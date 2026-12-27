#' @keywords internal
#' @import dplyr
#' @import ggplot2
#' @importFrom polars pl
#' @importFrom stringr str_c str_extract str_flatten str_flatten_comma str_match str_remove str_remove_all str_split_fixed
#' @importFrom tibble tibble
"_PACKAGE"

# dplyr / ggplot2 の列名を R CMD check が未定義の変数と数えないようにする
utils::globalVariables(c(
  "after", "array", "array_end", "array_end2", "array_from", "array_start",
  "array_start2", "array_to",
  "block", "block_pairs", "blocks", "chr", "chr1", "chr2", "chr_prefix",
  "cluster", "copy", "digits", "end", "end1", "end2", "flip", "flip2", "focal1",
  "focal2", "from", "gene", "gene1", "gene2", "genome", "genome1", "genome2",
  "has_focus", "has_strand", "id", "is_collinear", "is_focal", "label_colour", "label_face",
  "label_x", "left_mb", "len", "longest", "max_block_pairs", "mid", "mid_track",
  "middle", "n_genes", "n_pairs", "n_partners", "name", "opposite",
  "order1", "order2",
  "orientation", "overlap", "pair_hi", "pair_lo", "priority", "ribbon_edge",
  "ribbon_fill", "right_mb", "seq_id", "short_id", "shorter", "side", "span_bp",
  "start", "start1", "start2", "strand", "to", "track", "track2", "unit1", "unit2",
  "x", "xend", "y"
))
