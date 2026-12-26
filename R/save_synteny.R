#' Save a figure at the size it is made for
#'
#' Saves a figure of [plot_synteny()] 330 mm wide, with a height that suits the number
#' of tracks: 143 mm for two tracks, and 99 mm + 52 mm per gap between tracks for
#' more. The gene names are spaced for this size, and may overlap in a smaller figure.
#'
#' The format follows from the file extension, as in [ggplot2::ggsave()]. PDF files
#' are written with [grDevices::cairo_pdf()], which embeds the font. Bitmaps such as PNG
#' have 300 dpi.
#'
#' @param plot Figure made by [plot_synteny()], with or without added layers.
#' @param file File to write, e.g. `"synteny.pdf"`. An existing file is replaced.
#' @param height Height in mm. By default it is set from the number of tracks. Raise it
#'   if you added a title or other elements that need space.
#'
#' @return `file`, invisibly.
#' @export
#' @examples
#' dir <- system.file("extdata", package = "MCScanX.gggenomes")
#' syn <- parse_MCScanX(file.path(dir, "example"), out = NULL)
#' p <- plot_synteny(find_regions(syn, "spA_g012", flank = 4), font = "sans")
#' save_synteny(p, file.path(tempdir(), "synteny.pdf"))
save_synteny <- function(plot, file, height = NULL) {
  stopifnot(
    "plot must be a figure made by plot_synteny()" = inherits(plot, "gggenomes"),
    "file must be a single path" = is_string(file),
    "height must be a single positive number of mm" =
      is.null(height) ||
        (is.numeric(height) && length(height) == 1 && is.finite(height) && height > 0)
  )
  if (is.null(height)) {
    height <- figure_height(nrow(gggenomes::pull_seqs(plot)))
  }
  is_pdf <- grepl("\\.pdf$", file, ignore.case = TRUE)
  if (is_pdf && !has_cairo()) {
    stop(
      "cannot write PDF, because R cannot load Cairo; ",
      "on macOS, install XQuartz (https://www.xquartz.org), or save as PNG",
      call. = FALSE
    )
  }
  ggsave(
    file,
    plot,
    # 既定の pdf() はシステムフォントを埋め込まない
    device = if (is_pdf) grDevices::cairo_pdf,
    width = FIGURE_MM,
    height = height,
    units = "mm",
    dpi = 300
  )
  invisible(file)
}

# cairo_pdf() は Cairo を読み込めなくても警告だけで終わり、古いファイルがあればそのまま残る。
# capabilities("cairo") は、読み込めないときも TRUE を返すので使えない
has_cairo <- function() {
  nzchar(suppressWarnings(grDevices::grSoftVersion()[["cairo"]]))
}

FIGURE_MM <- 330 # 遺伝子名の間隔（LABEL_GAP と PANEL_MM）は、この幅に合わせてある

# 遺伝子名は、一番上のトラックでは上に、ほかのトラックでは下に書く。2 トラックでは間に名前が入らないので、その分低い
figure_height <- function(n_tracks) {
  if (n_tracks == 2) 143 else 99 + 52 * (n_tracks - 1)
}
