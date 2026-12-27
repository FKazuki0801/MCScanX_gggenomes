# MCScanX.gggenomes (development version)

- `find_regions()` and `plot_synteny()` now compute region orientation with `stats::cor(..., method = "kendall")`, avoiding quadratic memory use on very large regions.
- `parse_MCScanX()` now reads gene coordinates larger than the 32-bit integer limit (above 2.14 Gb) and writes them as whole numbers in the output tables.
- `parse_MCScanX()` checks for duplicate block numbers in `.collinearity`, keeps tandem arrays within one chromosome, and validates `prefix` and `out`.
- `plot_synteny()` checks that `shorten` is a function and that `labels` has unique, non-empty genome names.

# MCScanX.gggenomes 0.10.0

- `region_genes()` is new. It lists all genes in the regions you choose, with positions and strands, and adds their annotation from the `.emapper.annotations` files of eggNOG-mapper, from a data frame of your own, or from both.
- `find_regions()` widens a region, if needed, to include all tandem duplicates of the partner genes in it. Before, duplicates at the ends of a region could be missing from the figure, because MCScanX keeps only one representative pair. The distance for `max_gap` is now measured from the ends of the tandem arrays.
- `parse_MCScanX()` orders genes that start at the same position by ID, as MCScanX does. Before, tandem duplicates among them could be missed.
- `plot_synteny()` gives a warning if `labels` has a name that is not a genome in the data.
- The README explains how to install fixed versions of this package and the packages it depends on.

# MCScanX.gggenomes 0.9.1

- `save_synteny()` stops with an error if R cannot load Cairo, which PDF files need. Before, it only gave a warning, wrote nothing, and left an older file of the same name in place.
- `plot_synteny()` leaves out the direct ribbon between two tracks also when the tandem array between them is linked to each by a different copy.
- `plot_synteny()` removes genome names from chromosome names as they are written. Names with characters such as `(` or `.` could cause an error or remove the wrong text.
- `parse_MCScanX()` reads GFF3 files that end with sequences whose header lines contain a tab.
- `show` must be numeric. Numbers in quotes gave an unclear error.

# MCScanX.gggenomes 0.9.0

- `gene_pairs()` is new. It lists the collinear gene pairs between the regions you choose, with positions, strands and MCScanX blocks, for example for a supplementary table.
- `save_synteny()` is new. It saves a figure at the size that suits the number of tracks, and embeds the font in PDF files.

# MCScanX.gggenomes 0.8.1

- `parse_MCScanX()` again reads GFF3 and BED files with characters that are not UTF-8, and `.collinearity` files with lines of only spaces. Version 0.8.0 stopped with an error.
- `find_regions()` and `plot_synteny()` say what to do if they are given a result that was saved with `saveRDS()` while `links` was a polars data frame. This also applies to the result of `find_regions()`. To save either, first run `syn$links <- tibble::as_tibble(syn$links)`.
- `citation("MCScanX.gggenomes")` shows how to cite the package, MCScanX, and gggenomes.

# MCScanX.gggenomes 0.8.0

- `parse_MCScanX()` reads the files with [polars](https://pola-rs.github.io/r-polars/) and is much faster with large results. The tables it writes are the same as before.
- polars is a new dependency. It is not on CRAN; the README shows how to install it.
- `links` in the result of `parse_MCScanX()` is now a polars data frame. Use `tibble::as_tibble()` to convert it. It cannot be saved with `saveRDS()`; run `parse_MCScanX()` again instead.
- `parse_MCScanX()` writes no tables if `out` is `NULL`.

# MCScanX.gggenomes 0.7.0

- `plot_synteny()` has a new argument, `adjacent_only`. With `TRUE`, ribbons join only neighbouring tracks, which keeps figures with many tracks readable. The default draws the same ribbons as before.

# MCScanX.gggenomes 0.6.0

- `find_regions()` has a new argument, `max_gap`, the largest distance in genes between blocks that are joined into one region. The default, 25, gives the same regions as before. Unlike the argument of that name in 0.2.0, it never splits a block.
- Long gene names below the bottom track no longer touch the scale bar in a figure of the recommended size.

# MCScanX.gggenomes 0.5.0

- `parse_MCScanX()` has a new argument, `strand`, which takes GFF3 or BED files. Genes whose strand is found there are drawn by `plot_synteny()` as arrows that point in the direction of transcription. The others are drawn as boxes, as before.
- The table of genes has a new column, `strand`. Run `parse_MCScanX()` again if you saved its result with an earlier version.
- Ribbons between a region drawn left to right and one drawn right to left are no longer twisted.

# MCScanX.gggenomes 0.4.0

- `plot_synteny()` highlights the focal gene and its partners together with their tandem duplicates. The legend says "Focal tandem array" when several copies of the focal gene are shown.
- `has_focus` in the list from `find_regions()` is `TRUE` if the given gene or any of its tandem duplicates has a partner. This can change the order of the regions. When a gene matches several tandem duplicates, MCScanX keeps only one representative pair, so the other copies appeared to have no partners before.
- `find_regions()` widens the region around a gene, if needed, to include all its tandem duplicates.
- The help pages show links, code and lists as intended.
- `plot_synteny()` writes the focal gene in the legend with the same name as in the figure when `shorten` gives several genes the same name.
- `plot_synteny()` stops with a clear message if `colours` does not have three colours or `labels` has no names. Labels without names were ignored before.
- `find_regions()` no longer accepts a `flank` that is not a whole number, or a region without digits such as `Chr1:,-10000`.
- `parse_MCScanX()` stops if `.collinearity` contains pairs of a block that has no `## Alignment` line.

# MCScanX.gggenomes 0.3.0

- `find_regions()` no longer splits an MCScanX block into several regions, except when its genes lie on both sides of the given region. The `max_gap` argument, which could do so, is gone. Different blocks are joined if they overlap or lie within 25 genes of each other.
- `plot_synteny()` always draws the region given to `find_regions()`, at the top unless `show` places it.
- The error for a region written in the wrong form now shows the right form.
- Gene names have a white background, so that they can be read on top of ribbons.

# MCScanX.gggenomes 0.2.0

## Breaking changes

- `find_regions()` lists all regions collinear with a region or gene, and `plot_synteny()` draws the ones you choose by number. The `tracks` argument is gone, and `focus` in `find_regions()` is now called `region`.

  ```r
  # 0.1.0
  reg <- find_regions(syn, "spA_g012", tracks = c(spB = 1, spA = 1))
  plot_synteny(reg)

  # 0.2.0
  found <- find_regions(syn, "spA_g012")
  plot_synteny(found, show = c(3, 1))
  ```

- A region given to `find_regions()` is used as it is. `flank` applies only to a gene ID, and the range is no longer extended to the next collinear gene.

## Other changes

- All genes have a black outline.
- `plot_synteny()` can highlight another gene, or none, with `focus`.

## Bug fixes

- The range around the focus could grow to thousands of genes.
- A region could be drawn in the wrong direction when one of its pairs belonged to a large block.
- The scale bar ignored `font`, and its label touched the bar.
- Quotes in `labels` caused an error.

# MCScanX.gggenomes 0.1.0

- First version.
