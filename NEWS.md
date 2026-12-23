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
