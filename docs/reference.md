# Function reference

English | [日本語](reference.ja.md)

The three functions are used in this order: `parse_MCScanX()`, `find_regions()`, `plot_synteny()`. Back to the [README](../README.md).

## parse_MCScanX()

Reads the MCScanX files, writes three tables, and returns the data for `find_regions()`.

```r
parse_MCScanX(prefix, out = prefix)
```

| Argument | Meaning |
|---|---|
| `prefix` | Path and prefix of the MCScanX files, for example `"MCScanX"` |
| `out` | Path and prefix of the tables to write. By default they go next to the input. Files of the same name are replaced |

It stops if a file is incomplete or if `.collinearity` contains a gene that is not in `.gff`.

### Return value

A list of two tables.

`genes` has one row per gene.

| Column | Meaning |
|---|---|
| `genome` | Genome, taken from the chromosome name |
| `chr` | Chromosome |
| `order` | Rank of the gene along the chromosome |
| `gene` | Gene ID |
| `start`, `end` | Position in bp |
| `array` | Number of the tandem array the gene belongs to; `NA` if it has no tandem duplicate next to it |

`links` has two rows per collinear pair, one in each direction, so that the partners of any gene can be looked up in `gene1`.

| Column | Meaning |
|---|---|
| `block` | Number of the MCScanX block. A pair found in several blocks is kept once, from the largest block |
| `block_pairs` | Number of pairs in that block |
| `orientation` | `plus` if the block runs in the same direction in both regions, `minus` if it is reversed |
| `gene1`, `gene2` | The two genes |

### Files written

`<out>_genes.tsv.gz` has the columns of `genes` except `array`.

`<out>_blocks.tsv.gz` has one row per block.

| Column | Meaning |
|---|---|
| `block` | Block number |
| `score`, `e_value` | Score and E-value of the block, as written by MCScanX |
| `n_pairs` | Number of gene pairs |
| `orientation` | `plus` or `minus` |
| `genome1`, `chr1`, `start1`, `end1` | Range of the block on the first side |
| `genome2`, `chr2`, `start2`, `end2` | Range of the block on the second side |

`<out>_links.tsv.gz` has one row per pair and block. It gives `block`, `orientation`, the six gene columns for each side (`genome1` to `end1`, `genome2` to `end2`), and the E-value of the pair (`e_value`).

## find_regions()

Finds the regions that are collinear with a gene or region, and selects those to draw.

```r
find_regions(syn, focus, tracks, flank = 10, max_gap = 50)
```

| Argument | Meaning |
|---|---|
| `syn` | Result of `parse_MCScanX()` |
| `focus` | Gene ID, or a region such as `"spA_Chr1:10000-50000"` |
| `tracks` | Number of regions to draw for each genome, from top to bottom, for example `c(spB = 1, spA = 1)`. The genome of the focus must be included, and its first region is the focus itself |
| `flank` | Number of genes added on each side of the focus. The range is then extended, by up to `max_gap` genes on each side, until both ends are collinear genes. If there is none, you get a warning |
| `max_gap` | Partner genes more than this number of genes apart are treated as separate regions. Also the limit on how far each side of the range is extended |

### Return value

A list of five items.

`focus` is the gene or region you gave.

`candidates` has one row per partner region found, including those that are not drawn. Within each genome, the best region comes first.

| Column | Meaning |
|---|---|
| `genome`, `chr` | Genome and chromosome |
| `n_genes` | Number of genes in the focal range that have a partner in this region. This is the main ranking criterion |
| `n_partners` | Number of partner genes in this region |
| `has_focus` | `TRUE` if the focal gene has a partner here. Always `FALSE` when the focus is a region |
| `max_block_pairs` | Number of pairs in the largest MCScanX block involved |
| `start`, `end` | Range in bp |
| `from`, `to` | Range as gene ranks (`order`) |
| `flip` | `TRUE` if the region runs opposite to the focus. It is then drawn right to left |
| `blocks` | Numbers of the MCScanX blocks involved |

`regions` has one row per region to draw: `genome`, `chr`, `from`, `to`, `flip`, and `track` (1 is the top track).

`genes` has one row per gene in those regions, with the columns of `regions` and of `genes` from `parse_MCScanX()`.

`pairs` has one row per collinear pair between two tracks. `gene1`, `track`, `start`, `end` and `flip` describe the gene in the upper track, and `gene2`, `track2`, `start2`, `end2` and `flip2` the gene in the lower track.

## plot_synteny()

Draws the regions.

```r
plot_synteny(
  regions,
  labels = NULL,
  shorten = identity,
  colours = c("#009988", "#FFFFFF", "#CC3311"),
  ribbon_colour = "#44BB99",
  curve = 5,
  font = "Helvetica Neue"
)
```

| Argument | Meaning |
|---|---|
| `regions` | Result of `find_regions()` |
| `labels` | Species names by genome, drawn in italics, for example `c(spA = "Species a")`. Other genomes keep their own name |
| `shorten` | Function that shortens gene IDs in the figure |
| `colours` | Colours of collinear genes, genes without a partner, and the focal gene, in this order |
| `ribbon_colour` | Colour of the ribbons |
| `curve` | Curvature of the ribbons; 0 makes them straight |
| `font` | Font of all text |

### Return value

A ggplot object. You can change it with `theme()` and other ggplot2 functions, and save it with `ggsave()`.
