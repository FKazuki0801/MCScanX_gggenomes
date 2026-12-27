# Function reference

English | [日本語](reference.ja.md)

The functions are used in this order: `parse_MCScanX()`, `find_regions()`, `plot_synteny()`. Then `save_synteny()` saves the figure, and `gene_pairs()` and `region_genes()` list the gene pairs and the genes in it. Back to the [README](../README.md).

## parse_MCScanX()

Reads the MCScanX files, writes three tables, and returns the data for `find_regions()`.

```r
parse_MCScanX(prefix, out = prefix, genome = NULL, strand = NULL)
```

| Argument | Meaning |
|---|---|
| `prefix` | Path and prefix of the MCScanX files, for example `"MCScanX"` |
| `out` | Path and prefix of the tables to write. By default they go next to the input. Files of the same name are replaced. If `NULL`, no tables are written |
| `genome` | Optional regular expression matching the genome name inside each chromosome name, for example `"^[^_]+"`. If `NULL` (default), each chromosome keeps its own name. Non-matching chromosomes keep their own name |
| `strand` | Optional paths of GFF3 files, or BED files with at least six columns, from which to read the strand of the genes, for example `c("At.gff3.gz", "Al.gff3.gz")`. The [README](../README.md#strand) explains how gene IDs are matched |

It stops if a file is incomplete or if `.collinearity` contains a gene that is not in `.gff`. It also stops if no gene is found in the files given to `strand`.

### Return value

A list of two tables.

`genes` has one row per gene.

| Column | Meaning |
|---|---|
| `genome` | Genome: the chromosome name by default, or the part matched by `genome` |
| `chr` | Chromosome |
| `order` | Rank of the gene along the chromosome |
| `gene` | Gene ID |
| `start`, `end` | Position in bp |
| `strand` | `+` or `-`; `NA` if unknown |
| `array` | Number of the tandem array the gene belongs to; `NA` if it has no tandem duplicate next to it |

`links` has two rows per collinear pair, one in each direction, so that the partners of any gene can be looked up in `gene1`. It is a polars data frame, because it can have millions of rows; `tibble::as_tibble(syn$links)` converts it.

A polars data frame cannot be saved with `saveRDS()`. To save the result, or the result of `find_regions()`, which contains it, convert `links` first. `find_regions()` accepts both forms.

```r
syn$links <- tibble::as_tibble(syn$links)
saveRDS(syn, "syn.rds")
```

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

Makes a numbered list of the regions that are collinear with a region, in all genomes. `plot_synteny()` draws from this list.

```r
find_regions(syn, region, flank = 10, max_gap = 25)
```

| Argument | Meaning |
|---|---|
| `syn` | Result of `parse_MCScanX()` |
| `region` | Region such as `"spA_Chr1:10000-50000"`. Only genes that lie entirely in it are used. A gene ID stands for the region around that gene |
| `flank` | Number of genes to include on each side of the gene. Used only when `region` is a gene ID. The region is widened, if needed, to include all tandem duplicates of the gene |
| `max_gap` | Largest distance, in genes, between blocks that are joined into one region. The default is that of MAX GAPS in MCScanX. Raise it to draw blocks further apart as one track, with the genes between them |

A listed region covers the partners of the genes in the region you give, with all their tandem duplicates, not whole MCScanX blocks. Partners in the same block are in one region, except when they lie on both sides of the region you give: then there is one region on each side. Different blocks are joined if they overlap or lie within `max_gap` genes of each other, because an inversion, for example, breaks one stretch into several blocks.

If no region is collinear with it, you get a warning and only the region you gave is listed.

### Return value

An object to give to `plot_synteny()`. It also holds the result of `parse_MCScanX()`, from which the genes and ribbons are drawn, but printing it shows only the list of regions. The list is also available as the data frame `found$regions`, with one row per region. The first row is the region you gave, and only `region` and `genome` are filled in. The other rows are the regions collinear with it, best first.

| Column | Meaning |
|---|---|
| `region` | The region as `chromosome:start-end` |
| `genome` | Genome |
| `n_genes` | Number of genes in the region you gave that have a partner in this region. This is the main ranking criterion |
| `n_partners` | Number of partner genes in this region |
| `has_focus` | `TRUE` if the gene you gave, or a copy in its tandem array, has a partner here. `NA` if you gave a region |
| `orientation` | `plus` if the region runs in the same direction as the region you gave, `minus` if it is reversed |
| `max_block_pairs` | Number of pairs in the largest MCScanX block involved |
| `blocks` | Numbers of the MCScanX blocks involved. For a pair found in several blocks, only the largest is listed |

## plot_synteny()

Draws regions listed by `find_regions()`, one track each.

```r
plot_synteny(
  found,
  show = seq_len(nrow(found$regions)),
  focus = found$focus,
  labels = NULL,
  shorten = identity,
  colours = c("#009988", "#FFFFFF", "#CC3311"),
  ribbon_colour = "#44BB99",
  curve = 5,
  font = "Helvetica Neue",
  adjacent_only = FALSE
)
```

| Argument | Meaning |
|---|---|
| `found` | Result of `find_regions()` |
| `show` | Numbers of the regions to draw, from top to bottom, for example `c(2, 3)`. By default all of them are drawn. Region 1, the one you gave, is always drawn at the top, unless you include 1 to put it elsewhere, as in `c(2, 1, 3)` |
| `focus` | ID of the gene to highlight together with its tandem duplicates and partners. By default the gene you gave to `find_regions()`. `NULL` highlights none |
| `labels` | Species names by genome, drawn in italics, for example `c(spA = "Species a")`. Other genomes keep their own name. A name that is not a genome in the data gives a warning |
| `shorten` | Function that shortens gene IDs in the figure. IDs that would become the same within a genome are kept in full |
| `colours` | Colours of collinear genes, genes without a partner, and the focal gene with its partners, in this order |
| `ribbon_colour` | Colour of the ribbons |
| `curve` | Curvature of the ribbons; 0 makes them straight |
| `font` | Font of all text |
| `adjacent_only` | If `TRUE`, ribbons join only neighbouring tracks. By default, a gene without a partner in the next track is joined to its partner further down, across the tracks between them. The fill of the genes is the same in both cases |

The region with the focal gene is drawn left to right, or the top one if no gene is highlighted. Regions that run opposite to it are drawn right to left.

Genes with a known strand are drawn as arrows that point in the direction of transcription, and the others as boxes.

### Return value

A `gggenomes` (and `ggplot2`) object. You can extend it with gggenomes layers (such as `gggenomes::add_feats()`, `geom_feat()`, `add_links()`, and `geom_wiggle()`) as well as `theme()` and other ggplot2 functions, and save it with [`save_synteny()`](#save_synteny). Tracks are indexed from top to bottom as `seq_id = "1"`, `"2"`, … (`gggenomes::pull_seqs(p)` shows the mapping to chromosomes and coordinates).

## save_synteny()

Saves a figure of `plot_synteny()` at the size it is made for: 330 mm wide, and 143 mm high for two tracks or 99 + 52 × (number of tracks − 1) mm for more.

```r
save_synteny(plot, file, height = NULL)
```

| Argument | Meaning |
|---|---|
| `plot` | Figure made by `plot_synteny()`, with or without added layers |
| `file` | File to write, for example `"synteny.pdf"`. The extension sets the format. An existing file is replaced |
| `height` | Height in mm. By default it is set from the number of tracks. Raise it if you added a title or other elements that need space |

The font is embedded in PDF files. Bitmaps such as PNG have 300 dpi. The function returns `file`, invisibly.

## gene_pairs()

Lists the collinear gene pairs between regions listed by `find_regions()`. These are the pairs behind the ribbons of `plot_synteny()`.

```r
gene_pairs(found, show = seq_len(nrow(found$regions)))
```

| Argument | Meaning |
|---|---|
| `found` | Result of `find_regions()` |
| `show` | Numbers of the regions, as in `plot_synteny()`. Region 1 is always included |

The table has every pair between the regions, also those whose ribbons are left out with `adjacent_only = TRUE`. When a gene matches several tandem duplicates, MCScanX keeps only one representative pair. Only that pair is listed, although the ribbon covers the whole array.

### Return value

A tibble with one row per pair, sorted by region and position. Gene 1 is in the region that comes first in `show`.

| Column | Meaning |
|---|---|
| `region1`, `region2` | Numbers of the two regions in the list of `find_regions()` |
| `genome1`, `gene1`, `chr1`, `start1`, `end1`, `strand1` | Gene 1 and its position. The strand is `NA` if unknown |
| `genome2`, `gene2`, `chr2`, `start2`, `end2`, `strand2` | The same for gene 2 |
| `block` | Number of the MCScanX block. For a pair found in several blocks, the largest |
| `orientation` | Orientation of that block in MCScanX, `plus` or `minus` |

## region_genes()

Lists every gene in regions listed by `find_regions()`, also those without a collinear partner, and adds their annotation from eggNOG-mapper, from a table of your own, or from both.

```r
region_genes(found, show = seq_len(nrow(found$regions)), eggnog = NULL, annotation = NULL)
```

| Argument | Meaning |
|---|---|
| `found` | Result of `find_regions()` |
| `show` | Numbers of the regions, as in `plot_synteny()`. Region 1 is always included |
| `eggnog` | Optional paths of `.emapper.annotations` files from eggNOG-mapper, which may be gzipped, for example one for each genome. The protein IDs must be the same as the gene IDs in `<prefix>.gff` |
| `annotation` | Optional data frame with annotation of your own: the gene IDs, as in `<prefix>.gff`, in a column called `gene`, one row per gene, and any other columns |

If a gene in the regions has more than one row in `annotation`, for example one for each InterProScan domain, the function stops with an error. Combine the rows of each gene first. If no gene in the regions is found in `eggnog` or in `annotation`, a warning is given, because the IDs probably differ.

### Return value

A tibble with one row per gene, in the order of `show` and then by position. A gene that lies in two of the regions is listed in both.

| Column | Meaning |
|---|---|
| `region` | Number of the region in the list of `find_regions()` |
| `genome`, `gene`, `chr`, `start`, `end`, `strand` | The gene and its position. The strand is `NA` if unknown |
| Columns of `eggnog` | All columns of the files except the query, as text. `NA` where eggNOG-mapper wrote `-`, and for genes that are not in the files. The columns depend on the version of eggNOG-mapper: version 2 writes a `Description`, but version 3.0.0-beta6 does not |
| Columns of `annotation` | All other columns of the data frame. `NA` for genes that are not in it. Columns whose name is already taken get the suffix `_annotation` |
