# MCScanX.gggenomes

> [!IMPORTANT]
> **This package was vibe coded.** An AI (Claude Code) wrote the code from a researcher's instructions. Check the figures against your own data before you use them in a paper.

English | [日本語](README.ja.md)

MCScanX.gggenomes is an R package that draws microsynteny from [MCScanX](https://github.com/wyp1125/MCScanX) results. You give a region or a gene, and it lists the regions collinear with it. The regions you choose are drawn gene by gene with [gggenomes](https://github.com/thackl/gggenomes). It is not an official part of MCScanX.

## Installation

Install the package from GitHub with [pak](https://pak.r-lib.org/), which also installs the packages it depends on.

```r
# install.packages("pak")
pak::pak("FKazuki0801/MCScanX_gggenomes")
```

The repository is called `MCScanX_gggenomes`, but the package is loaded as `MCScanX.gggenomes`, because R package names cannot contain an underscore.

## Input

Put these files in one folder, all with the same prefix. For the prefix `MCScanX`, `parse_MCScanX("MCScanX")` reads:

| File | Needed | Contents |
|---|---|---|
| `MCScanX.gff` | Yes | The gene positions given to MCScanX: chromosome, gene, start and end, separated by tabs, without a header |
| `MCScanX.collinearity` | Yes | The collinear blocks found by MCScanX |
| `MCScanX.tandem` | Only to mark tandem duplicates | Tandem pairs, written by MCScanX when it runs without `-a`. If the file is missing, you get a warning and the figure is drawn without the marks |

The genome is the chromosome name without its final number and `_Chr`: `spA_Chr01` belongs to `spA`, and `Sa01` to `Sa`.

## Output tables

`parse_MCScanX()` returns the data for `find_regions()` and also writes three tables. They go next to the input unless you set `out`, and they replace files of the same name.

| File | One row per |
|---|---|
| `MCScanX_genes.tsv.gz` | Gene, with its rank along the chromosome (`order`) |
| `MCScanX_blocks.tsv.gz` | Collinear block, with score, E-value, orientation and the range on both sides |
| `MCScanX_links.tsv.gz` | Collinear gene pair, with the coordinates of both genes |

## Usage

The package includes a small synthetic data set.

```r
library(MCScanX.gggenomes)

dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- parse_MCScanX(file.path(dir, "example"), out = "example")

# 1. List the collinear regions
found <- find_regions(syn, region = "spA_g012", flank = 8)
found

# 2. Draw the ones you choose by number, from top to bottom
p <- plot_synteny(found, show = c(2, 1, 3), labels = c(spA = "Species a"))
ggplot2::ggsave("synteny.pdf", p, device = cairo_pdf, width = 330, height = 203, units = "mm")
```

`find_regions()` makes a numbered list: the region you give is number 1, followed by every region collinear with it in any genome, best first. How many there are depends on the MCScanX result.

- `region` is a region such as `"spA_Chr1:10000-50000"`, or a gene ID, which stands for the region around that gene.
- `flank` is the number of genes to include on each side of the gene. It is used only with a gene ID.

`plot_synteny()` draws regions from that list, one track each.

- `show` gives the numbers of the regions to draw, from top to bottom. Without it, all of them are drawn. You can choose several regions of the same genome, for example to compare duplicated regions.
- If you gave a gene ID to `find_regions()`, that gene is highlighted. `focus` sets another gene, or none with `NULL`.
- `labels` gives species names, which are drawn in italics.
- `shorten` takes a function that shortens long gene IDs, for example `shorten = \(id) sub("^rna-", "", id)`.

The gene names are spaced for a figure 330 mm wide. Use a height of 143 mm for two tracks, and 99 + 52 × (number of tracks − 1) mm for more. The default font is Helvetica Neue; choose another with `font` if it is not installed.

See the [function reference](docs/reference.md) for all arguments and return values.

## Reading the figure

- Filled genes have a collinear partner in another track. White genes, marked with `*`, have none in the tracks shown, but may have homologs elsewhere.
- Collinear genes are not always orthologs. Paralogs from old whole-genome duplications are collinear too, so compare the number of matched genes (`n_genes`) between the regions listed by `find_regions()`.
- "(rev.)" marks a region drawn right to left because it runs opposite to the region with the focal gene, or to the top region if no gene is highlighted. This alone does not show an inversion.
- A black line joins the names of tandem duplicates, and one ribbon covers the whole array.

## Citation

Please cite MCScanX and gggenomes when you use the figures.

- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- gggenomes: run `citation("gggenomes")` in R.

## License

MIT
