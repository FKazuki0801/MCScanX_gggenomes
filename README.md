# MCScanX.gggenomes

> [!IMPORTANT]
> **This package was vibe coded.** An AI (Claude Code) wrote the code from a researcher's instructions. Check the figures against your own data before you use them in a paper.

English | [日本語](README.ja.md)

MCScanX.gggenomes is an R package that draws microsynteny from [MCScanX](https://github.com/wyp1125/MCScanX) results. You name a gene or a region, and it finds the collinear regions in the other genomes and draws them gene by gene with [gggenomes](https://github.com/thackl/gggenomes). It is not an official part of MCScanX.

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

reg <- find_regions(
  syn,
  focus = "spA_g012",
  tracks = c(spB = 1, spA = 1, spC = 1),
  flank = 8
)
reg$candidates

p <- plot_synteny(reg, labels = c(spA = "Species a"))
ggplot2::ggsave("synteny.pdf", p, device = cairo_pdf, width = 330, height = 203, units = "mm")
```

- `focus` is a gene ID or a region such as `"spA_Chr1:10000-50000"`.
- `tracks` lists the genomes from top to bottom, with the number of regions to draw for each.
- `flank` is the number of genes added on each side of the focus. The range is then extended, by up to `max_gap` genes on each side, until both ends are collinear genes. If there is none, you get a warning.
- `reg$candidates` lists all partner regions that were found, best first within each genome.
- `labels` gives species names, which are drawn in italics.
- `shorten` takes a function that shortens long gene IDs, for example `shorten = \(id) sub("^rna-", "", id)`.

The gene names are spaced for a figure 330 mm wide. Use a height of 143 mm for two tracks, and 99 + 52 × (number of tracks − 1) mm for more. The default font is Helvetica Neue; choose another with `font` if it is not installed.

See the [function reference](docs/reference.md) for all arguments and return values.

## Reading the figure

- Filled genes have a collinear partner in another track. White genes, marked with `*`, have none in the tracks shown, but may have homologs elsewhere.
- Collinear genes are not always orthologs. Paralogs from old whole-genome duplications are collinear too, so compare the number of matched genes (`n_genes`) between the top regions in `reg$candidates`.
- "(rev.)" marks a region that runs opposite to the focus and is drawn right to left. This alone does not show an inversion.
- A black line joins the names of tandem duplicates, and one ribbon covers the whole array.

## Citation

Please cite MCScanX and gggenomes when you use the figures.

- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- gggenomes: run `citation("gggenomes")` in R.

## License

MIT
