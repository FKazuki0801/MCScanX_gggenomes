# MCScanX.gggenomes

> [!IMPORTANT]
> **This package was vibe coded.** The code was written with AI (Claude Code and Gemini) from a researcher's instructions. Check the figures against your own data before you use them in a paper.

English | [日本語](README.ja.md)

MCScanX.gggenomes is an R package that draws microsynteny from [MCScanX](https://github.com/wyp1125/MCScanX) results. You give a region or a gene, and it lists the regions collinear with it. The regions you choose are drawn gene by gene with [gggenomes](https://github.com/thackl/gggenomes). It is not an official part of MCScanX.

The default colours are from [Paul Tol's colour schemes](https://sronpersonalpages.nl/~pault/), which are designed to be easy to tell apart, also for colour-blind readers. We recommend these schemes if you change the colours or add your own elements to the figure.

![Microsynteny around FLC in Arabidopsis thaliana and A. lyrata](docs/images/FLC_synteny.svg)

The region around *FLC* (AT5G10140) in *Arabidopsis thaliana* and the collinear region in *A. lyrata*. The [example](docs/example-pipeline.md) shows how to make this figure.

## Installation

You need R 4.3.0 or later. Install the package from GitHub with [pak](https://pak.r-lib.org/), which also installs the packages it depends on. One of them, [polars](https://pola-rs.github.io/r-polars/), is not on CRAN, so add the R-multiverse repository first.

```r
# install.packages("pak")
pak::repo_add(multiverse = "https://community.r-multiverse.org")
pak::pak("FKazuki0801/MCScanX_gggenomes")
```

The repository is called `MCScanX_gggenomes`, but the package is loaded as `MCScanX.gggenomes`, because R package names cannot contain an underscore.

### Fixed versions

The command above installs the latest version of this package. To install a certain version, add its tag, for example `pak::pak("FKazuki0801/MCScanX_gggenomes@v0.10.1")`. The packages it depends on may still be newer than the ones used to develop it.

To fix their versions as well, for example for a paper, use `renv.lock`, which records them. Clone the tag in a terminal:

```sh
git clone --branch v0.10.1 https://github.com/FKazuki0801/MCScanX_gggenomes.git
```

Then start R in the `MCScanX_gggenomes` folder and run:

```r
renv::restore()
renv::install(".")
```

[renv](https://rstudio.github.io/renv/) installs itself when R starts in this folder. The fixed versions are used only by R sessions started there, so run your analysis in this folder, too. Use the R version recorded in `renv.lock` if you can. The R-multiverse repository above offers only the latest version of polars. After an update, the recorded version may have to be built from source, which needs Rust.

## Input

Put these files in one folder, all with the same prefix. For the prefix `MCScanX`, `parse_MCScanX("MCScanX")` reads:

| File | Needed | Contents |
|---|---|---|
| `MCScanX.gff` | Yes | The gene positions given to MCScanX: chromosome, gene, start and end, separated by tabs, without a header |
| `MCScanX.collinearity` | Yes | The collinear blocks found by MCScanX |
| `MCScanX.tandem` | Only to mark tandem duplicates | Tandem pairs, written by MCScanX when it runs without `-a`. If the file is missing, you get a warning and the figure is drawn without the marks |

### Genome names

By default, `parse_MCScanX()` keeps each chromosome name as `genome`. To group chromosomes by species, pass a regular expression to `genome` that matches the genome part of the chromosome name. Chromosomes that do not match keep their own name.

| Chromosome | `genome` argument | Extracted `genome` |
|---|---|---|
| `spA_Chr01` | `NULL` (default) | `spA_Chr01` |
| `spA_Chr01` | `"^[^_]+"` | `spA` |
| `Sa01` | `"^[A-Za-z]+"` | `Sa` |
| `At_Chr1`, `ChrC` | `"^[^_]+"` | `At`, `ChrC` |

If two species both have a `Chr1`, add a prefix for each species, such as `At_Chr1`, before you run MCScanX.

### Strand

The MCScanX input does not contain the strand of the genes. To draw genes as arrows, give `strand` the GFF3 files of the genomes, or BED files with at least six columns. The files may be compressed with gzip.

```r
syn <- parse_MCScanX("MCScanX", strand = c("At.gff3.gz", "Al.gff3.gz"))
```

The gene IDs must be the same as in `MCScanX.gff`. In GFF3 files, they are looked up in `ID`, `Name`, `gene_id`, `transcript_id`, `protein_id`, `locus_tag` and `gene`, and a prefix such as `gene:` is ignored. If you changed the gene IDs for MCScanX, the original GFF3 file does not match. Write a BED file with the changed IDs instead. If the strand of a gene is not found, or the gene is on both strands, you get a warning and the gene is drawn as a box.

## Output tables

`parse_MCScanX()` returns the data for `find_regions()` and also writes three tables. They go next to the input unless you set `out`, and they replace files of the same name.

| File | One row per |
|---|---|
| `MCScanX_genes.tsv.gz` | Gene, with its rank along the chromosome (`order`) and its strand, if you gave `strand` |
| `MCScanX_blocks.tsv.gz` | Collinear block, with score, E-value, orientation and the range on both sides |
| `MCScanX_links.tsv.gz` | Collinear gene pair, with the coordinates of both genes |

## Usage

The package includes a small synthetic data set.

```r
library(MCScanX.gggenomes)

dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- parse_MCScanX(
  file.path(dir, "example"),
  out = "example",
  genome = "^[^_]+",
  strand = file.path(dir, "example.bed")
)

# 1. List the collinear regions
found <- find_regions(syn, region = "spA_g012", flank = 8)
found

# 2. Draw the ones you choose by number, from top to bottom
p <- plot_synteny(found, show = c(2, 3), labels = c(spA = "Species a"))
save_synteny(p, "synteny.pdf")

# 3. List the gene pairs in the figure
pairs <- gene_pairs(found, show = c(2, 3))
readr::write_tsv(pairs, "synteny_pairs.tsv")

# 4. List all genes in the figure, with their annotation
eggnog <- file.path(dir, "example.emapper.annotations")
genes <- region_genes(found, show = c(2, 3), eggnog = eggnog)
readr::write_tsv(genes, "synteny_genes.tsv")
```

`find_regions()` makes a numbered list: the region you give is number 1, followed by every region collinear with it in any genome, best first. How many there are depends on the MCScanX result. For the example, `found` prints:

```text
                 region genome n_genes n_partners has_focus orientation max_block_pairs blocks
1 spA_Chr1:24991-114768    spA      NA         NA        NA        <NA>              NA   <NA>
2 spC_Chr1:69053-150820    spC      14         14      TRUE       minus              27      1
3 spB_Chr1:28620-123795    spB      14         14      TRUE        plus              27      0
```

To choose regions, look at `n_genes`, the number of genes in region 1 that have a partner there, and at `has_focus`, which is `TRUE` if the gene you gave, or one of its tandem duplicates, has a partner there. The [function reference](docs/reference.md#find_regions) explains the other columns.

- `region` is a region such as `"spA_Chr1:10000-50000"`, or a gene ID, which stands for the region around that gene. Only genes that lie entirely in the region are used.
- `flank` is the number of genes to include on each side of the gene. It is used only with a gene ID. The default is 10.
- `max_gap` is the largest distance, in genes, between blocks that are listed as one region. The default is 25. Raise it if a region you want to draw as one track is listed in pieces.

`plot_synteny()` draws regions from that list, one track each.

- `show` gives the numbers of the regions to draw, from top to bottom. Without it, all of them are drawn. Region 1, the one you gave, is always drawn at the top. To put it elsewhere, include 1, for example `show = c(2, 1, 3)`. You can choose several regions of the same genome, for example to compare duplicated regions.
- If you gave a gene ID to `find_regions()`, that gene is highlighted. `focus` sets another gene, or none with `NULL`.
- `labels` gives species names by genome name, which are drawn in italics, for example `c(Chr = "Arabidopsis thaliana")`.
- `shorten` takes a function that shortens long gene IDs, for example `shorten = \(id) sub("^rna-", "", id)`.

`gene_pairs()` lists the collinear gene pairs between the same regions, with their positions, strands and MCScanX blocks, for example for a supplementary table.

`region_genes()` lists every gene in these regions, also those without a collinear partner. Give the `.emapper.annotations` files of [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) to `eggnog` to add their columns, such as `Preferred_name`, `GOs` and `PFAMs`. The protein IDs must be the same as the gene IDs in the MCScanX input.

To add annotation of your own, give `annotation` a data frame with the gene IDs in a column called `gene`, one row per gene, for example `annotation = readr::read_tsv("my_annotation.tsv")`. You can use `eggnog` and `annotation` together.

`save_synteny()` saves the figure 330 mm wide, with a height that suits the number of tracks. The gene names are spaced for this size. If you use `ggplot2::ggsave()` instead, use the same width, and a height of 143 mm for two tracks or 99 + 52 × (number of tracks − 1) mm for more. A track has room for the names of about 68 genes. With more, the names may overlap and you get a warning. The default font is Helvetica Neue; choose another with `font` if it is not installed.

See the [function reference](docs/reference.md) for all arguments and return values. For an example with real genomes, see the [*FLC* example](docs/example-pipeline.md).

## Extending the figure with gggenomes

`plot_synteny()` returns a `gggenomes` (and `ggplot2`) object, so you can layer extra annotations on top of the synteny figure using [gggenomes](https://thackl.github.io/gggenomes/) and `ggplot2` functions. For example, you can overlay transposable elements, conserved motifs, domains, extra BLAST links, or signal/coverage tracks in genomic coordinates (bp).

![Microsynteny around FLC extended with gggenomes features and wiggle signal](docs/images/FLC_synteny_extended.svg)

Illustrative example built on the *FLC* synteny plot: blue bars (TE) added with `add_feats()` + `geom_feat()` and an orange signal track added with `geom_wiggle()` (the TE and signal tracks are simulated for illustration).

Tracks are numbered `"1"`, `"2"`, … from top to bottom as `seq_id`. Run `gggenomes::pull_seqs(p)` to check each track's `seq_id`, chromosome, and coordinate range.

```r
# Overlay features (e.g. transposable elements) and a signal track in genomic coordinates (bp)
te <- tibble::tibble(
  seq_id = c("1", "2"),
  start  = c(3167000L, 4057000L),
  end    = c(3170500L, 4060500L),
  name   = c("TE", "TE")
)

# A simulated signal in bins of 500 bp, with a peak at FLC
peak <- function(seq_id, from, to, centre) {
  start <- seq(from, to - 500, by = 500)
  tibble::tibble(seq_id, start, end = start + 499, score = exp(-((start - centre) / 8000)^2))
}
sig <- dplyr::bind_rows(
  peak("1", 3149048, 3221795, centre = 3181776),
  peak("2", 3974699, 4085590, centre = 4042984)
)

p2 <- p |>
  gggenomes::add_feats(te = te, signal = sig) +
  gggenomes::geom_feat(data = gggenomes::feats(te), colour = "#0077BB", linewidth = 3.5) +
  gggenomes::geom_feat_note(
    ggplot2::aes(label = name), data = gggenomes::feats(te),
    nudge_y = -0.10, family = "Helvetica Neue"
  ) +
  gggenomes::geom_wiggle(
    ggplot2::aes(z = score),
    data = gggenomes::feats(signal),
    geom = "ribbon",
    bounds = c(0, 0, 1),
    fill = scales::alpha("#EE7733", 0.35),
    colour = "#EE7733",
    height = 0.16,
    offset = 0.05
  )
```

You can also add links with `gggenomes::add_links()` and `geom_link()`, or customise titles, legend placement, and styling with `ggplot2::labs()` and `ggplot2::theme()`:

```r
p +
  ggplot2::labs(title = "Microsynteny around FLC") +
  ggplot2::theme(
    legend.position = "top",
    plot.title = ggplot2::element_text(face = "bold", size = 13),
    plot.background = ggplot2::element_rect(fill = "#F8F8F8", colour = NA)
  )
```

Use `ggplot2::theme()` rather than replacing the whole theme with `theme_minimal()` or `theme_bw()`, which would clear the scale bar settings (if you replace the complete theme, re-add `gggenomes::axis_scalebar()`).

## Reading the figure

- Genes are drawn to scale. An arrow points in the direction of transcription, and a box is a gene of unknown strand. All genes are boxes if you did not give [`strand`](#strand) to `parse_MCScanX()`.
- Filled genes have a collinear partner in another track. White genes, marked with `*`, have none in the tracks shown, but may have homologs elsewhere.
- Collinear genes are not always orthologs. Paralogs from old whole-genome duplications are collinear too, so compare the number of matched genes (`n_genes`) between the regions listed by `find_regions()`.
- "(rev.)" marks a region drawn right to left because it runs opposite to the region with the focal gene, or to the top region if no gene is highlighted. This alone does not show an inversion. The arrows in it are turned, too, so they can be compared with those of the other tracks.
- A black line joins the names of tandem duplicates, and one ribbon covers the whole array. When a gene matches several tandem duplicates, MCScanX keeps only one representative pair, so the focal gene and its partners are highlighted together with all copies in their arrays.

## Citation

When you use the figures, please cite this package, MCScanX, and gggenomes. `citation("MCScanX.gggenomes")` prints all three, with BibTeX entries and the version you have installed.

- Fukushima K (2026) MCScanX.gggenomes: Draw Microsynteny from 'MCScanX' Results with 'gggenomes'. R package. <https://github.com/FKazuki0801/MCScanX_gggenomes>
- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- Hackl T, et al. (2024) gggenomes: effective and versatile visualizations for comparative genomics. *arXiv*. <https://doi.org/10.48550/arXiv.2411.13556>

## Changes

See [NEWS.md](NEWS.md) for the changes in each version. Scripts written for 0.1.0 need changes to work with later versions.

## Contact

Kazuki Fukushima. Please report bugs and ask questions in [GitHub Issues](https://github.com/FKazuki0801/MCScanX_gggenomes/issues).

## License

MIT
