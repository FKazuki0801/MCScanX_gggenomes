# Example: microsynteny around *FLC*

English | [日本語](example-pipeline.ja.md)

This example draws the microsynteny around *FLC* (AT5G10140) from the MCScanX result for *Arabidopsis thaliana* and *A. lyrata*. Back to the [README](../README.md).

![Microsynteny around FLC](images/FLC_synteny.svg)

## 1. Run MCScanX

The example uses these data distributed by Ensembl.

| Species | Assembly | Annotation |
|---|---|---|
| *A. thaliana* Col-0 | TAIR12 (GCA_978657495.1) | [GenBank, Ensembl 2026_06](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/978/657/495/1/genbank/2026_06/geneset/) |
| *A. lyrata* subsp. *lyrata* | v.1.0 (GCA_000004255.1) | [JGI, Ensembl 2025_06](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/004/255/1/community_jgi/2025_06/geneset/) |

One representative transcript, tagged `Ensembl_canonical` in the GFF3 file, was selected for each gene, and the chromosomes were renamed with a species prefix, such as `At_Chr1` and `Al_Chr1`. The gene IDs of *A. thaliana* were shortened to the form `AT5G10140`, and only genes on the eight chromosomes were used for *A. lyrata*. All proteins of both species were compared with each other using DIAMOND 2.2.9 (E-value of 1e-10 or less, up to five hits per gene), and MCScanX was run with the default settings. See the [MCScanX README](https://github.com/wyp1125/MCScanX) for how to run it.

The strand of each gene was written to a BED file with the same gene IDs as in `Al_At.gff`, because the original GFF3 file of *A. thaliana* has longer IDs, such as `gene-TAIR12_TAIR12_AT5G10140`.

The code below assumes that these four files are in the `mcscanx` folder.

- `Al_At.gff`
- `Al_At.collinearity`
- `Al_At.tandem`
- `Al_At.bed`

## 2. List the collinear regions

```r
library(MCScanX.gggenomes)

syn <- parse_MCScanX("mcscanx/Al_At", genome = "^[^_]+", strand = "mcscanx/Al_At.bed")
found <- find_regions(syn, region = "AT5G10140", flank = 10)
found
```

Three regions are collinear with the region of *FLC* and the 10 genes on each side of it.

```text
                     region genome n_genes n_partners has_focus orientation max_block_pairs  blocks
1   At_Chr5:3149048-3221795     At      NA         NA        NA        <NA>              NA    <NA>
2   Al_Chr6:3974699-4085590     Al      20         20      TRUE        plus            2046     367
3 At_Chr5:29132318-29215771     At      11         11      TRUE       minus              47 607,611
4 Al_Chr8:21742285-21825195     Al      10         10     FALSE       minus              50 464,471
```

In region 2, 20 of the 21 genes have a partner, and the region belongs to a large block of 2,046 pairs. In regions 3 and 4, only about half of the genes have a partner, and the blocks are smaller. Region 2 is therefore the one to choose as the corresponding region in *A. lyrata*.

## 3. Draw the figure

```r
# The gene IDs of A. lyrata v.1.0 are too long to fit in the figure
short_id <- function(id) {
  id <- sub("^fgenesh\\d_kg\\.(\\d+__\\d+)__.*", "kg.\\1", id)
  id <- sub("^fgenesh\\d_(p[gm])\\.C_scaffold_", "\\1.", id)
  sub("^(Al_)?scaffold_", "s.", id)
}
species <- c(At = "Arabidopsis thaliana", Al = "Arabidopsis lyrata")

p <- plot_synteny(found, show = 2, labels = species, shorten = short_id)
ggplot2::ggsave(
  "FLC_synteny.pdf", p,
  device = cairo_pdf, width = 330, height = 143, units = "mm"
)
```

This draws the figure at the top of this page. The red genes are *FLC* and its collinear partner in *A. lyrata* (`scaffold_601028.1`). If Helvetica Neue is not installed, give `plot_synteny()` another font, for example `font = "Arial"`.

### Compare with the duplicated regions

Add regions 3 and 4 to compare all four.

```r
p <- plot_synteny(found, show = c(2, 1, 3, 4), labels = species, shorten = short_id)
ggplot2::ggsave(
  "FLC_synteny_all.pdf", p,
  device = cairo_pdf, width = 330, height = 255, units = "mm"
)
```

![Figure with four tracks, including the duplicated regions](images/FLC_synteny_all.svg)

In region 3, AT5G65050, the partner of *FLC*, is in a tandem array with AT5G65060, AT5G65070 and AT5G65080, so the whole array is red. The red genes in region 4 are partners of genes in this array, not of *FLC* itself, so `has_focus` is `FALSE` for that region. The README explains the symbols under [Reading the figure](../README.md#reading-the-figure).

## References

- *A. thaliana* TAIR12: Reiser L, et al. (2026) Recent major changes to TAIR: updates to the database, website, and Arabidopsis genome. *Genetics*. <https://doi.org/10.1093/genetics/iyaf248>
- *A. lyrata* v.1.0: Hu TT, et al. (2011) The *Arabidopsis lyrata* genome sequence and the basis of rapid genome size change. *Nature Genetics*. <https://doi.org/10.1038/ng.807>
- DIAMOND: Buchfink B, et al. (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. <https://doi.org/10.1038/s41592-021-01101-x>
- MCScanX and gggenomes: see [Citation](../README.md#citation) in the README.
