# Example: from download to figure

English | [日本語](example-pipeline.ja.md)

These steps download data for *Arabidopsis thaliana* and *A. lyrata*, run MCScanX, and draw the microsynteny around *FLC* (AT5G10140). Back to the [README](../README.md).

![Microsynteny around FLC](images/FLC_synteny.svg)

| Species | Assembly | Annotation |
|---|---|---|
| *A. thaliana* Col-0 | TAIR12 (GCA_978657495.1) | GenBank, Ensembl 2026_06 |
| *A. lyrata* subsp. *lyrata* | v.1.0 (GCA_000004255.1) | JGI, Ensembl 2025_06 |

Run the code from top to bottom in the same folder. It was tested in December 2026 with macOS 27.2.1, R 4.6.1, DIAMOND 2.2.9, and commit `0956cb8` of MCScanX.

## 1. Install the tools

You need [DIAMOND](https://github.com/bbuchfink/diamond) and [MCScanX](https://github.com/wyp1125/MCScanX) in addition to R and this package. DIAMOND can be installed with Homebrew (`brew install diamond`) or from Bioconda. MCScanX is built in the working folder.

```sh
mkdir Al_At_example
cd Al_At_example

git clone https://github.com/wyp1125/MCScanX.git
make -C MCScanX
```

Without a JDK, `make` stops partway. That is enough for these steps as long as `MCScanX/MCScanX` was built before it stopped.

## 2. Download

Download the protein sequences (`pep.fa.bgz`) and gene positions (`genes.gff3.gz`) from the Ensembl FTP site. No login is required.

```sh
base=https://ftp.ebi.ac.uk/pub/ensemblorganisms

download() {
  mkdir -p "$1"
  for file in pep.fa.bgz genes.gff3.gz md5sum.txt; do
    curl -fsS --retry 10 --retry-delay 5 --retry-all-errors -o "$1/$file" "$2/$file"
  done
  # Genes would be missing if a file were cut off, so check the MD5 sums
  (cd "$1" && grep -E ' (pep.fa.bgz|genes.gff3.gz)$' md5sum.txt | md5sum -c -)
}

download lyrata "$base/GCA/000/004/255/1/community_jgi/2025_06/geneset"
download thaliana "$base/GCA/978/657/495/1/genbank/2026_06/geneset"
```

The download worked if all four files show `OK`. The server sometimes returns a temporary 502 error, so `curl` is set to retry. If it still fails, wait a while and run the `download` line again.

## 3. Prepare the input

Make the input files for MCScanX and DIAMOND from the downloaded files. Save the following code as `prepare.R`.

```r
library(dplyr)
library(readr)
library(stringr)

read_species <- function(dir, chromosomes, clean_id = identity) {
  # Descriptions can contain "#", so drop only the lines that start with it
  lines <- read_lines(file.path(dir, "genes.gff3.gz"))
  gff <- read_tsv(
    I(lines[!startsWith(lines, "#")]),
    col_names = c("seqid", "type", "start", "end", "attributes"),
    col_types = "c-cii---c",
    quote = ""
  )

  # Keep one transcript per gene; otherwise isoforms of the same gene take up the top hits
  canonical <- gff |>
    filter(type == "mRNA", str_detect(attributes, "tag=[^;]*Ensembl_canonical")) |>
    transmute(
      transcript = str_match(attributes, "transcript_id=([^;]+)")[, 2],
      gene = str_match(attributes, "Parent=gene:([^;]+)")[, 2]
    )
  genes <- gff |>
    filter(type == "gene", str_detect(attributes, "biotype=protein_coding")) |>
    mutate(gene = str_match(attributes, "ID=gene:([^;]+)")[, 2]) |>
    inner_join(canonical, by = "gene", relationship = "one-to-one")

  fasta <- read_lines(file.path(dir, "pep.fa.bgz"))
  is_header <- startsWith(fasta, ">")
  proteins <- tibble(
    transcript = str_match(fasta[is_header], " transcript:(\\S+)")[, 2],
    sequence = as.vector(tapply(
      fasta[!is_header], cumsum(is_header)[!is_header], str_flatten
    ))
  )

  result <- genes |>
    # Drop unplaced scaffolds: they are short and rarely form collinear blocks
    filter(seqid %in% names(chromosomes)) |>
    inner_join(proteins, by = "transcript", relationship = "one-to-one") |>
    transmute(chr = unname(chromosomes[seqid]), gene = clean_id(gene), start, end, sequence)

  stopifnot(
    "no gene left: check the chromosome names" = nrow(result) > 0,
    "missing values" = !anyNA(result),
    "duplicate gene IDs" = !anyDuplicated(result$gene)
  )
  message(dir, ": ", nrow(genes), " protein-coding genes, ", nrow(result), " used")
  result
}

# Without a species prefix, chromosome 1 of both species would have the same name
lyrata <- read_species("lyrata", setNames(str_c("Al_Chr", 1:8), 1:8))
thaliana <- read_species(
  "thaliana",
  c(
    OZ408683.1 = "At_Chr1", OZ408684.1 = "At_Chr2", OZ408685.1 = "At_Chr3",
    OZ408686.1 = "At_Chr4", OZ408687.1 = "At_Chr5"
  ),
  clean_id = \(id) str_remove(id, "^gene-TAIR12_TAIR12_")
)
genes <- bind_rows(lyrata, thaliana)
stopifnot("gene IDs shared by the species" = !anyDuplicated(genes$gene))

dir.create("mcscanx", showWarnings = FALSE)
genes |>
  select(chr, gene, start, end) |>
  write_tsv("mcscanx/Al_At.gff", col_names = FALSE)
write_lines(str_c(">", genes$gene, "\n", genes$sequence), "mcscanx/Al_At.pep.fa")
```

Then run it.

```sh
Rscript prepare.R
```

It prints the number of genes used.

```text
lyrata: 32667 protein-coding genes, 31478 used
thaliana: 26867 protein-coding genes, 26867 used
```

For *A. lyrata*, 1,189 genes are left out because they are on scaffolds not placed on the eight chromosomes.

The `mcscanx` folder now contains two files.

| File | Contents |
|---|---|
| `Al_At.gff` | Gene positions of both species, read by MCScanX and by this package |
| `Al_At.pep.fa` | Protein sequences of both species, one per gene |

The chromosomes are renamed to `Al_Chr1`, `At_Chr1` and so on. This package takes the genome name from the chromosome name (see the [README](../README.md#genome-names)), and MCScanX tells species apart by the first two characters.

## 4. Search for homologs

Compare all proteins of both species with each other. Including the comparisons within each species makes it possible to find duplicated regions, too.

```sh
diamond makedb --in mcscanx/Al_At.pep.fa --db mcscanx/Al_At
diamond blastp --query mcscanx/Al_At.pep.fa --db mcscanx/Al_At \
  --out mcscanx/Al_At.blast --outfmt 6 \
  --evalue 1e-10 --max-target-seqs 5 --sensitive
```

The E-value cutoff and the limit of five hits per gene follow the example in the MCScanX README. The search took about 40 seconds on the Mac used for testing.

To use BLASTP, as in the MCScanX README, run the following commands instead. They were tested only on a small number of sequences. With all genes, BLASTP takes longer than DIAMOND, and the results of the later steps may differ slightly.

```bash
makeblastdb -in mcscanx/Al_At.pep.fa -dbtype prot -out mcscanx/Al_At
blastp -query mcscanx/Al_At.pep.fa -db mcscanx/Al_At \
  -out mcscanx/Al_At.blast -outfmt 6 \
  -evalue 1e-10 -max_target_seqs 5 -num_threads 8
```

## 5. Run MCScanX

Give the prefix shared by `Al_At.gff` and `Al_At.blast`.

```sh
MCScanX/MCScanX mcscanx/Al_At
```

This writes `Al_At.collinearity` and `Al_At.tandem` to the `mcscanx` folder. In this example, MCScanX found 627 blocks, and 73.73% of the 58,345 genes were collinear.

## 6. Draw the figure

Run the rest in R.

```r
library(MCScanX.gggenomes)

syn <- parse_MCScanX("mcscanx/Al_At")
found <- find_regions(syn, region = "AT5G10140", flank = 10)
found
```

Three regions are collinear with the region of *FLC* and the 10 genes on each side of it.

```text
                     region genome n_genes n_partners has_focus orientation max_block_pairs  blocks
1   At_Chr5:3149048-3221795     At      NA         NA        NA        <NA>              NA    <NA>
2   Al_Chr6:3974699-4085590     Al      20         20      TRUE        plus            2043     375
3 At_Chr5:29132318-29215771     At      11         11      TRUE       minus              48 622,626
4 Al_Chr8:21742285-21825195     Al      10         10     FALSE       minus              51 475,482
```

In region 2, 20 of the 21 genes have a partner, and the region belongs to a large block of 2,043 pairs. In regions 3 and 4, only about half of the genes have a partner, and the blocks are smaller. Region 2 is therefore the one to choose as the corresponding region in *A. lyrata*.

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

In region 3, AT5G65050, the partner of *FLC*, is in a tandem array with AT5G65060, AT5G65070 and AT5G65080. The README explains the symbols under [Reading the figure](../README.md#reading-the-figure).

## Use other species

For species on the same Ensembl FTP site, change these parts.

| Part | What to give |
|---|---|
| `download` lines | Folder name, and the URL of the `geneset` folder |
| `chromosomes` in `read_species()` | The chromosome names in the GFF3 file and the new name for each. The first two characters of the prefix must differ between species |
| `clean_id` in `read_species()` | A function that removes extra characters from the gene IDs. Leave it out if you do not need it |
| `region`, `labels`, `shorten` | The gene of interest, the species names, and a function that shortens the gene IDs |

This command shows the chromosome names in the GFF3 file.

```bash
gzip -dc thaliana/genes.gff3.gz | grep '^##sequence-region'
```

Files from Phytozome and NCBI link transcripts to genes in a different way, so `read_species()` has to be rewritten for them. With any data, once you have a table with the same four columns as `Al_At.gff` and a FASTA file with one sequence per gene, the steps from the homology search (step 4) onwards are the same. Phytozome provides `*.protein_primaryTranscriptOnly.fa.gz`, which contains only the primary transcripts. You need to log in to download it.

## References

- *A. thaliana* TAIR12: Reiser L, et al. (2026) Recent major changes to TAIR: updates to the database, website, and Arabidopsis genome. *Genetics*. <https://doi.org/10.1093/genetics/iyaf248>
- *A. lyrata* v.1.0: Hu TT, et al. (2011) The *Arabidopsis lyrata* genome sequence and the basis of rapid genome size change. *Nature Genetics*. <https://doi.org/10.1038/ng.807>
- DIAMOND: Buchfink B, et al. (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. <https://doi.org/10.1038/s41592-021-01101-x>
- MCScanX and gggenomes: see [Citation](../README.md#citation) in the README.
