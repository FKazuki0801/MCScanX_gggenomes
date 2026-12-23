# 実行例: ダウンロードから作図まで

[English](example-pipeline.md) | 日本語

*Arabidopsis thaliana* と *A. lyrata* のデータをダウンロードし、MCScanX を実行して、*FLC*（AT5G10140）の周りのマイクロシンテニーを描くまでの手順です。[README](../README.ja.md) に戻る。

![FLC の周りのマイクロシンテニー](images/FLC_synteny.svg)

| 種 | アセンブリ | アノテーション |
|---|---|---|
| *A. thaliana* Col-0 | TAIR12（GCA_978657495.1） | GenBank、Ensembl 2026_06 |
| *A. lyrata* subsp. *lyrata* | v.1.0（GCA_000004255.1） | JGI、Ensembl 2025_06 |

コードは上から順に、同じフォルダで実行します。2026年12月に macOS 27.2.1、R 4.6.1、DIAMOND 2.2.9、MCScanX の commit `0956cb8` で動作を確認しました。

## 1. ツールの準備

R とこのパッケージのほかに、[DIAMOND](https://github.com/bbuchfink/diamond) と [MCScanX](https://github.com/wyp1125/MCScanX) を使います。DIAMOND は Homebrew（`brew install diamond`）や Bioconda からインストールできます。MCScanX は作業フォルダの中でビルドします。

```sh
mkdir Al_At_example
cd Al_At_example

git clone https://github.com/wyp1125/MCScanX.git
make -C MCScanX
```

JDK がないと `make` は途中で止まりますが、その前に `MCScanX/MCScanX` ができていれば、この手順には足ります。

## 2. ダウンロード

Ensembl の FTP サイトから、タンパク質の配列（`pep.fa.bgz`）と遺伝子の位置（`genes.gff3.gz`）をダウンロードします。ログインは不要です。

```sh
base=https://ftp.ebi.ac.uk/pub/ensemblorganisms

download() {
  mkdir -p "$1"
  for file in pep.fa.bgz genes.gff3.gz md5sum.txt; do
    curl -fsS --retry 10 --retry-delay 5 --retry-all-errors -o "$1/$file" "$2/$file"
  done
  # 途中で切れたファイルを使うと遺伝子が欠けるので、MD5 を確かめる
  (cd "$1" && grep -E ' (pep.fa.bgz|genes.gff3.gz)$' md5sum.txt | md5sum -c -)
}

download lyrata "$base/GCA/000/004/255/1/community_jgi/2025_06/geneset"
download thaliana "$base/GCA/978/657/495/1/genbank/2026_06/geneset"
```

4つのファイルすべてに `OK` と表示されれば成功です。サーバーが一時的に 502 エラーを返すことがあるため、`curl` に再試行を指定しています。それでも失敗したときは、時間をおいて `download` の行を実行し直してください。

## 3. 入力ファイルの作成

ダウンロードしたファイルから、MCScanX と DIAMOND の入力を作ります。次のコードを `prepare.R` という名前で保存してください。

```r
library(dplyr)
library(readr)
library(stringr)

read_species <- function(dir, chromosomes, clean_id = identity) {
  # 説明文に "#" が含まれることがあるので、行頭が "#" の行だけをコメントとして除く
  lines <- read_lines(file.path(dir, "genes.gff3.gz"))
  gff <- read_tsv(
    I(lines[!startsWith(lines, "#")]),
    col_names = c("seqid", "type", "start", "end", "attributes"),
    col_types = "c-cii---c",
    quote = ""
  )

  # isoform を残すと、同じ遺伝子の isoform どうしのヒットが上位を占めるため、1遺伝子1転写産物にする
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
    # 染色体に配置されていない scaffold は短く、collinear block がほとんどできないので除く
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

# 種の接頭辞を付けないと、両種の1番染色体が同じ名前になり、区別できなくなる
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

保存したら実行します。

```sh
Rscript prepare.R
```

使われた遺伝子の数が表示されます。

```text
lyrata: 32667 protein-coding genes, 31478 used
thaliana: 26867 protein-coding genes, 26867 used
```

*A. lyrata* では8本の染色体に配置されていない scaffold の1,189遺伝子を除いています。

`mcscanx` フォルダには、次の2つのファイルができます。

| ファイル | 内容 |
|---|---|
| `Al_At.gff` | 両種の遺伝子の位置。MCScanX とこのパッケージが読み込みます |
| `Al_At.pep.fa` | 両種のタンパク質の配列。1遺伝子に1本です |

染色体名は `Al_Chr1` や `At_Chr1` のように付け直しています。このパッケージは染色体名からゲノム名を取り出し（[README](../README.ja.md#ゲノム名)）、MCScanX は最初の2文字で種を区別します。

## 4. 相同性検索

両種のタンパク質をまとめて、総当たりで比較します。種内の比較も含めると、重複した領域も見つかります。

```sh
diamond makedb --in mcscanx/Al_At.pep.fa --db mcscanx/Al_At
diamond blastp --query mcscanx/Al_At.pep.fa --db mcscanx/Al_At \
  --out mcscanx/Al_At.blast --outfmt 6 \
  --evalue 1e-10 --max-target-seqs 5 --sensitive
```

E-value の上限と、1遺伝子あたり5件というヒット数は、MCScanX の README の例に合わせています。動作を確認した Mac では約40秒かかりました。

MCScanX の README にあるとおり BLASTP を使う場合は、次のコマンドに置き換えます。こちらは少数の配列でだけ動作を確認しました。全遺伝子では DIAMOND より時間がかかり、以降の結果も少し変わることがあります。

```bash
makeblastdb -in mcscanx/Al_At.pep.fa -dbtype prot -out mcscanx/Al_At
blastp -query mcscanx/Al_At.pep.fa -db mcscanx/Al_At \
  -out mcscanx/Al_At.blast -outfmt 6 \
  -evalue 1e-10 -max_target_seqs 5 -num_threads 8
```

## 5. MCScanX の実行

`Al_At.gff` と `Al_At.blast` に共通する接頭辞を指定します。

```sh
MCScanX/MCScanX mcscanx/Al_At
```

`mcscanx` フォルダに `Al_At.collinearity` と `Al_At.tandem` ができます。この例では627個の block が見つかり、58,345遺伝子のうち73.73%が collinear でした。

## 6. 作図

ここからは R で実行します。

```r
library(MCScanX.gggenomes)

syn <- parse_MCScanX("mcscanx/Al_At")
found <- find_regions(syn, region = "AT5G10140", flank = 10)
found
```

*FLC* とその両側10遺伝子の領域に対して、collinear な領域が3つ見つかります。

```text
                     region genome n_genes n_partners has_focus orientation max_block_pairs  blocks
1   At_Chr5:3149048-3221795     At      NA         NA        NA        <NA>              NA    <NA>
2   Al_Chr6:3974699-4085590     Al      20         20      TRUE        plus            2043     375
3 At_Chr5:29132318-29215771     At      11         11      TRUE       minus              48 622,626
4 Al_Chr8:21742285-21825195     Al      10         10     FALSE       minus              51 475,482
```

2番は21遺伝子のうち20遺伝子に相手があり、2,043ペアの大きな block に含まれています。3番と4番は対応する遺伝子が約半数で、block も小さくなっています。そこで、*A. lyrata* の対応する領域として2番を選びます。

```r
# A. lyrata v.1.0 の遺伝子 ID は長く、そのままでは図からはみ出す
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

このページの最初の図ができます。赤い遺伝子が *FLC* と、*A. lyrata* での collinear な相手（`scaffold_601028.1`）です。Helvetica Neue がない環境では、`plot_synteny()` に `font = "Arial"` のように別のフォントを指定してください。

### 重複した領域との比較

3番と4番も加えると、4つの領域を並べて比較できます。

```r
p <- plot_synteny(found, show = c(2, 1, 3, 4), labels = species, shorten = short_id)
ggplot2::ggsave(
  "FLC_synteny_all.pdf", p,
  device = cairo_pdf, width = 330, height = 255, units = "mm"
)
```

![重複した領域も加えた4トラックの図](images/FLC_synteny_all.svg)

3番の領域では、*FLC* の相手である AT5G65050 が、AT5G65060、AT5G65070、AT5G65080 とタンデム重複の並びを作っています。図の記号の意味は README の[図の読み方](../README.ja.md#図の読み方)にあります。

## 別の種で実行するとき

Ensembl の同じ FTP サイトにある種なら、次の箇所を変更します。

| 変更する箇所 | 内容 |
|---|---|
| `download` の行 | フォルダ名と、`geneset` フォルダの URL |
| `read_species()` の `chromosomes` | GFF3 での染色体名と、付け直す名前の対応。種の接頭辞は、最初の2文字が種ごとに異なるようにします |
| `read_species()` の `clean_id` | 遺伝子 ID から余分な文字を除く関数。不要なら省略します |
| `region`、`labels`、`shorten` | 注目する遺伝子、種名、遺伝子 ID を短くする関数 |

GFF3 での染色体名は次のコマンドで確認できます。

```bash
gzip -dc thaliana/genes.gff3.gz | grep '^##sequence-region'
```

Phytozome や NCBI のファイルは、転写産物と遺伝子の対応の書き方が異なるため、`read_species()` を書き換える必要があります。どのデータでも、`Al_At.gff` と同じ4列の表と、1遺伝子1配列の FASTA を用意すれば、4の相同性検索から先は同じ手順で進められます。Phytozome では代表の転写産物だけを含む `*.protein_primaryTranscriptOnly.fa.gz` が配布されています。ダウンロードにはログインが必要です。

## 参考文献

- *A. thaliana* TAIR12: Reiser L, et al. (2026) Recent major changes to TAIR: updates to the database, website, and Arabidopsis genome. *Genetics*. <https://doi.org/10.1093/genetics/iyaf248>
- *A. lyrata* v.1.0: Hu TT, et al. (2011) The *Arabidopsis lyrata* genome sequence and the basis of rapid genome size change. *Nature Genetics*. <https://doi.org/10.1038/ng.807>
- DIAMOND: Buchfink B, et al. (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. <https://doi.org/10.1038/s41592-021-01101-x>
- MCScanX と gggenomes: README の[引用](../README.ja.md#引用)を参照してください。
