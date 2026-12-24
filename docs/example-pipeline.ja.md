# 実行例: *FLC* の周りのマイクロシンテニー

[English](example-pipeline.md) | 日本語

*Arabidopsis thaliana* と *A. lyrata* の MCScanX の結果から、*FLC*（AT5G10140）の周りのマイクロシンテニーを描く例です。[README](../README.ja.md) に戻る。

![FLC の周りのマイクロシンテニー](images/FLC_synteny.svg)

## 1. MCScanX の実行

Ensembl で配布されている次のデータを使いました。

| 種 | アセンブリ | アノテーション |
|---|---|---|
| *A. thaliana* Col-0 | TAIR12（GCA_978657495.1） | [GenBank、Ensembl 2026_06](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/978/657/495/1/genbank/2026_06/geneset/) |
| *A. lyrata* subsp. *lyrata* | v.1.0（GCA_000004255.1） | [JGI、Ensembl 2025_06](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/004/255/1/community_jgi/2025_06/geneset/) |

1遺伝子につき代表の転写産物（GFF3 で `Ensembl_canonical` のタグが付いたもの）を1つ選び、染色体名を `At_Chr1` や `Al_Chr1` のように種の接頭辞付きに変えました。*A. thaliana* の遺伝子 ID は `AT5G10140` の形に短くし、*A. lyrata* は8本の染色体にある遺伝子だけを使いました。両種のタンパク質を DIAMOND 2.2.9 で総当たりに比較し（E-value 1e-10 以下、1遺伝子あたり5件まで）、MCScanX を既定の設定で実行しました。実行方法は [MCScanX の README](https://github.com/wyp1125/MCScanX) を参照してください。

各遺伝子の転写の向きは、`Al_At.gff` と同じ遺伝子 ID で BED ファイルに書き出しました。*A. thaliana* の元の GFF3 ファイルでは、ID が `gene-TAIR12_TAIR12_AT5G10140` のように長く、短くした ID と一致しないためです。

以下では、`mcscanx` フォルダに次の4つのファイルがあるものとします。

- `Al_At.gff`
- `Al_At.collinearity`
- `Al_At.tandem`
- `Al_At.bed`

## 2. collinear な領域の一覧

```r
library(MCScanX.gggenomes)

syn <- parse_MCScanX("mcscanx/Al_At", genome = "^[^_]+", strand = "mcscanx/Al_At.bed")
found <- find_regions(syn, region = "AT5G10140", flank = 10)
found
```

*FLC* とその両側10遺伝子の領域に対して、collinear な領域が3つ見つかります。

```text
                     region genome n_genes n_partners has_focus orientation max_block_pairs  blocks
1   At_Chr5:3149048-3221795     At      NA         NA        NA        <NA>              NA    <NA>
2   Al_Chr6:3974699-4085590     Al      20         20      TRUE        plus            2046     367
3 At_Chr5:29132318-29215771     At      11         11      TRUE       minus              47 607,611
4 Al_Chr8:21742285-21825195     Al      10         10     FALSE       minus              50 464,471
```

2番は21遺伝子のうち20遺伝子に相手があり、2,046ペアの大きな block に含まれています。3番と4番は対応する遺伝子が約半数で、block も小さくなっています。そこで、*A. lyrata* の対応する領域として2番を選びます。

## 3. 作図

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

3番の領域では、*FLC* の相手である AT5G65050 が、AT5G65060、AT5G65070、AT5G65080 とタンデム重複の並びを作っているため、並び全体が赤くなります。4番の領域の赤い遺伝子は *FLC* ではなくこの並びにある遺伝子の相手です。そのため、この領域の `has_focus` は `FALSE` です。図の記号の意味は README の[図の読み方](../README.ja.md#図の読み方)にあります。

## 参考文献

- *A. thaliana* TAIR12: Reiser L, et al. (2026) Recent major changes to TAIR: updates to the database, website, and Arabidopsis genome. *Genetics*. <https://doi.org/10.1093/genetics/iyaf248>
- *A. lyrata* v.1.0: Hu TT, et al. (2011) The *Arabidopsis lyrata* genome sequence and the basis of rapid genome size change. *Nature Genetics*. <https://doi.org/10.1038/ng.807>
- DIAMOND: Buchfink B, et al. (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. <https://doi.org/10.1038/s41592-021-01101-x>
- MCScanX と gggenomes: README の[引用](../README.ja.md#引用)を参照してください。
