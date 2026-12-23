# MCScanX.gggenomes

> [!IMPORTANT]
> **このパッケージは vibe coding で作成しました。** 研究者の指示に基づいて、AI（Claude Code）がコードを書いています。論文で図を使用する前に、ご自身のデータと照らし合わせて確認してください。

[English](README.md) | 日本語

MCScanX.gggenomes は、[MCScanX](https://github.com/wyp1125/MCScanX) の結果からマイクロシンテニーを描画する R パッケージです。遺伝子や領域を指定すると、他のゲノムで collinear な領域を見つけ出し、[gggenomes](https://github.com/thackl/gggenomes) を用いて遺伝子単位で描画します。MCScanX の公式パッケージではありません。

## インストール

[pak](https://pak.r-lib.org/) を使って GitHub からインストールします。必要な依存パッケージも一緒に入ります。

```r
# install.packages("pak")
pak::pak("FKazuki0801/MCScanX_gggenomes")
```

リポジトリ名は `MCScanX_gggenomes` ですが、R のパッケージ名にはアンダースコアを使えないため、パッケージは `MCScanX.gggenomes` という名前で読み込みます。

## 入力

次のファイルを、接頭辞をそろえて1つのフォルダに置きます。接頭辞が `MCScanX` のとき、`parse_MCScanX("MCScanX")` は次のファイルを読み込みます。

| ファイル | 必要か | 内容 |
|---|---|---|
| `MCScanX.gff` | 必須 | MCScanX に渡した遺伝子の位置。染色体、遺伝子、開始、終了の4列をタブで区切ったもので、ヘッダーはありません |
| `MCScanX.collinearity` | 必須 | MCScanX が検出した collinear block |
| `MCScanX.tandem` | タンデム重複に印を付けるときだけ | タンデム重複のペア。`-a` を指定せずに MCScanX を実行すると、MCScanX が書き出します。ファイルがなければ警告が出て、印のない図になります |

ゲノム名は、染色体名から末尾の番号と `_Chr` を除いたものです。`spA_Chr01` は `spA` に、`Sa01` は `Sa` に属します。

## 出力される表

`parse_MCScanX()` は、`find_regions()` に渡すデータを返し、3つの表も書き出します。`out` を指定しない限り、表は入力ファイルと同じ場所に書き出され、同名のファイルを上書きします。

| ファイル | 1行の内容 |
|---|---|
| `MCScanX_genes.tsv.gz` | 遺伝子1つ。染色体上の順位（`order`）が付きます |
| `MCScanX_blocks.tsv.gz` | collinear block 1つ。スコア、E-value、向き、両側の範囲が付きます |
| `MCScanX_links.tsv.gz` | collinear な遺伝子ペア1つ。両方の遺伝子の座標が付きます |

## 使い方

パッケージには小規模な合成データが含まれています。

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

- `focus` には、遺伝子 ID、または `"spA_Chr1:10000-50000"` のような領域を指定します。
- `tracks` には、ゲノムを上から下の順に並べ、それぞれに描画する領域の数を指定します。
- `flank` は、注目する遺伝子や領域の両側に加える遺伝子の数です。その後、両端が collinear な遺伝子になるまで、片側につき最大 `max_gap` 個ぶん範囲が広がります。見つからなければ警告が出ます。
- `reg$candidates` には、見つかったすべての相手領域が、ゲノムごとに上位から順に並びます。
- `labels` には種名を指定します。種名は斜体で表示されます。
- `shorten` には、長い遺伝子 ID を短縮する関数を指定します。例: `shorten = \(id) sub("^rna-", "", id)`

遺伝子名の間隔は、幅 330 mm の図に合わせてあります。高さは、トラックが2本なら 143 mm、3本以上なら 99 + 52 ×（トラック数 − 1）mm にしてください。既定のフォントは Helvetica Neue です。インストールされていない場合は、`font` で別のフォントを指定してください。

すべての引数と戻り値は、[関数リファレンス](docs/reference.ja.md)を参照してください。

## 図の読み方

- 塗りつぶされた遺伝子には、別のトラックに collinear な相手があります。`*` の付いた白い遺伝子には、表示中のトラックに相手がありませんが、他の場所にホモログが存在する場合があります。
- collinear な遺伝子が必ずしもオーソログであるとは限りません。古い全ゲノム重複によるパラログも collinear になるため、`reg$candidates` の上位の領域どうしで、対応する遺伝子の数（`n_genes`）を比べてください。
- "(rev.)" は、注目領域とは逆向きに並び、右から左へ描画された領域を示します。これだけでは逆位であることを示しません。
- 黒い線はタンデム重複の遺伝子名をつなぎ、1本のリボンがその並び全体を覆います。

## 引用

図を使用する際は、MCScanX と gggenomes を引用してください。

- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- gggenomes: R で `citation("gggenomes")` を実行してください。

## ライセンス

MIT
