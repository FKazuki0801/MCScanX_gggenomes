# MCScanX.gggenomes

> [!IMPORTANT]
> **このパッケージは vibe coding で作成しました。** 研究者の指示に基づいて、AI（Claude Code と Gemini）を使ってコードを書いています。論文で図を使用する前に、ご自身のデータと照らし合わせて確認してください。

[English](README.md) | 日本語

MCScanX.gggenomes は、[MCScanX](https://github.com/wyp1125/MCScanX) の結果からマイクロシンテニーを描画する R パッケージです。領域や遺伝子を指定すると、collinear な領域を一覧にします。その中から選んだ領域を、[gggenomes](https://github.com/thackl/gggenomes) を用いて遺伝子単位で描画します。MCScanX の公式パッケージではありません。

![Arabidopsis thaliana と A. lyrata の FLC の周りのマイクロシンテニー](docs/images/FLC_synteny.svg)

*Arabidopsis thaliana* の *FLC*（AT5G10140）の周りの領域と、それに collinear な *A. lyrata* の領域です。この図の作り方は[実行例](docs/example-pipeline.ja.md)で説明しています。

## インストール

R 4.3.0 以上が必要です。[pak](https://pak.r-lib.org/) を使って GitHub からインストールします。必要な依存パッケージも一緒に入ります。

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

### ゲノム名

ゲノム名は、染色体名から末尾の番号と `_Chr` を除いたものです。

| 染色体名 | ゲノム名 |
|---|---|
| `spA_Chr01` | `spA` |
| `Sa01` | `Sa` |
| `Chr1` | `Chr` |
| `scaffold_1` | `scaffold_` |
| `ChrC`、`ChrM` | `ChrC`、`ChrM`（それぞれ別のゲノム） |

2つの種がどちらも `Chr1` という染色体名を使っていると、1つのゲノムとして扱われます。MCScanX を実行する前に、`At_Chr1` のように種ごとの接頭辞を付けてください。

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

# 1. collinear な領域を一覧にする
found <- find_regions(syn, region = "spA_g012", flank = 8)
found

# 2. 描く領域を番号で選び、上から順に並べる
p <- plot_synteny(found, show = c(2, 3), labels = c(spA = "Species a"))
ggplot2::ggsave("synteny.pdf", p, device = cairo_pdf, width = 330, height = 203, units = "mm")
```

`find_regions()` は番号の付いた一覧を作ります。1番は指定した領域で、2番からは全ゲノムで見つかった collinear な領域が上位から順に並びます。領域の数は MCScanX の結果によって変わります。上の例では、`found` は次のように表示されます。

```text
                 region genome n_genes n_partners has_focus orientation max_block_pairs blocks
1 spA_Chr1:24991-114768    spA      NA         NA        NA        <NA>              NA   <NA>
2 spC_Chr1:69053-150820    spC      14         14      TRUE       minus              27      1
3 spB_Chr1:28620-123795    spB      14         14      TRUE        plus              27      0
```

領域を選ぶときは `n_genes` と `has_focus` を見ます。`n_genes` は、1番の領域の遺伝子のうち、その領域に相手がある遺伝子の数です。`has_focus` は、指定した遺伝子か、そのタンデム重複のどれかの相手がその領域にあれば `TRUE` になります。ほかの列は[関数リファレンス](docs/reference.ja.md#find_regions)で説明しています。

- `region` には `"spA_Chr1:10000-50000"` のような領域を指定します。遺伝子 ID を指定すると、その遺伝子の周りの領域とみなします。領域に完全に収まる遺伝子だけを使います。
- `flank` は遺伝子の両側に含める遺伝子の数です。遺伝子 ID を指定したときだけ使います。既定は10です。

`plot_synteny()` は、この一覧から選んだ領域を1つずつトラックとして描画します。

- `show` には描画する領域の番号を、上から下の順に指定します。省略すると、すべての領域を描画します。指定した領域（1番）は、書かなくても必ず一番上に描画します。位置を変えたいときは `show = c(2, 1, 3)` のように1を含めます。重複した領域どうしを比べるときなどは、同じゲノムの領域を複数選べます。
- `find_regions()` に遺伝子 ID を指定した場合は、その遺伝子を強調します。`focus` で別の遺伝子に変えることも、`NULL` にして強調をなくすこともできます。
- `labels` には種名をゲノム名ごとに指定します。種名は斜体で表示されます。例: `c(Chr = "Arabidopsis thaliana")`
- `shorten` には長い遺伝子 ID を短縮する関数を指定します。例: `shorten = \(id) sub("^rna-", "", id)`

遺伝子名の間隔は、幅 330 mm の図に合わせてあります。高さは、トラックが2本なら 143 mm、3本以上なら 99 + 52 ×（トラック数 − 1）mm にしてください。1つのトラックに遺伝子名が収まるのは約68個までです。それより多いと警告が出て、名前が重なることがあります。既定のフォントは Helvetica Neue です。インストールされていない場合は、`font` で別のフォントを指定してください。

すべての引数と戻り値は、[関数リファレンス](docs/reference.ja.md)を参照してください。実際のゲノムデータでの例は[実行例](docs/example-pipeline.ja.md)にあります。

## 図の読み方

- 箱の一つひとつが遺伝子で、長さは実際の縮尺に合わせてあります。MCScanX の入力に情報がないため、転写の向きは示していません。
- 塗りつぶされた遺伝子には、別のトラックに collinear な相手があります。`*` の付いた白い遺伝子には、表示中のトラックに相手がありませんが、他の場所にホモログが存在する場合があります。
- collinear な遺伝子が必ずしもオーソログであるとは限りません。古い全ゲノム重複によるパラログも collinear になるため、`find_regions()` の一覧にある領域どうしで、対応する遺伝子の数（`n_genes`）を比べてください。
- "(rev.)" は注目遺伝子のある領域（強調する遺伝子がないときは一番上の領域）とは逆向きに並び、右から左へ描画された領域を示します。これだけでは逆位であることを示しません。
- 黒い線はタンデム重複の遺伝子名をつなぎ、1本のリボンがその並び全体を覆います。ある遺伝子が複数のタンデム重複と対応するとき、MCScanX は代表のペアを1つしか残しません。そのため、注目遺伝子とその相手はそれぞれの並びにあるすべてのコピーと一緒に強調します。

## 引用

図を使用する際は、MCScanX と gggenomes を引用してください。

- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- gggenomes: R で `citation("gggenomes")` を実行してください。

## 変更履歴

バージョンごとの変更点は [NEWS.md](NEWS.md)（英語）にあります。0.1.0 用に書いたスクリプトは、それ以降のバージョンでは書き換えが必要です。

## 連絡先

Kazuki Fukushima。不具合の報告や質問は [GitHub Issues](https://github.com/FKazuki0801/MCScanX_gggenomes/issues) にお寄せください。

## ライセンス

MIT
