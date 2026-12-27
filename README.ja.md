# MCScanX.gggenomes

> [!IMPORTANT]
> **このパッケージは vibe coding で作成しました。** 研究者の指示に基づいて、AI（Claude Code と Gemini）を使ってコードを書いています。論文で図を使用する前に、ご自身のデータと照らし合わせて確認してください。

[English](README.md) | 日本語

MCScanX.gggenomes は、[MCScanX](https://github.com/wyp1125/MCScanX) の結果からマイクロシンテニーを描画する R パッケージです。領域や遺伝子を指定すると、collinear な領域を一覧にします。その中から選んだ領域を、[gggenomes](https://github.com/thackl/gggenomes) を用いて遺伝子単位で描画します。MCScanX の公式パッケージではありません。

既定の配色には、色覚特性のある読者にも見分けやすいように設計された [Paul Tol の配色](https://sronpersonalpages.nl/~pault/)を使っています。色を変えたり、図に要素を足したりするときも、この配色から選ぶことをお勧めします。

![Arabidopsis thaliana と A. lyrata の FLC の周りのマイクロシンテニー](docs/images/FLC_synteny.svg)

*Arabidopsis thaliana* の *FLC*（AT5G10140）の周りの領域と、それに collinear な *A. lyrata* の領域です。この図の作り方は[実行例](docs/example-pipeline.ja.md)で説明しています。

## インストール

R 4.3.0 以上が必要です。[pak](https://pak.r-lib.org/) を使って GitHub からインストールします。必要な依存パッケージも一緒に入ります。そのうち [polars](https://pola-rs.github.io/r-polars/) は CRAN にないので、先に R-multiverse のリポジトリを追加します。

```r
# install.packages("pak")
pak::repo_add(multiverse = "https://community.r-multiverse.org")
pak::pak("FKazuki0801/MCScanX_gggenomes")
```

リポジトリ名は `MCScanX_gggenomes` ですが、R のパッケージ名にはアンダースコアを使えないため、パッケージは `MCScanX.gggenomes` という名前で読み込みます。

### バージョンの固定

上のコマンドでは、このパッケージの最新バージョンが入ります。特定のバージョンをインストールするには、`pak::pak("FKazuki0801/MCScanX_gggenomes@v0.10.0")` のようにタグを付けます。この場合も、依存パッケージには開発に使用したものより新しいバージョンが入ることがあります。

論文などのために依存パッケージのバージョンも固定するには、バージョンを記録した `renv.lock` を使用します。ターミナルで、タグを指定してリポジトリを clone します。

```sh
git clone --branch v0.10.0 https://github.com/FKazuki0801/MCScanX_gggenomes.git
```

次に、`MCScanX_gggenomes` フォルダで R を起動し、次のコードを実行します。

```r
renv::restore()
renv::install(".")
```

[renv](https://rstudio.github.io/renv/) はこのフォルダで R を起動すると自動でインストールされます。固定したバージョンが使われるのはこのフォルダで起動した R だけなので、解析もこのフォルダで実行してください。R 自体もできれば `renv.lock` に記録されたバージョンを使用してください。上の R-multiverse のリポジトリには polars の最新バージョンしかありません。polars が更新されると、記録されたバージョンをソースからビルドしなければならない場合があります。ビルドには Rust が必要です。

## 入力

次のファイルを、接頭辞をそろえて1つのフォルダに置きます。接頭辞が `MCScanX` のとき、`parse_MCScanX("MCScanX")` は次のファイルを読み込みます。

| ファイル | 必要か | 内容 |
|---|---|---|
| `MCScanX.gff` | 必須 | MCScanX に渡した遺伝子の位置。染色体、遺伝子、開始、終了の4列をタブで区切ったもので、ヘッダーはありません |
| `MCScanX.collinearity` | 必須 | MCScanX が検出した collinear block |
| `MCScanX.tandem` | タンデム重複に印を付けるときだけ | タンデム重複のペア。`-a` を指定せずに MCScanX を実行すると、MCScanX が書き出します。ファイルがなければ警告が出て、印のない図になります |

### ゲノム名

既定では、`parse_MCScanX()` は染色体名をそのまま `genome` として使います。染色体を種ごとにまとめたい場合は、`genome` に染色体名からゲノム名を抜き出す正規表現を指定します。一致しない染色体は、そのままの名前を残します。

| 染色体名 | `genome` 引数 | 抽出される `genome` |
|---|---|---|
| `spA_Chr01` | `NULL`（既定） | `spA_Chr01` |
| `spA_Chr01` | `"^[^_]+"` | `spA` |
| `Sa01` | `"^[A-Za-z]+"` | `Sa` |
| `At_Chr1`、`ChrC` | `"^[^_]+"` | `At`、`ChrC` |

2つの種がどちらも `Chr1` という染色体名を使っている場合は、MCScanX を実行する前に `At_Chr1` のように種ごとの接頭辞を付けてください。

### 転写の向き

MCScanX の入力には遺伝子の転写の向き（strand）が含まれていません。遺伝子を矢印で描画するには、各ゲノムの GFF3 ファイルか、6列以上の BED ファイルを `strand` に指定してください。gzip で圧縮したファイルも使えます。

```r
syn <- parse_MCScanX("MCScanX", strand = c("At.gff3.gz", "Al.gff3.gz"))
```

遺伝子 ID は `MCScanX.gff` のものと一致している必要があります。GFF3 ファイルでは `ID`、`Name`、`gene_id`、`transcript_id`、`protein_id`、`locus_tag`、`gene` から遺伝子 ID を探し、`gene:` のような接頭辞は無視します。MCScanX 用に遺伝子 ID を変えた場合は、元の GFF3 ファイルとは一致しません。変更後の ID で BED ファイルを作り、それを指定してください。向きが見つからない遺伝子や、両方の鎖にある遺伝子があると警告が出て、その遺伝子は箱で描画されます。

## 出力される表

`parse_MCScanX()` は、`find_regions()` に渡すデータを返し、3つの表も書き出します。`out` を指定しない限り、表は入力ファイルと同じ場所に書き出され、同名のファイルを上書きします。

| ファイル | 1行の内容 |
|---|---|
| `MCScanX_genes.tsv.gz` | 遺伝子1つ。染色体上の順位（`order`）と、`strand` を指定した場合は転写の向きが付きます |
| `MCScanX_blocks.tsv.gz` | collinear block 1つ。スコア、E-value、向き、両側の範囲が付きます |
| `MCScanX_links.tsv.gz` | collinear な遺伝子ペア1つ。両方の遺伝子の座標が付きます |

## 使い方

パッケージには小規模な合成データが含まれています。

```r
library(MCScanX.gggenomes)

dir <- system.file("extdata", package = "MCScanX.gggenomes")
syn <- parse_MCScanX(
  file.path(dir, "example"),
  out = "example",
  genome = "^[^_]+",
  strand = file.path(dir, "example.bed")
)

# 1. collinear な領域を一覧にする
found <- find_regions(syn, region = "spA_g012", flank = 8)
found

# 2. 描く領域を番号で選び、上から順に並べる
p <- plot_synteny(found, show = c(2, 3), labels = c(spA = "Species a"))
save_synteny(p, "synteny.pdf")

# 3. 図に出ている遺伝子ペアを一覧にする
pairs <- gene_pairs(found, show = c(2, 3))
readr::write_tsv(pairs, "synteny_pairs.tsv")

# 4. 図に出ているすべての遺伝子を、アノテーションと一緒に一覧にする
eggnog <- file.path(dir, "example.emapper.annotations")
genes <- region_genes(found, show = c(2, 3), eggnog = eggnog)
readr::write_tsv(genes, "synteny_genes.tsv")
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
- `max_gap` は、1つの領域にまとめる block どうしの間隔の上限（遺伝子の数）です。既定は25です。1本のトラックとして描画したい領域が、一覧で分かれているときに大きくします。

`plot_synteny()` は、この一覧から選んだ領域を1つずつトラックとして描画します。

- `show` には描画する領域の番号を、上から下の順に指定します。省略すると、すべての領域を描画します。指定した領域（1番）は、書かなくても必ず一番上に描画します。位置を変えたいときは `show = c(2, 1, 3)` のように1を含めます。重複した領域どうしを比べるときなどは、同じゲノムの領域を複数選べます。
- `find_regions()` に遺伝子 ID を指定した場合は、その遺伝子を強調します。`focus` で別の遺伝子に変えることも、`NULL` にして強調をなくすこともできます。
- `labels` には種名をゲノム名ごとに指定します。種名は斜体で表示されます。例: `c(Chr = "Arabidopsis thaliana")`
- `shorten` には長い遺伝子 ID を短縮する関数を指定します。例: `shorten = \(id) sub("^rna-", "", id)`

`gene_pairs()` は、同じ領域の間にある collinear な遺伝子ペアを、位置、strand、MCScanX の block と一緒に一覧にします。論文の補足表などに使えます。

`region_genes()` は、同じ領域にあるすべての遺伝子を一覧にします。collinear な相手のない遺伝子も含みます。`eggnog` に [eggNOG-mapper](https://github.com/eggnogdb/eggnog-mapper) の `.emapper.annotations` ファイルを指定すると、`Preferred_name`、`GOs`、`PFAMs` などの列が一覧に加わります。タンパク質の ID は MCScanX の入力にある遺伝子 ID と同じにしてください。

独自のアノテーションを加えるには、遺伝子 ID を `gene` という列に入れたデータフレームを `annotation` に指定します。1つの遺伝子は1行にまとめてください。例: `annotation = readr::read_tsv("my_annotation.tsv")`。`eggnog` と `annotation` は同時に指定できます。

`save_synteny()` は、図を幅 330 mm、トラック数に合った高さで保存します。遺伝子名の間隔はこの大きさに合わせてあります。`ggplot2::ggsave()` を使う場合は、幅を同じにし、高さをトラックが2本なら 143 mm、3本以上なら 99 + 52 ×（トラック数 − 1）mm にしてください。1つのトラックに遺伝子名が収まるのは約68個までです。それより多いと警告が出て、名前が重なることがあります。既定のフォントは Helvetica Neue です。インストールされていない場合は、`font` で別のフォントを指定してください。

すべての引数と戻り値は、[関数リファレンス](docs/reference.ja.md)を参照してください。実際のゲノムデータでの例は[実行例](docs/example-pipeline.ja.md)にあります。

## gggenomes で要素を足す

`plot_synteny()` が返すのは `gggenomes`（兼 `ggplot2`）オブジェクトなので、[gggenomes](https://thackl.github.io/gggenomes/) や `ggplot2` の関数をそのまま足して図を拡張できます。たとえば、転移因子（TE）、保存モチーフ、ドメイン、追加の BLAST リンク、シグナル／カバレッジトラックなどをゲノム座標（bp）のまま重ね描きできます。

![gggenomes で追加要素とシグナル波形を重ねた FLC のマイクロシンテニー](docs/images/FLC_synteny_extended.svg)

*FLC* の図に、青いバー（TE：`add_feats()` + `geom_feat()`）とオレンジのシグナル波形（`geom_wiggle()`）を重ねた説明用の例です（TE とシグナルは機能紹介のための模擬データ）。

各トラックの `seq_id` は上から順に `"1"`、`"2"`、… です。トラック番号と染色体・座標範囲の対応は `gggenomes::pull_seqs(p)` で確認できます。

```r
# ゲノム座標（bp）で追加要素（例: 転移因子）やシグナル波形を重ねる
te <- tibble::tibble(
  seq_id = c("1", "2"),
  start  = c(3167000L, 4057000L),
  end    = c(3170500L, 4060500L),
  name   = c("TE", "TE")
)

# 模擬シグナル。500 bp ごとの値で、FLC の位置が最大になる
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

このほか、`gggenomes::add_links()` と `geom_link()` で別のリンクを足したり、`ggplot2::labs()` や `ggplot2::theme()` でタイトル・凡例の位置・背景色などを上書きしたりできます。

```r
p +
  ggplot2::labs(title = "Microsynteny around FLC") +
  ggplot2::theme(
    legend.position = "top",
    plot.title = ggplot2::element_text(face = "bold", size = 13),
    plot.background = ggplot2::element_rect(fill = "#F8F8F8", colour = NA)
  )
```

なお、`theme_minimal()` や `theme_bw()` のような完全なテーマを後から足すとスケールバーの設定が消えるため、見た目の調整には `ggplot2::theme()` を使ってください（完全なテーマに差し替える場合は、その後に `gggenomes::axis_scalebar()` を足し直します）。

## 図の読み方

- 遺伝子の長さは実際の縮尺に合わせてあります。矢印は転写の向きを示し、箱は向きが分からない遺伝子です。`parse_MCScanX()` に [`strand`](#転写の向き) を指定しなかった場合は、すべての遺伝子が箱になります。
- 塗りつぶされた遺伝子には、別のトラックに collinear な相手があります。`*` の付いた白い遺伝子には、表示中のトラックに相手がありませんが、他の場所にホモログが存在する場合があります。
- collinear な遺伝子が必ずしもオーソログであるとは限りません。古い全ゲノム重複によるパラログも collinear になるため、`find_regions()` の一覧にある領域どうしで、対応する遺伝子の数（`n_genes`）を比べてください。
- "(rev.)" は注目遺伝子のある領域（強調する遺伝子がないときは一番上の領域）とは逆向きに並び、右から左へ描画された領域を示します。これだけでは逆位であることを示しません。この領域では矢印の向きも反転しているので、他のトラックの矢印とそのまま比べられます。
- 黒い線はタンデム重複の遺伝子名をつなぎ、1本のリボンがその並び全体を覆います。ある遺伝子が複数のタンデム重複と対応するとき、MCScanX は代表のペアを1つしか残しません。そのため、注目遺伝子とその相手はそれぞれの並びにあるすべてのコピーと一緒に強調します。

## 引用

図を使用する際は、このパッケージと MCScanX、gggenomes を引用してください。R で `citation("MCScanX.gggenomes")` を実行すると、インストールされている版の番号を含む3件の書誌情報が BibTeX 付きで表示されます。

- Fukushima K (2026) MCScanX.gggenomes: Draw Microsynteny from 'MCScanX' Results with 'gggenomes'. R package. <https://github.com/FKazuki0801/MCScanX_gggenomes>
- Wang Y, et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. <https://pubmed.ncbi.nlm.nih.gov/22217600/>
- Hackl T, et al. (2024) gggenomes: effective and versatile visualizations for comparative genomics. *arXiv*. <https://doi.org/10.48550/arXiv.2411.13556>

## 変更履歴

バージョンごとの変更点は [NEWS.md](NEWS.md)（英語）にあります。0.1.0 用に書いたスクリプトは、それ以降のバージョンでは書き換えが必要です。

## 連絡先

Kazuki Fukushima。不具合の報告や質問は [GitHub Issues](https://github.com/FKazuki0801/MCScanX_gggenomes/issues) にお寄せください。

## ライセンス

MIT
