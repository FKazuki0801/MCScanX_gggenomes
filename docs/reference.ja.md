# 関数リファレンス

[English](reference.md) | 日本語

3つの関数を `parse_MCScanX()`、`find_regions()`、`plot_synteny()` の順に使用します。[README](../README.ja.md) に戻る。

## parse_MCScanX()

MCScanX のファイルを読み込み、3つの表を書き出し、`find_regions()` に渡すデータを返します。

```r
parse_MCScanX(prefix, out = prefix, genome = NULL, strand = NULL)
```

| 引数 | 意味 |
|---|---|
| `prefix` | MCScanX のファイルのパスと接頭辞。例: `"MCScanX"` |
| `out` | 書き出す表のパスと接頭辞。既定では入力ファイルと同じ場所に書き出されます。同名のファイルは上書きされます。`NULL` にすると、表を書き出しません |
| `genome` | 染色体名からゲノム名を抜き出す正規表現。例: `"^[^_]+"`。`NULL`（既定）では染色体名をそのまま使います。一致しない染色体は、そのままの名前を残します |
| `strand` | 遺伝子の転写の向きを読み取る GFF3 ファイルか、6列以上の BED ファイルのパス（省略可）。例: `c("At.gff3.gz", "Al.gff3.gz")`。遺伝子 ID の照合方法は [README](../README.ja.md#転写の向き) で説明しています |

ファイルが不完全な場合や、`.gff` にない遺伝子が `.collinearity` に含まれている場合は、処理が停止します。`strand` に指定したファイルに遺伝子が1つも見つからない場合も停止します。

### 戻り値

2つの表からなるリストです。

`genes` は、遺伝子ごとに1行の表です。

| 列 | 意味 |
|---|---|
| `genome` | ゲノム名。既定では染色体名そのもの、`genome` を指定した場合は一致した部分 |
| `chr` | 染色体 |
| `order` | 染色体上での遺伝子の順位 |
| `gene` | 遺伝子 ID |
| `start`、`end` | 位置（bp） |
| `strand` | 転写の向き。`+` または `-`。分からない場合は `NA` |
| `array` | その遺伝子が属するタンデム重複の並びの番号。隣にタンデム重複の相手がない場合は `NA` |

`links` は、collinear なペアごとに2行（各方向に1行）の表です。どの遺伝子の相手も `gene1` の列から検索できます。数百万行になることがあるため、polars のデータフレームのまま返します。R の表にするには `tibble::as_tibble(syn$links)` を使います。

polars のデータフレームは `saveRDS()` では保存できません。`parse_MCScanX()` の結果や、それを含む `find_regions()` の結果を保存するときは、先に `links` を変換します。`find_regions()` にはどちらの形でも渡せます。

```r
syn$links <- tibble::as_tibble(syn$links)
saveRDS(syn, "syn.rds")
```

| 列 | 意味 |
|---|---|
| `block` | MCScanX の block の番号。複数の block に現れるペアは、最大の block のものを1回だけ残します |
| `block_pairs` | その block に含まれるペアの数 |
| `orientation` | block が両方の領域で同じ向きに並ぶ場合は `plus`、逆向きの場合は `minus` |
| `gene1`、`gene2` | ペアの2つの遺伝子 |

### 書き出されるファイル

`<out>_genes.tsv.gz` には、`genes` の列のうち `array` を除いたものが入ります。

`<out>_blocks.tsv.gz` は、block ごとに1行の表です。

| 列 | 意味 |
|---|---|
| `block` | block の番号 |
| `score`、`e_value` | block のスコアと E-value。MCScanX が書き出した値のままです |
| `n_pairs` | 遺伝子ペアの数 |
| `orientation` | `plus` または `minus` |
| `genome1`、`chr1`、`start1`、`end1` | 1つ目の側での block の範囲 |
| `genome2`、`chr2`、`start2`、`end2` | 2つ目の側での block の範囲 |

`<out>_links.tsv.gz` は、block 内のペアごとに1行の表です。`block`、`orientation`、両側それぞれの遺伝子の6列（`genome1` から `end1` までと、`genome2` から `end2` まで）、ペアの E-value（`e_value`）が入ります。

## find_regions()

指定した領域と collinear な領域を、全ゲノムから探し、番号の付いた一覧にします。`plot_synteny()` はこの一覧から描画します。

```r
find_regions(syn, region, flank = 10, max_gap = 25)
```

| 引数 | 意味 |
|---|---|
| `syn` | `parse_MCScanX()` の結果 |
| `region` | `"spA_Chr1:10000-50000"` のような領域。領域に完全に収まる遺伝子だけを使います。遺伝子 ID を指定すると、その遺伝子の周りの領域とみなします |
| `flank` | 遺伝子の両側に含める遺伝子の数。`region` に遺伝子 ID を指定したときだけ使います。その遺伝子のタンデム重複が範囲の外に出る場合は、すべて含むように領域を広げます |
| `max_gap` | 1つの領域にまとめる block どうしの間隔の上限（遺伝子の数）。既定値は MCScanX の MAX GAPS と同じです。大きくすると、離れた block も、間の遺伝子を含む1本のトラックとして描画できます |

一覧に載る領域は MCScanX の block 全体ではなく、指定した領域にある遺伝子の相手だけを含みます。同じ block にある相手は1つの領域にまとめます。ただし、相手が指定した領域の両側にあるときは、片側ずつ2つの領域に分けます。逆位などがあると、1つの並びが複数の block に分かれることがあります。そのため、重なる block や、間隔が `max_gap` 以内の block も1つの領域にまとめます。

collinear な領域が見つからない場合は警告が出て、一覧は指定した領域だけになります。

### 戻り値

`plot_synteny()` に渡すオブジェクトです。遺伝子とリボンの描画に使う `parse_MCScanX()` の結果も入っていますが、表示すると領域の一覧だけが出ます。一覧は `found$regions` で data frame としても取り出せ、領域ごとに1行です。1行目は指定した領域で、値が入るのは `region` と `genome` だけです。2行目からは collinear な領域が上位から順に並びます。

| 列 | 意味 |
|---|---|
| `region` | `染色体:開始-終了` の形で表した領域 |
| `genome` | ゲノム |
| `n_genes` | 指定した領域の遺伝子のうち、この領域に相手がある遺伝子の数。順位を決める主な基準です |
| `n_partners` | この領域にある相手の遺伝子の数 |
| `has_focus` | 指定した遺伝子か、そのタンデム重複のどれかの相手がこの領域にある場合は `TRUE`。領域を指定した場合は `NA` |
| `orientation` | 指定した領域と同じ向きに並ぶ場合は `plus`、逆向きの場合は `minus` |
| `max_block_pairs` | 関係する MCScanX の block のうち、最大のもののペアの数 |
| `blocks` | 関係する MCScanX の block の番号。複数の block に現れるペアについては、最大の block の番号だけを載せます |

## plot_synteny()

`find_regions()` の一覧から選んだ領域を、1つずつトラックとして描画します。

```r
plot_synteny(
  found,
  show = seq_len(nrow(found$regions)),
  focus = found$focus,
  labels = NULL,
  shorten = identity,
  colours = c("#009988", "#FFFFFF", "#CC3311"),
  ribbon_colour = "#44BB99",
  curve = 5,
  font = "Helvetica Neue",
  adjacent_only = FALSE
)
```

| 引数 | 意味 |
|---|---|
| `found` | `find_regions()` の結果 |
| `show` | 描画する領域の番号。上から下の順に並べます。例: `c(2, 3)`。既定ではすべての領域を描画します。指定した領域（1番）は、書かなくても必ず一番上に描画します。位置を変えたいときは `c(2, 1, 3)` のように1を含めます |
| `focus` | 強調する遺伝子の ID。そのタンデム重複と相手の遺伝子も一緒に強調します。既定では `find_regions()` に指定した遺伝子です。`NULL` にすると、どの遺伝子も強調しません |
| `labels` | ゲノムごとの種名。斜体で表示されます。例: `c(spA = "Species a")`。指定のないゲノムは、元の名前のまま表示されます |
| `shorten` | 図に表示する遺伝子 ID を短縮する関数。同じゲノムの中で短縮後の名前が重なる ID は、短縮せずに表示されます |
| `colours` | collinear な遺伝子、相手のない遺伝子、注目遺伝子とその相手の色（この順） |
| `ribbon_colour` | リボンの色 |
| `curve` | リボンの曲率。0にすると直線になります |
| `font` | すべての文字のフォント |
| `adjacent_only` | `TRUE` にすると、隣り合うトラックの間だけにリボンを描きます。既定では、次のトラックに相手がない遺伝子を、間のトラックを越えて、その先の相手と結びます。遺伝子の色はどちらでも同じです |

注目遺伝子のある領域（強調する遺伝子がないときは一番上の領域）を左から右へ描画し、それと逆向きに並ぶ領域は右から左へ描画します。

向きが分かる遺伝子は転写の向きを指す矢印で、それ以外の遺伝子は箱で描画します。

### 戻り値

`gggenomes`（兼 `ggplot2`）オブジェクトです。`gggenomes::add_feats()`、`geom_feat()`、`add_links()`、`geom_wiggle()` などの gggenomes のレイヤーや、`theme()` などの ggplot2 の関数をそのまま足して拡張でき、`ggsave()` で保存できます。各トラックは上から順に `seq_id = "1"`、`"2"`、… として登録されています（染色体や座標との対応は `gggenomes::pull_seqs(p)` で確認できます）。
