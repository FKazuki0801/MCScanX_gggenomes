# 関数リファレンス

[English](reference.md) | 日本語

3つの関数を `parse_MCScanX()`、`find_regions()`、`plot_synteny()` の順に使用します。[README](../README.ja.md) に戻る。

## parse_MCScanX()

MCScanX のファイルを読み込み、3つの表を書き出し、`find_regions()` に渡すデータを返します。

```r
parse_MCScanX(prefix, out = prefix)
```

| 引数 | 意味 |
|---|---|
| `prefix` | MCScanX のファイルのパスと接頭辞。例: `"MCScanX"` |
| `out` | 書き出す表のパスと接頭辞。既定では入力ファイルと同じ場所に書き出されます。同名のファイルは上書きされます |

ファイルが不完全な場合や、`.gff` にない遺伝子が `.collinearity` に含まれている場合は、処理が停止します。

### 戻り値

2つの表からなるリストです。

`genes` は、遺伝子ごとに1行の表です。

| 列 | 意味 |
|---|---|
| `genome` | ゲノム名。染色体名から取り出します |
| `chr` | 染色体 |
| `order` | 染色体上での遺伝子の順位 |
| `gene` | 遺伝子 ID |
| `start`、`end` | 位置（bp） |
| `array` | その遺伝子が属するタンデム重複の並びの番号。隣にタンデム重複の相手がない場合は `NA` |

`links` は、collinear なペアごとに2行（各方向に1行）の表です。どの遺伝子の相手も `gene1` の列から検索できます。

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

遺伝子や領域と collinear な領域を見つけ出し、描画する領域を選びます。

```r
find_regions(syn, focus, tracks, flank = 10, max_gap = 50)
```

| 引数 | 意味 |
|---|---|
| `syn` | `parse_MCScanX()` の結果 |
| `focus` | 遺伝子 ID、または `"spA_Chr1:10000-50000"` のような領域 |
| `tracks` | ゲノムごとに描画する領域の数。上から下の順に並べます。例: `c(spB = 1, spA = 1)`。注目する遺伝子や領域のゲノムを必ず含めます。そのゲノムの最初の領域は、注目領域そのものです |
| `flank` | 注目する遺伝子や領域の両側に加える遺伝子の数。その後、両端が collinear な遺伝子になるまで、片側につき最大 `max_gap` 個ぶん範囲が広がります。見つからなければ警告が出ます |
| `max_gap` | 相手の遺伝子どうしがこの遺伝子数より離れている場合は、別の領域として扱われます。範囲を広げるときの、片側あたりの上限も兼ねます |

### 戻り値

5つの項目からなるリストです。

`focus` は、指定した遺伝子または領域です。

`candidates` は、見つかった相手領域ごとに1行の表です。描画しない領域も含みます。各ゲノムの中では、最上位の領域が先頭に来ます。

| 列 | 意味 |
|---|---|
| `genome`、`chr` | ゲノムと染色体 |
| `n_genes` | 注目範囲の遺伝子のうち、この領域に相手がある遺伝子の数。順位を決める主な基準です |
| `n_partners` | この領域にある相手の遺伝子の数 |
| `has_focus` | 注目遺伝子の相手がこの領域にある場合は `TRUE`。`focus` に領域を指定した場合は常に `FALSE` |
| `max_block_pairs` | 関係する MCScanX の block のうち、最大のもののペアの数 |
| `start`、`end` | 範囲（bp） |
| `from`、`to` | 遺伝子の順位（`order`）で表した範囲 |
| `flip` | 注目領域と逆向きに並ぶ領域の場合は `TRUE`。その場合は右から左へ描画されます |
| `blocks` | 関係する MCScanX の block の番号 |

`regions` は、描画する領域ごとに1行の表です。列は `genome`、`chr`、`from`、`to`、`flip`、`track`（1がいちばん上のトラック）です。

`genes` は、それらの領域にある遺伝子ごとに1行の表です。`regions` の列と、`parse_MCScanX()` が返す `genes` の列が入ります。

`pairs` は、2つのトラックの間の collinear なペアごとに1行の表です。`gene1`、`track`、`start`、`end`、`flip` は上のトラックの遺伝子を、`gene2`、`track2`、`start2`、`end2`、`flip2` は下のトラックの遺伝子を表します。

## plot_synteny()

領域を描画します。

```r
plot_synteny(
  regions,
  labels = NULL,
  shorten = identity,
  colours = c("#009988", "#FFFFFF", "#CC3311"),
  ribbon_colour = "#44BB99",
  curve = 5,
  font = "Helvetica Neue"
)
```

| 引数 | 意味 |
|---|---|
| `regions` | `find_regions()` の結果 |
| `labels` | ゲノムごとの種名。斜体で表示されます。例: `c(spA = "Species a")`。指定のないゲノムは、元の名前のまま表示されます |
| `shorten` | 図に表示する遺伝子 ID を短縮する関数 |
| `colours` | collinear な遺伝子、相手のない遺伝子、注目遺伝子の色（この順） |
| `ribbon_colour` | リボンの色 |
| `curve` | リボンの曲率。0にすると直線になります |
| `font` | すべての文字のフォント |

### 戻り値

ggplot オブジェクトです。`theme()` などの ggplot2 の関数で変更でき、`ggsave()` で保存できます。
