# 実行と開発の案内

Sparrowの既存方式に加え、提供された論文実装から移植したFITSとGCDHを、同じコマンドと端末画面から選択できます。通常の探索処理はRustで完結します。PythonとC++が必要になるのは、独立検証や参照実装からの期待値再生成を行う場合です。

| 調べたい内容 | 文書 |
| --- | --- |
| 方式の違い、探索処理、責務配置、数値上の制約 | [アルゴリズムと構成](algorithms.md) |
| C++との照合、最終配置の検証、再現手順 | [妥当性検証](validation.md) |
| 原論文、提供実装、依存ライブラリの出典 | [参考文献](references.md) |
| 実行時間と配置品質を比較する条件 | [比較実験の手順](benchmarks/protocol.md) |
| 測定した結果と適用範囲 | [比較実験の結果](benchmarks/results.md) |
| 図、時間内訳、観測された差と限界 | [比較結果の解釈](benchmarks/interpretation.md) |

## コマンドから実行する

以下はリポジトリの最上位ディレクトリから実行します。Rustの最低バージョンは1.90です。まず通常のCLIをビルドします。

```bash
cargo build --release -p sparrow-cli --bin sparrow
target/release/sparrow --help
```

同じ入力を3方式で実行する例です。方式ごとに出力先を分けています。`-t 10` は初期実行可能解を構築した後の最適化に与える時間です。初期構築や入出力を含むプロセス全体が10秒以内に完了する指定ではありません。

```bash
target/release/sparrow -i data/input/fu.json \
  --algorithm sparrow -t 10 -s 0 --workers 1 \
  --output-dir output/sparrow

target/release/sparrow -i data/input/fu.json \
  --algorithm fits -t 10 -s 0 --max-outer 40 \
  --output-dir output/fits

target/release/sparrow -i data/input/fu.json \
  --algorithm gcdh --candidate-mode paper --resolution 2 \
  -t 10 -s 0 --output-dir output/gcdh
```

GCDHの候補選択は、上の `paper` を `exact` または `full` に変更します。`exact` と `full` も配置全体の最適解を保証する名称ではありません。違いは[1本の座標線上で調べる候補](algorithms.md#gcdhの3つの候補モード)にあります。

### 主な設定

| 引数 | 対象・意味 |
| --- | --- |
| `--algorithm sparrow\|fits\|gcdh` | 方式を選択。省略時は `sparrow`。 |
| `--candidate-mode paper\|exact\|full` | GCDHのみ。省略時は `paper`。 |
| `--resolution N` | GCDHのみ。入力の長さ1単位あたりの画素数。正の整数、既定値2。 |
| `-t SECONDS` | 最適化時間の上限。省略時600秒。FITS/GCDHは反復上限にも到達すると終了します。 |
| `-e SECONDS -c SECONDS` | Sparrowの探索・圧縮時間。両方を指定し、`-t` と併用しません。FITS/GCDHでは合計が最適化時間になります。 |
| `-s SEED` | 乱数の種。FITS/GCDHの省略時は0、Sparrowの省略時は実行ごとに生成します。 |
| `--workers N` | Sparrowの並列作業数。FITS/GCDHは1のみ。 |
| `--max-outer N` | FITS/GCDHの外側反復数。既定値40。0なら初期配置を出力します。 |
| `--max-gls N` | FITS/GCDHの各外側反復における誘導局所探索の上限。正の整数、既定値40。 |
| `--max-sweeps N` | FITS/GCDHの局所探索の巡回上限。正の整数、既定値12。 |
| `--max-axis-passes N` | FITS/GCDHの位置探索で交互に調べる軸の回数の上限。2以上、既定値64。 |
| `-x` / `--early-termination` | Sparrowのみ。失敗回数に基づく早期終了を使用します。 |
| `--output-dir PATH` | JSON、SVG、計測値、ログの出力先。既定値 `output`。 |

適用できない設定はエラーになります。例えばFITSへの `--resolution`、Sparrowへの `--max-outer`、FITS/GCDHへの `--workers 2` は受け付けません。CLIと端末画面は同じ引数検査を使用します。定義は [args.rs](../cli/src/args.rs)、既定値は [paper/model.rs](../src/paper/model.rs) にあります。

時間上限は処理内の中断確認点で適用されます。重い幾何処理などの実行中に、指定秒数ちょうどで強制終了する仕組みではありません。初期解を得る前に中断した場合、FITS/GCDHは結果を作らずエラーを返します。初期解を得た後は、保持している最良の実行可能配置を返します。

## 端末画面で選ぶ

端末UIを使う場合は `tui` 機能を有効にします。

```bash
cargo run --release -p sparrow-cli --bin sparrow --features tui -- \
  -i data/input/fu.json --select -t 10 -s 0 \
  --output-dir output/interactive
```

`--select` を付けると、計算を始める前に方式とGCDHの候補モードを選択できます。付けなければ、指定した `--algorithm` で端末画面を開始します。解像度、時間、反復回数、出力先は引数で指定します。

| 画面 | 操作 |
| --- | --- |
| 開始前の選択 | 矢印キーで項目を変更。GCDH選択時はTabで方式と候補モードを切り替え、Enterで開始。 |
| 開始前の取消 | `q`、Esc、Ctrl-Cで計算を開始せず戻ります。 |
| 実行中の終了要求 | `q`、Escで中断を要求し、計算側の終了と結果保存を待ちます。 |
| 実行中のCtrl-C | Sparrowは現在の探索段階を中断。FITS/GCDHは全体の中断を要求します。 |
| ログ閲覧 | 上下キー、PageUp、PageDown、Home、Endで移動します。 |
| 計算完了後 | `q`、Esc、Ctrl-Cで端末画面を閉じます。 |

FITS/GCDHの途中通知は、帯長、充填率、反復数、経過時間という**数値の進捗**です。配置形状の途中スナップショットは送信しません。最終結果のSVGは保存され、端末UIの既存の配置表示用ファイルにも反映されます。通常CLIで `live_svg` 機能を使う場合も、FITS/GCDHのSVG更新は最終配置のみです。Sparrowの既存の途中SVG表示は継続しています。実装は [selection.rs](../cli/src/tui/selection.rs)、[runtime.rs](../cli/src/tui/runtime.rs)、[cli.rs](../cli/src/cli.rs) を参照してください。

## 入力と対応範囲

CLIは既存Sparrowの外部JSON形式を読みます。固定する帯の縦寸法は `strip_height`、最小化する横方向の長さは結果の `strip_width` です。FITS/GCDHの内部モデルでは、それぞれ `Instance.width` と `Solution.length` に対応します。

FITS/GCDHへの変換で受け付ける条件は次のとおりです。Sparrow固有の対応範囲は既存の入力処理に従います。

| 項目 | FITS/GCDHの対応 |
| --- | --- |
| 形状 | 長方形、単純多角形、穴を持つ連結多角形。輪郭と穴を保持します。 |
| 不正な形状 | 自己交差、非有限座標、面積ゼロなどはエラー。自動修復は行いません。 |
| 離散回転 | `discrete` の有限な角度列、1～4,096個。角度は度数法です。 |
| 等間隔回転 | `stepped` の刻みが正で360度を分割でき、角度数が4,096以下の場合。生成角度は外部形式と同じf32の許可角度集合に合わせます。 |
| 連続回転 | `continuous` はエラー。離散角度への暗黙の変換は行いません。 |
| 反転 | `reflection_axes` が空の場合のみ。反転許可を含む入力はエラー。 |
| 部品間隔 | `min_item_separation` が0の場合のみ。正の間隔を要求する入力はエラー。 |
| 材料品質・分離した複合形状 | `min_quality`、`multipolygon` は非対応としてエラー。 |
| 個数とID | `demand` を実部品に展開し、元のIDを出力へ保持。重複IDや不正な個数はエラー。 |
| 保存済み解からの再開 | Sparrowは対応。FITS/GCDHは初期解付き入力を明示的に拒否します。 |

どの許可姿勢でも帯の固定寸法に入らない部品はエラーです。共通モデルの実部品数上限は10,000ですが、方式固有の資源上限が先に適用される場合があります。詳細は[資源と可搬性](algorithms.md#資源と可搬性)と [solver/adapter.rs](../src/solver/adapter.rs) を参照してください。

## 出力ファイルと精度

`<name>` には入力の `name` をファイル名用に変換した値が入ります。英数字、ハイフン、アンダースコア以外はアンダースコアになります。同じ出力先で同じ名前を再実行すると、以下のファイルは置き換わります。

| ファイル | 内容 |
| --- | --- |
| `final_<name>.json` | 既存の外部JSON形式による入力と最終配置。Sparrowとの互換用です。 |
| `final_<name>.svg` | 元の輪郭と穴を描く最終配置図。外部JSONと同じ変換座標を使用します。 |
| `final_<name>.metrics.json` | 方式、種、並列数、GCDH設定、時間の内訳、帯長、充填率。 |
| `final_<name>.paper.json` | FITS/GCDHのみ。`schema_version: 1`、内部入力 `instance`、最終解 `solution` を保存します。 |
| `log.txt` | 実行ログ。 |

外部JSONの座標・角度・帯長・充填率は、既存jaguaの**32ビット浮動小数点型（f32）**を通ります。入力をf64へ変換しても、読込時に丸められた情報は戻りません。また、FITSのf64配置を外部JSONへ出力するときに接触位置がわずかに変化することがあります。FITS/GCDHの出力前にはf32へ丸めた姿勢を再構成し、相対許容差 `2e-6` で元多角形の配置を再検査します。巨大な入力原点などが原因で配置を保てない場合は、表現不能としてエラーを返します。

`.paper.json` は、FITS/GCDHの**64ビット浮動小数点型（f64）**の配置と探索履歴を保持します。`positions` は入力 `pieces` と同じ順序で、`x` と `y` は回転後の外接矩形の左下座標です。外部JSONの「元の原点を回転してから平行移動する」変換とは意味が異なります。GCDHではこの物理座標に `resolution` を掛けると整数格子の位置になります。元入力にf64を直接与える用途では、CLIの外部JSON経路を通さず [paperの公開モデル](../src/paper/model.rs) と [paper::solve](../src/paper/mod.rs) を使用できます。

`.metrics.json` では次の時間を分けて記録します。

| 項目 | 計時範囲 |
| --- | --- |
| `preparation_seconds` | Sparrowでは入力モデルの取り込み。FITS/GCDHでは方式内部の形状・回転などの準備。 |
| `construction_seconds` | 初期実行可能解の構築。 |
| `optimization_seconds` | 初期構築後の最適化。時間予算が適用される区間。 |
| `search_seconds` | 初期構築と最適化を含む探索全体。 |
| `elapsed_seconds` | 共通のソルバー呼出し全体。外部形式との変換と最終検証も含む。 |

FITS/GCDHの `preparation_seconds + search_seconds` には共通境界の入力変換・最終幾何検証・出力変換が含まれないため、`elapsed_seconds` と一致するとは限りません。必要になったNFPを探索中にも構築するため、前処理時間だけの比較では総費用を評価できません。これらの計測値にはファイル読込・書出しやビルド時間を含みません。外部JSONの整数 `run_time_sec` は共通ソルバー全体の秒未満切捨て値なので、時間比較には `.metrics.json` を使います。出力の定義は [solver/mod.rs](../src/solver/mod.rs) と [solver/export.rs](../src/solver/export.rs) にあります。

結果は[独立検証の手順](validation.md#出力を独立に検証する)で確認できます。速度や充填率の比較には、[比較実験の手順](benchmarks/protocol.md)で定める入力、種、解像度、作業数、時間区分を使用してください。
