# 参考文献・実装資料

確認日：2026-11-28。方式の原論文、今回参照した実装、実験用入力を区別しています。

## 論文

| 文献 | 本実装での位置付け | 一次資料 |
| --- | --- | --- |
| Shunji Umetani, Mutsunori Yagiura, Shinji Imahori, Takashi Imamichi, Koji Nonobe, Toshihide Ibaraki. **Solving the irregular strip packing problem via guided local search for overlap minimization.** *International Transactions in Operational Research*, 16(6), 661–683, 2009. | FITS。方向別侵入深さ、交互の座標線探索、重み付き重なり最小化、帯長の縮小・拡張。 | [出版社・DOI](https://doi.org/10.1111/j.1475-3995.2009.00707.x)、[著者らの先行技術報告 METR 2008-22](https://www.keisu.t.u-tokyo.ac.jp/data/2008/METR08-22.pdf) |
| Shunji Umetani, Shohei Murakami. **Coordinate descent heuristics for the irregular strip packing problem of rasterized shapes.** *European Journal of Operational Research*, 303(3), 1009–1026, 2022. | GCDH。画素を行・列の区間に圧縮する表現、座標降下、角点投影による候補削減。提供実装の参照版は arXiv:2104.04525v2。 | [arXiv](https://arxiv.org/abs/2104.04525)、[DOI](https://doi.org/10.1016/j.ejor.2022.03.034)、[著者の文献一覧](https://sites.google.com/view/umepon/pub) |
| Jeroen Gardeyn, Greet Vanden Berghe, Tony Wauters. **An open-source heuristic to reboot 2D nesting research.** arXiv:2509.13329, 2025、確認時最新版v4（2026-10-06）。 | 既存Sparrow。探索・圧縮の2段階と、分離問題を用いた帯詰め。今回の比較対象。 | [arXiv](https://arxiv.org/abs/2509.13329)、[DOI](https://doi.org/10.48550/arXiv.2509.13329) |

FITSの出版社ページ、METR技術報告、GCDHの著者文献一覧とarXiv検索結果、SparrowのarXiv本文メタデータを確認しました。GCDH v2 のHTML直接取得は利用した取得経路で失敗したため、詳細な節対応は提供実装の監査資料とソースも照合しています。論文PDFや会話の原文をこのリポジトリへ転載していません。

## 提供された参照実装

`strip_packing_nanobind_uv_2026-10-10_v2.tar.zst` は論文に基づく独立実装です。論文著者が公開した公式コードとは扱いません。

- アーカイブSHA-256：`61310226ef278163c42cbca9413c0aed7668d5503a70fcce31d8b9999f9392e2`
- 参照した探索処理：`cpp/polygon.cpp`、`cpp/raster.cpp`
- 参照した前処理：`src/strip_packing/polygon.py`、`src/strip_packing/raster.py`
- 原ソースは [tests/reference](../tests/reference/) に保存し、C++由来の期待値は [native_goldens.json](../tests/fixtures/native_goldens.json) に保存しています。各ソース・元wheel・ネイティブ拡張のハッシュは期待値内の由来欄にあります。
- 元実装のMIT表示は [LICENSE](../tests/reference/LICENSE) に保持しています。Rust移植部分にもこの帰属が適用されます。
- 元のPython/C++は期待値を再生成するためだけに使用します。通常のSparrow/FITS/GCDHの実行には不要です。

GCDHの `exact` は提供実装で追加された離散傾き変化点による候補補強です。原論文の方式名・保証と混同しません。C++とRustでは乱数生成器が異なり、探索の全軌跡が一致することは要求していません。

## 依存実装と入力

- [jagua-rs](https://github.com/JeroenGar/jagua-rs)：既存Sparrowの幾何・衝突検査と外部JSON形式。基準コードの依存は2.0.0です。
- [geo](https://github.com/georust/geo)：Rust側の多角形検証・三角形分割・幾何演算。今回0.33.1を使用します。
- [Shapely](https://github.com/shapely/shapely)：Python側の独立した最終配置検査。探索時の目的関数やjagua衝突検査を呼ばずに、元多角形の交差面積を調べます。
- [ESICUP datasets](https://github.com/ESICUP/datasets)：提供実装のFu/Mao入力の来歴。比較実験ではこのリポジトリに既存の入力を使用し、実際の入力ハッシュを測定記録へ保存します。
- [OR-Datasets](https://github.com/Oscar-Oliveira/OR-Datasets/tree/master/Cutting-and-Packing/2D-Irregular)：既存READMEで案内されている不規則帯詰め入力群。

入力形状、回転条件、縮尺、計算予算が異なる過去の実測値を、今回の速度比較の基準として流用しません。
