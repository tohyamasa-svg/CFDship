# 原稿の編集ガイド

## ファイルの場所
| 章 | ファイル | 図 | データ(CSV) | コード |
|---|---|---|---|---|
| はじめに | `chapters/00-introduction.tex` | | | |
| 第1章 基礎方程式 | `chapters/01-governing-equations.tex` | `figures/ch1/` | | |
| 第2章 MAC法 | `chapters/02-mac-poiseuille.tex` | `figures/ch2/` | `data/ch2/` | `code/ch2/` |
| 第3章 フラクショナルステップ法 | `chapters/03-fractional-step.tex` | `figures/ch3/` | | `code/ch3/` |
| 第4章 基礎検証 | `chapters/04-verification.tex` | `figures/ch4/` | `data/ch4/` | |
| 第5章 自由表面 | `chapters/05-free-surface.tex` | `figures/ch5/` | | |
| 第6章 船舶 | `chapters/06-ship.tex` | `figures/ch6/` | `data/ch6/` | |
| あとがき | `chapters/99-afterword.tex` | | | |

## 図を入れる
原稿中の `\placefig` が図の差し込み口です。

```latex
\placefig[0.8\linewidth]{ch2/grid.pdf}{キャプション}{fig:ラベル}{枠内に出す説明}
```

- `figures/ch2/grid.pdf` を置くと、灰色の枠が自動で画像に置き換わります（原稿の書き換えは不要）。
- PDF / PNG / JPG が使えます。グラフは PDF（ベクター）がきれいです。
- 新しい図を追加するときも同じ形で 1 行書けば OK。本文から `\cref{fig:ラベル}` で参照できます。

## グラフにデータを入れる
解析解などの曲線は原稿内で描いてあり、計算値は CSV を置くと自動で重なります。

```latex
\plotdata[only marks,mark=o,blue]{ch2/poiseuille_profile.csv}{y}{u}{計算値}
```
→ `data/ch2/poiseuille_profile.csv`（1 行目が列名 `y,u`、カンマ区切り）を置く。

## コードを入れる
```latex
\placecode{fortran}{ch2/sor.f90}{キャプション}{lst:ラベル}
```
- `code/ch2/sor.f90` を実際のコードに置き換えるだけで反映されます。
- 言語名は `fortran`, `python`, `c`, `cpp` など。
- ページをまたぐ長いコードは `\inputminted{fortran}{code/ch2/xxx.f90}` を直接書きます（キャプションなし）。

## コメント・メモ
```latex
\memo{黄色い枠の著者メモ（複数行・箇条書きも可）}
\todo{赤字の短い TODO}
\tbd   % 表などの未記入値「(未)」
```
- `main.tex` の `\cfddrafttrue` を `\cfddraftfalse` に変えると、`\memo` と `\todo` がすべて消えます（完成版用）。
- 印刷されない個人用メモは行頭に `%` を付けたコメントで書けます。

## よく使う記法
- 数式参照 `\cref{eq:ns}` → 「式 (1.6)」、章参照 `\cref{ch:mac}` → 「第2章」
- 偏微分 `\pdv{u}{x}`、2階 `\pdv[2]{u}{y}`、勾配 `\grad p`、発散 `\div{\uvec}`
- 単位 `\SI{1.5e-5}{m^2/s}`、数 `\num{1.0e6}`
- 本書用の記号マクロ（`cfdbook.sty` 末尾）: `\uvec` `\Rey` `\Fr` `\Dt` `\Dx` `\nut` `\Ct` `\Cf`
- 囲み: `\begin{keypoint}...\end{keypoint}`（ポイント）、`\begin{caution}...\end{caution}`（注意）
- 参考文献は `references.bib` に追加し、本文で `\cite{キー}`

## 計算結果のデータ（data/）
- 第2・4・6章のグラフは `data/ch*/` の CSV から描いています（1 行目はコメント、2 行目が列名）。
- これらは計算報告書の PDF のグラフ（ベクター図）から数値を取り出したものです。
  元の計算結果ファイル（CSV 等）があれば、同じ列名で置き換えると精度が上がります。
- 第6章の波形・伴流は `*_cfd.csv`（計算）と `*_exp.csv`（実験）の組です。
