# 数値流体力学 実践ノート（執筆リポジトリ）

## 構成
- `main.tex` … 本体（章を `\include` で並べる）
- `cfdbook.sty` … パッケージ・マクロ設定
- `chapters/` … 章ごとの原稿
- `figures/` … 画像（PDF/PNG）、`data/` … グラフ用 CSV、`code/` … 掲載するソースコード
- `references.bib` … 参考文献

編集方法（図・コード・メモの入れ方）は [EDITING.md](EDITING.md) を参照。

## ビルド
    cd book && latexmk main.tex   # → book/build/main.pdf
    latexmk -c              # 中間ファイル削除

VS Code では拡張機能 LaTeX Workshop を入れ、保存すると自動ビルドされる。

## 必要なもの（ローカル PC の場合）
- TeX Live（Windows/Mac/Linux。Mac は MacTeX）
- Python + Pygments（`pip install pygments`。コード掲載用 minted が使う）
- VS Code + LaTeX Workshop

Docker があれば `.devcontainer` で同じ環境を再現できる（GitHub Codespaces も可）。
