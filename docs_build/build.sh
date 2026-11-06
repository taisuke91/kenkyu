#!/bin/bash
# 研究ノート（Markdown）から HTML を作る
# 使い方: リポジトリ直下で  bash docs_build/build.sh
set -euo pipefail
cd "$(dirname "$0")/.."

# 数式は MathML として HTML に埋め込む（JavaScript やネットがなくても、ブラウザやクイックルックで表示できる）。
# MathJax が読み込めるときは、その MathML をきれいに描き直す（バージョンを固定）
MATHJAX_URL="https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/mml-svg.js"

# $1 = 入力の .md、$2 = 出力の .html、$3 = ブラウザのタブに出る名前
build() {
  pandoc "$1" \
    --from markdown \
    --to html5 \
    --template docs_build/note_template.html \
    --lua-filter docs_build/note_filter.lua \
    --toc --toc-depth=3 \
    --mathml \
    --variable mathjax-mml-url="$MATHJAX_URL" \
    --metadata pagetitle="$3" \
    --metadata source="$1" \
    --output "$2"
  echo "作成: $2"
}

build ORDINAL_RESEARCH_NOTE.md ORDINAL_RESEARCH_NOTE.html "順序値行列補完 研究ノート"
