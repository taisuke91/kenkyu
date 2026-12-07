#!/usr/bin/env python3
# 全手法のコード解説ノートを組み立てるスクリプト。
#   src_*.md を名前順につなぎ、次の 2 種類の指示を置きかえて
#   made_article/CAUSAL_METHODS_CODE_NOTE.md を書き出す。
#   @@code <パス> <開始行> <終了行>@@ : .m ファイルの該当行を、行番号つきのコードブロックにする
#   @@old <開始行> <終了行>@@         : 前回のノート（naive_did_part.md）の該当行を取り込む
#                                      （節番号 §6→§19, §7→§20, §8→§22 に付け替える）
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent.parent
OLD = HERE / "naive_did_part.md"
OUT = ROOT / "made_article" / "CAUSAL_METHODS_CODE_NOTE.md"

SECMAP = {6: 19, 7: 20, 8: 22}


def remap(text):
    # 本文中の参照（§6.1 など）。§4.6 のような他ノートの番号は 4 なので変わらない
    text = re.sub(r"§(\d+)", lambda m: "§" + str(SECMAP.get(int(m.group(1)), int(m.group(1)))), text)
    # 見出しの番号（# 6. / ## 6.1）
    text = re.sub(
        r"^(#{1,3}) (\d+)(?=[.\s])",
        lambda m: m.group(1) + " " + str(SECMAP.get(int(m.group(2)), int(m.group(2)))),
        text,
        flags=re.M,
    )
    return text


def code_block(path, start, end):
    lines = (ROOT / path).read_text(encoding="utf-8").splitlines()
    if end > len(lines):
        sys.exit(f"{path}: 行 {end} は範囲外（{len(lines)} 行）")
    # .m のコメントにある Unicode のマイナス（U+2212）は、PDF で崩れるので表示だけ ASCII にする
    body = [ln.replace("\t", "    ").replace("\u2212", "-").rstrip() for ln in lines[start - 1:end]]
    return (
        f"\\codelabel{{{path}}}\n\n"
        f'```{{.matlab .numberLines startFrom="{start}"}}\n'
        + "\n".join(body)
        + "\n```\n"
    )


def add_needspace(text):
    # 見出しがページの最後に 1 つだけ取り残されないように、# と ## の見出しの前に
    # \needspace を入れる（残りが足りなければ見出しごと次のページへ送る）
    # 見出しのすぐ後に続く見出し（# 11. の直後の ## 11.1 など）には入れない。
    # 間に入れると、そこで改ページされて前の見出しが取り残されるため
    res, fence, prev = [], False, ""
    for ln in text.split("\n"):
        if ln.startswith("```"):
            fence = not fence
        m = None if fence else re.match(r"^(#{1,2}) ", ln)
        if m and not re.match(r"^#{1,3} ", prev):
            lines = 16 if len(m.group(1)) == 1 else 10
            res += [f"\\needspace{{{lines}\\baselineskip}}", ""]
        res.append(ln)
        if ln.strip():
            prev = ln
    return "\n".join(res)


def main():
    old_lines = OLD.read_text(encoding="utf-8").splitlines()
    out = []
    for src in sorted(HERE.glob("src_*.md")):
        for ln in src.read_text(encoding="utf-8").splitlines():
            m = re.fullmatch(r"@@code (\S+) (\d+) (\d+)@@", ln.strip())
            if m:
                out.append(code_block(m.group(1), int(m.group(2)), int(m.group(3))))
                continue
            m = re.fullmatch(r"@@old (\d+) (\d+)@@", ln.strip())
            if m:
                a, b = int(m.group(1)), int(m.group(2))
                out.append(remap("\n".join(old_lines[a - 1:b])))
                continue
            out.append(ln)
    text = add_needspace("\n".join(out)) + "\n"
    # 取り込んだ部分の小さな書きかえ（節の名前と、後ろに増えた節への案内）
    text = text.replace("# 20. 表の Naive・DiD の行を読む", "# 20. 表を読む")
    text = text.replace(
        "平行トレンドを「確率」で仮定するか、「潜在的な値」で仮定するかの違いです。",
        "平行トレンドを「確率」で仮定するか、「潜在的な値」で仮定するかの違いです（詳しくは §6）。",
    )
    if "\u2212" in text:
        sys.exit("Unicode のマイナス記号（U+2212）が残っています")
    OUT.write_text(text, encoding="utf-8")
    print("wrote", OUT, len(text.splitlines()), "lines")


if __name__ == "__main__":
    main()
