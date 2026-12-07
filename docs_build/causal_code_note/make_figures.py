# CAUSAL_CODE_GUIDE 用の図（パネル行列の見取り図）
#   python3 docs_build/causal_code_note/make_figures.py
# 図：真の Y(0) → 観測 Yobs → 手法に渡す Ycf（処置セルを NaN にする）の 3 枚。
#     小さな人工データ（低ランク＋固定効果の probit、gen_causal_panel と同じ形）で描く。
# 呼び出し関係の図は deps.dot / pipeline.dot（Graphviz）で作る：
#   dot -Tpng -Gdpi=220 docs_build/causal_code_note/pipeline.dot -o docs_build/causal_code_note/fig_pipeline.png
#   dot -Tpng -Gdpi=220 docs_build/causal_code_note/deps.dot -o docs_build/causal_code_note/fig_deps.png
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle
import numpy as np

out = os.path.dirname(os.path.abspath(__file__))

# 日本語フォント（ヒラギノ角ゴシック）
jp = "/System/Library/Fonts/ヒラギノ角ゴシック W3.ttc"
font_manager.fontManager.addfont(jp)
plt.rcParams["font.family"] = font_manager.FontProperties(fname=jp).get_name()

ink, ink2 = "#0b0b0b", "#52514e"
c0, c1, cna = "#d6e0ef", "#2a5fa8", "#ffffff"
red = "#d0342c"

# 小さな人工パネル：10 ユニット × 12 期間
rng = np.random.default_rng(7)
p, q = 10, 12
u = rng.uniform(-1, 1, (p, 2))
v = rng.uniform(-1, 1, (2, q))
a = rng.uniform(-0.8, 0.8, (p, 1))
b = np.linspace(-0.6, 0.6, q)[None, :]
M0 = 1.6 * u @ v + a + b
noise = rng.standard_normal((p, q))
Y0 = (M0 + noise > 0).astype(float)
Y1 = (M0 + 0.9 + noise > 0).astype(float)    # 共通のノイズなので Y1 >= Y0

# staggered adoption：下の 4 ユニットが 7〜11 期目から処置（見やすいよう並べ替えてある）
W = np.zeros((p, q))
for i, Ti in zip(range(6, 10), [6, 7, 9, 10]):   # 0 始まりの列番号
  W[i, Ti:] = 1
Yobs = np.where(W == 1, Y1, Y0)
Ycf = np.where(W == 1, np.nan, Yobs)


def draw(ax, Y, title, show_w, ylab):
  for i in range(p):
    for t in range(q):
      val = Y[i, t]
      col = cna if np.isnan(val) else (c1 if val == 1 else c0)
      ax.add_patch(Rectangle((t, p - 1 - i), 1, 1, facecolor=col, edgecolor="#c9c9c9", lw=0.4))
      if np.isnan(val):
        ax.text(t + 0.5, p - 1 - i + 0.5, "?", ha="center", va="center", fontsize=7.5, color=red)
      if show_w and W[i, t] == 1:
        ax.add_patch(Rectangle((t + 0.06, p - 1 - i + 0.06), 0.88, 0.88, facecolor="none",
                               edgecolor=red, lw=1.0))
  ax.set_xlim(0, q)
  ax.set_ylim(0, p)
  ax.set_aspect("equal")
  ax.set_xticks([])
  ax.set_yticks([])
  for s in ax.spines.values():
    s.set_visible(False)
  ax.set_title(title, fontsize=8.5, color=ink, loc="left")
  ax.text(q / 2, -0.55, "列 = 期間 t", ha="center", va="top", fontsize=7, color=ink2)
  if ylab:
    ax.text(-0.35, p / 2, "行 = ユニット i", ha="right", va="center", rotation=90, fontsize=7, color=ink2)


fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.75), dpi=220)
draw(axes[0], Y0, "(a) 真の Y(0)\n（人工データでだけ分かる）", False, True)
draw(axes[1], Yobs, "(b) 観測 Yobs\n（赤枠 = 処置セル。中身は Y(1)）", True, False)
draw(axes[2], Ycf, "(c) 手法に渡す Ycf\n（処置セルを NaN にする）", True, False)

# 凡例
handles = [
  Rectangle((0, 0), 1, 1, facecolor=c0, edgecolor="#c9c9c9"),
  Rectangle((0, 0), 1, 1, facecolor=c1, edgecolor="#c9c9c9"),
  Rectangle((0, 0), 1, 1, facecolor="none", edgecolor=red, lw=1.0),
  Rectangle((0, 0), 1, 1, facecolor=cna, edgecolor="#c9c9c9"),
]
labels = ["0", "1", r"処置セル（W = 1、集合 $\mathcal{T}$）", r"? = NaN（欠測扱い）→ $\hat p^{(0)}_{it}$ で補完"]
fig.legend(handles, labels, loc="lower center", ncol=4, fontsize=7.2, frameon=False,
           bbox_to_anchor=(0.5, -0.02), handlelength=1.2, columnspacing=1.4)
fig.subplots_adjust(left=0.04, right=0.995, top=0.86, bottom=0.17, wspace=0.08)
fig.savefig(os.path.join(out, "fig_panel.png"), bbox_inches="tight", pad_inches=0.03)
print("saved", os.path.join(out, "fig_panel.png"))
