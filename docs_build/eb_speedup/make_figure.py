"""EB_STOPPING_NOTE の図 1（模式図。実際のデータではない）を作る。
使い方: python3 -E make_figure.py <出力 PNG>
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]

plt.rcParams.update({
  "font.family": "Hiragino Sans", "font.size": 9,
  "axes.spines.top": False, "axes.spines.right": False,
  "axes.edgecolor": "#8a8984", "xtick.color": "#52514e", "ytick.color": "#52514e",
})
BLUE, ORANGE, AQUA, INK, MUTED, GRID = "#2a78d6", "#eb6834", "#1baf7a", "#0b0b0b", "#52514e", "#e4e3df"

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.2, 6.2), dpi=220)

# ---- 上：変化には「床」がある ----
T = 30
t = np.arange(1, T + 1)
rng = np.random.default_rng(3)
det = 0.3 * 0.72 ** (t - 1)                      # EM そのものの変化（等比で小さくなる）
noise = 0.012 * np.exp(0.35 * rng.standard_normal(T))   # サンプルのばらつき（床）
obs = np.sqrt(det ** 2 + noise ** 2)
obs[4] = 0.016                                   # たまたま小さい回（説明のため）
eps_ok, eps_small = 0.025, 0.004

ax1.plot(t, obs, color=BLUE, lw=2, marker="o", ms=3.5)
ax1.axhline(eps_ok, color=MUTED, lw=1, ls="--")
ax1.axhline(eps_small, color=MUTED, lw=1, ls=":")
ax1.text(T + 0.5, eps_ok * 1.1, "しきい値（床より上）", ha="right", va="bottom", fontsize=7.5, color=MUTED)
ax1.text(T + 0.5, eps_small * 1.1, "しきい値（床より下）：いつまでも止まらない", ha="right", va="bottom", fontsize=7.5, color=MUTED)
ax1.text(1.2, 0.33, "パラメータの相対変化", fontsize=7.5, color=INK, va="center")
ax1.text(19, 0.0068, "床（サンプルのばらつき）", fontsize=7.5, color=MUTED, ha="center")
# 1 回で止めるルールと、3 回続いたら止めるルール
first = int(np.argmax(obs < eps_ok))
run = 0
for i, v in enumerate(obs):
  run = run + 1 if v < eps_ok else 0
  if run >= 3:
    three = i
    break
ax1.plot(t[first], obs[first], marker="v", ms=9, color=ORANGE, ls="none")
ax1.annotate("1 回で止める（早すぎる）", (t[first], obs[first] * 0.85),
             xytext=(0.8, 0.0068), fontsize=7.5, color=INK, va="center",
             arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax1.plot(t[three], obs[three], marker="s", ms=8, color=AQUA, ls="none", mec=INK, mew=0.6)
ax1.annotate("3 回続いたら止める", (t[three], obs[three] * 1.15),
             xytext=(t[three] + 3, 0.09), fontsize=7.5, color=INK,
             arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax1.set_yscale("log")
ax1.set_ylim(0.002, 0.6)
ax1.set_xlim(0, T + 1)
ax1.set_xlabel("EM の回数")
ax1.set_ylabel("相対変化（対数目盛）")
ax1.yaxis.grid(True, color=GRID, lw=0.8); ax1.set_axisbelow(True)
ax1.set_title("(a) 変化には床がある", fontsize=9.5, loc="left", color=INK)

# ---- 下：EM がゆっくりのとき ----
r = 0.95
t2 = np.arange(0, 61)
dist = 1.0 * r ** t2                 # 収束先までの距離
step = dist * (1 - r)                # 1 回あたりの変化
eps2 = 0.01
ax2.plot(t2, dist, color=BLUE, lw=2)
ax2.plot(t2, step, color=ORANGE, lw=2, ls=(0, (4, 2)))
ax2.axhline(eps2, color=MUTED, lw=1, ls="--")
ax2.text(60.5, eps2 * 1.1, "しきい値", ha="right", va="bottom", fontsize=7.5, color=MUTED)
cross = int(np.argmax(step < eps2))
ax2.axvline(t2[cross], color=MUTED, lw=0.8, ls=":")
ax2.annotate(f"ここで止まると、収束先まではまだしきい値の約 {int(round(dist[cross] / eps2))} 倍",
             (t2[cross], dist[cross]), xytext=(t2[cross] + 3, 0.75), fontsize=7.5, color=INK,
             arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.8))
ax2.text(1.5, 1.2, "収束先までの距離", color=INK, fontsize=7.5)
ax2.text(1.5, 0.062, "1 回あたりの変化", color=INK, fontsize=7.5)
ax2.set_yscale("log")
ax2.set_ylim(0.003, 3)
ax2.set_xlim(0, 61)
ax2.set_xlabel("EM の回数")
ax2.set_ylabel("大きさ（対数目盛）")
ax2.yaxis.grid(True, color=GRID, lw=0.8); ax2.set_axisbelow(True)
ax2.set_title(f"(b) EM がゆっくりのとき（1 回で残りの {int((1 - r) * 100)}% だけ進む）", fontsize=9.5, loc="left", color=INK)

fig.tight_layout(h_pad=2.0)
fig.savefig(out, facecolor="white")
print("saved", out, "first", t[first], "three", t[three], "cross", t2[cross])
