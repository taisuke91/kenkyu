# varying_p_ordered の結果（summary.mat）から、ノート用の図を 2 つ作る
#   python3 docs_build/varying_p_analysis/make_figures.py outputs/varying_p_ordered_20261027_0804/summary.mat
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio

S = sio.loadmat(sys.argv[1], squeeze_me=True, struct_as_record=False)["S"]
out = os.path.dirname(os.path.abspath(__file__))
ps = np.asarray(S.x, float)

# export_sim_results.m と同じ色とマーカー（手法ごとに固定）
style = {
    "MMGN":  ("MMGN",      "#2a78d6", "o"),
    "Trace": ("TraceNorm", "#eb6834", "s"),
    "Max":   ("MaxNorm",   "#1baf7a", "^"),
    "EB1":   ("EB1",       "#eda100", "D"),
    "EB2":   ("EB2",       "#e87ba4", "v"),
}
ink, ink2, grid = "#0b0b0b", "#52514e", "#e4e3df"


def raw(m, key):
    return np.asarray(getattr(getattr(S, m), key).raw, float)


def axes_style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(ink2)
    ax.tick_params(colors=ink2, labelsize=9)
    ax.grid(True, color=grid, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.set_xticks(ps)


def label_end(ax, x, y, text, color_dy=0.0):
    ax.annotate(text, (x, y), xytext=(8, color_dy), textcoords="offset points",
                va="center", fontsize=9, color=ink)


# 図 1：1 回ごとの計算時間（点）と平均（線）。縦軸は対数
fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=200)
rng = np.random.default_rng(0)
dy = {"MMGN": 6, "Trace": -6}
for m in ["MMGN", "Trace", "Max", "EB1", "EB2"]:
    name, col, mk = style[m]
    t = raw(m, "time")
    for i, p in enumerate(ps):
        xj = p + rng.uniform(-18, 18, t.shape[1])
        ax.scatter(xj, t[i], s=14, color=col, alpha=0.45, linewidths=0, zorder=2)
    mean = t.mean(axis=1)
    ax.plot(ps, mean, color=col, linewidth=2, marker=mk, markersize=6,
            markeredgecolor="white", markeredgewidth=1.2, zorder=3)
    label_end(ax, ps[-1] + 20, mean[-1], name, dy.get(m, 0))
ax.set_yscale("log")
ax.set_xlim(150, 1140)
ax.set_xlabel("p (rows)", color=ink2)
ax.set_ylabel("Time per replication [s] (log scale)", color=ink2)
axes_style(ax)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_time_spread.png"))
plt.close(fig)

# 図 2：観測セルと未観測セルの Hellinger 距離の比（観測 / 未観測）
fig, ax = plt.subplots(figsize=(7.2, 3.6), dpi=200)
dy = {"MMGN": -8, "Max": 6, "Trace": 4}
for m in ["MMGN", "Trace", "Max", "EB1", "EB2"]:
    name, col, mk = style[m]
    a = raw(m, "hellinger").mean(axis=1)
    u = raw(m, "hellinger_unobs").mean(axis=1)
    obs = 2 * a - u   # 観測の割合が 0.5 ちょうどなので、全セルの平均 = (観測 + 未観測)/2
    r = obs / u
    ax.plot(ps, r, color=col, linewidth=2, marker=mk, markersize=6,
            markeredgecolor="white", markeredgewidth=1.2, zorder=3)
    label_end(ax, ps[-1] + 20, r[-1], name, dy.get(m, 0))
ax.hlines(1.0, 150, 1010, color=ink2, linewidth=1, linestyles=(0, (4, 3)), zorder=1)  # 名前と重ならないよう p=1000 で止める
ax.set_xlim(150, 1140)
ax.set_ylim(0.7, 2.1)
ax.set_xlabel("p (rows)", color=ink2)
ax.set_ylabel("Hellinger: observed / unobserved", color=ink2)
axes_style(ax)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_obs_unobs_ratio.png"))
plt.close(fig)
print("saved to", out)
