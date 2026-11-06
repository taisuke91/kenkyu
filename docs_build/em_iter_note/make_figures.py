# EB_EM_ITER_NOTE 用の模式図（データは使わない）
#   python3 docs_build/em_iter_note/make_figures.py
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

out = os.path.dirname(os.path.abspath(__file__))
blue, orange, ink, ink2, grid = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df"


def clean(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(ink2)
    ax.tick_params(colors=ink2, labelsize=8)
    ax.grid(True, color=grid, linewidth=0.6)
    ax.set_axisbelow(True)


# 図 1：学習データの対数尤度（単調に増える）と検証データの対数尤度（山がある）
t = np.arange(0, 41)
train = -1.25 + 0.95 * (1 - np.exp(-t / 9.0))                 # 単調に増える
val = -1.42 + 0.12 * (1 - np.exp(-t / 3.0)) - 0.006 * t     # 上がってから下がる
t_best = int(np.argmax(val))
patience = 5

fig, ax = plt.subplots(figsize=(6.4, 3.4), dpi=200)
ax.axvspan(t_best, t_best + patience, color=grid, alpha=0.6, linewidth=0)
h_tr, = ax.plot(t, train, color=blue, linewidth=2, marker="o", markersize=3)
h_va, = ax.plot(t, val, color=orange, linewidth=2, marker="s", markersize=3)
ax.axvline(t_best, color=ink2, linewidth=1, linestyle="--")
ax.text(t[-1] + 0.6, train[-1], "training data\n(goes up every time)", color=ink, fontsize=8, va="center")
ax.text(t[-1] + 0.6, val[-1], "validation data", color=ink, fontsize=8, va="center")
ax.annotate("T* (best on validation)", (t_best, val[t_best]), xytext=(t_best + 8, val[t_best] - 0.22),
            fontsize=8, color=ink, arrowprops=dict(arrowstyle="-", color=ink2, linewidth=0.8))
ax.text(t_best + patience / 2 + 0.5, -0.17, f"wait {patience} more\n(patience)", fontsize=7, color=ink2,
        ha="center", va="top")
clean(ax)
ax.set_xlim(0, 40)
ax.set_ylim(-1.7, -0.1)
ax.set_xlabel("number of EM iterations", fontsize=9, color=ink)
ax.set_ylabel("log-likelihood per entry", fontsize=9, color=ink)
ax.set_title("Schematic (not real data)", fontsize=9, color=ink2, loc="left")
ax.legend([h_tr, h_va], ["training", "validation"], loc="center right", fontsize=8, frameon=False)
fig.subplots_adjust(left=0.11, right=0.78, bottom=0.15, top=0.9)
fig.savefig(os.path.join(out, "fig_early_stopping.png"))
plt.close(fig)
print("saved:", os.path.join(out, "fig_early_stopping.png"))
