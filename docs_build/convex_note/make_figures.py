# CONVEX_THETA_NOTE 用の説明図を 3 つ作る（データは使わない、模式図）
#   python3 docs_build/convex_note/make_figures.py
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, Polygon, Rectangle

out = os.path.dirname(os.path.abspath(__file__))
blue, orange, ink, ink2, grid = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df"


def clean(ax, equal=False):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(ink2)
    ax.tick_params(colors=ink2, labelsize=8)
    if equal:
        ax.set_aspect("equal")


# 図 1：凸な関数・凸でない関数、凸な集合・凸でない集合
fig, axs = plt.subplots(1, 4, figsize=(11, 2.9), dpi=200)
x = np.linspace(-1.8, 1.8, 400)

ax = axs[0]
f = x**2
ax.plot(x, f, color=blue, lw=2)
a, b = -1.4, 1.0
ax.plot([a, b], [a**2, b**2], color=orange, lw=1.5, ls="--")
ax.plot([a, b], [a**2, b**2], "o", color=orange, ms=5)
ax.set_title("(a) convex function", fontsize=10, color=ink)
ax.set_ylim(-0.2, 3.3)
clean(ax)

ax = axs[1]
f = (x**2 - 1)**2
ax.plot(x, f, color=blue, lw=2)
ax.plot([-1, 1], [0, 0], color=orange, lw=1.5, ls="--")
ax.plot([-1, 1], [0, 0], "o", color=orange, ms=5)
ax.plot([0], [1], "x", color=ink, ms=7, mew=2)
ax.annotate("midpoint\nabove chord", (0, 1), xytext=(0.35, 1.9), fontsize=8, color=ink,
            arrowprops=dict(arrowstyle="-", color=ink2, lw=0.8))
ax.set_title("(b) non-convex function", fontsize=10, color=ink)
ax.set_ylim(-0.2, 3.3)
clean(ax)

ax = axs[2]
ax.add_patch(Circle((0, 0), 1.0, fc=blue, alpha=0.15, ec=blue, lw=1.5))
p, q = (-0.6, -0.5), (0.7, 0.4)
ax.plot([p[0], q[0]], [p[1], q[1]], color=orange, lw=1.5, ls="--")
ax.plot([p[0], q[0]], [p[1], q[1]], "o", color=orange, ms=5)
ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.4, 1.4)
ax.set_title("(c) convex set", fontsize=10, color=ink)
clean(ax, equal=True)

ax = axs[3]
w = 0.35
ax.add_patch(Rectangle((-1.1, -w/2), 2.2, w, fc=blue, alpha=0.15, ec="none"))
ax.add_patch(Rectangle((-w/2, -1.1), w, 2.2, fc=blue, alpha=0.15, ec="none"))
outline = np.array([[-1.1, -w/2], [-w/2, -w/2], [-w/2, -1.1], [w/2, -1.1], [w/2, -w/2], [1.1, -w/2],
                    [1.1, w/2], [w/2, w/2], [w/2, 1.1], [-w/2, 1.1], [-w/2, w/2], [-1.1, w/2]])
ax.add_patch(Polygon(outline, closed=True, fc="none", ec=blue, lw=1.5))
p, q = (0.9, 0.0), (0.0, 0.9)
ax.plot([p[0], q[0]], [p[1], q[1]], color=orange, lw=1.5, ls="--")
ax.plot([p[0], q[0]], [p[1], q[1]], "o", color=orange, ms=5)
ax.plot([0.45], [0.45], "x", color=ink, ms=7, mew=2)
ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.4, 1.4)
ax.set_title("(d) non-convex set", fontsize=10, color=ink)
clean(ax, equal=True)

fig.tight_layout()
fig.savefig(os.path.join(out, "fig_convex_basic.png"))
plt.close(fig)

# 図 2：ランク 1 以下の集合（十字）と、核ノルムの球（ひし形）。2×2 の対角行列 diag(s1, s2) で描く
fig, ax = plt.subplots(figsize=(4.6, 4.2), dpi=200)
diamond = np.array([[1, 0], [0, 1], [-1, 0], [0, -1]])
ax.add_patch(Polygon(diamond, closed=True, fc=blue, alpha=0.15, ec=blue, lw=1.8))
ax.plot([-1, 1], [0, 0], color=orange, lw=3.5, solid_capstyle="butt")
ax.plot([0, 0], [-1, 1], color=orange, lw=3.5, solid_capstyle="butt")
ax.plot([1, 0], [0, 1], "o", color=ink, ms=6)
ax.plot([0.5], [0.5], "x", color=ink, ms=8, mew=2)
ax.annotate("A = diag(1, 0)\nrank 1", (1, 0), xytext=(1.08, -0.45), fontsize=8, color=ink)
ax.annotate("B = diag(0, 1)\nrank 1", (0, 1), xytext=(0.12, 1.12), fontsize=8, color=ink)
ax.annotate("(A+B)/2 = diag(0.5, 0.5)\nrank 2", (0.5, 0.5), xytext=(0.62, 0.72), fontsize=8, color=ink,
            arrowprops=dict(arrowstyle="-", color=ink2, lw=0.8))
ax.text(-1.55, -1.38, "orange: rank <= 1 (|s| <= 1), not convex\n"
        "blue: nuclear norm |s1|+|s2| <= 1, convex", fontsize=8, color=ink2)
ax.set_xlim(-1.6, 1.9); ax.set_ylim(-1.5, 1.5)
ax.set_xlabel("s1 (first diagonal entry)", color=ink2, fontsize=9)
ax.set_ylabel("s2 (second diagonal entry)", color=ink2, fontsize=9)
ax.axhline(0, color=grid, lw=0.6, zorder=0); ax.axvline(0, color=grid, lw=0.6, zorder=0)
clean(ax, equal=True)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_rank_relax.png"))
plt.close(fig)

# 図 3：g(u, v) = (uv - 1)^2 の等高線。f(m) = (m - 1)^2 は m について凸だが、m = uv と分けると凸でない
fig, ax = plt.subplots(figsize=(4.8, 4.3), dpi=200)
u = np.linspace(-2, 2, 401)
U, V = np.meshgrid(u, u)
G = (U * V - 1)**2
levels = [0.05, 0.25, 0.6, 1.0, 2.0, 4.0, 8.0]
cs = ax.contour(U, V, G, levels=levels, colors=[ink2], linewidths=0.7)
ax.clabel(cs, fontsize=6, fmt="%g")
uu = np.linspace(0.5, 2, 200)
ax.plot(uu, 1/uu, color=blue, lw=2)
ax.plot(-uu, -1/uu, color=blue, lw=2)
ax.plot([1, -1], [1, -1], "o", color=blue, ms=6)
ax.plot([-1, 1], [-1, 1], color=orange, lw=1.5, ls="--")
ax.plot([0], [0], "x", color=orange, ms=9, mew=2.2)
box = dict(fc="white", ec="none", alpha=0.9, pad=1.5)   # 等高線の数字と重ならないよう白い背景
ax.annotate("(1, 1): g = 0", (1, 1), xytext=(1.08, 1.3), fontsize=8, color=ink, bbox=box)
ax.annotate("(-1, -1): g = 0", (-1, -1), xytext=(-1.95, -1.45), fontsize=8, color=ink, bbox=box)
ax.annotate("(0, 0): g = 1\nsaddle point", (0, 0), xytext=(0.25, -0.75), fontsize=8, color=ink, bbox=box,
            arrowprops=dict(arrowstyle="-", color=ink2, lw=0.8))
ax.set_title("blue curve: uv = 1 (minimum, g = 0)", fontsize=9, color=ink2)
ax.set_xlabel("u", color=ink2); ax.set_ylabel("v", color=ink2)
clean(ax, equal=True)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_uv_saddle.png"))
plt.close(fig)
print("saved to", out)
