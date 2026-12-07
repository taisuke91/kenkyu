# SCALE_INVARIANCE_NOTE 用の図
#   python3 docs_build/scale_note/make_figures.py
# 図 1：スケールを c 倍しても各カテゴリの確率が変わらないことの模式図（MovieLens の評価分布を使用）
# 図 2：固定する値が実現できるかどうかの数直線（MovieLens の保存結果 outputs/movie_ordered20261116_1038 の θ）
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

out = os.path.dirname(os.path.abspath(__file__))
blue, orange, ink, ink2, grid = "#2a78d6", "#eb6834", "#0b0b0b", "#52514e", "#e4e3df"
cat_colors = ["#c9d9f2", "#9dbbe8", "#6f9bdc", "#4a7fcc", "#2a5fa8"]


def clean(ax):
  for s in ("top", "right", "left"):
    ax.spines[s].set_visible(False)
  ax.spines["bottom"].set_color(ink2)
  ax.tick_params(colors=ink2, labelsize=8)
  ax.set_yticks([])


# ---------- 図 1 ----------
probs = np.array([0.0592287, 0.113124, 0.270367, 0.344363, 0.212916])  # MovieLens テストの評価分布
F = np.cumsum(probs)[:4]
qF = norm.ppf(F)
sd1 = 0.941 / (qF[1] - qF[0])        # θ_2 - θ_1 = 0.941（保存結果の EB2）になる標準偏差
mu1 = -sd1 * qF[0]                   # θ_1 = 0 になる平均
x = np.linspace(-4, 12, 1200)

fig, axes = plt.subplots(2, 1, figsize=(6.6, 4.2), dpi=200, sharex=True)
for ax, c in zip(axes, [1.0, 1.6]):
  mu, sd = c * mu1, c * sd1
  th = np.r_[-np.inf, mu + sd * qF, np.inf]
  dens = norm.pdf(x, mu, sd)
  for j in range(5):
    m = (x > th[j]) & (x <= th[j + 1])
    ax.fill_between(x[m], 0, dens[m], color=cat_colors[j], linewidth=0)
    xm = np.clip(mu + sd * norm.ppf((np.r_[0, F][j] + np.r_[F, 1][j]) / 2), -3.5, 11.5)
    ax.text(xm, norm.pdf(xm, mu, sd) * 0.45, f"Y={j+1}\n{probs[j]:.2f}", ha="center", va="center",
            fontsize=6.5, color=ink if j < 3 else "white")
  ax.plot(x, dens, color=ink2, linewidth=1)
  for j in range(1, 5):
    ax.axvline(th[j], color=ink, linewidth=0.8, linestyle="--")
    # 隣どうしのラベルが重ならないように、高さを交互にずらす
    ax.text(th[j], dens.max() * (1.04 if j % 2 else 1.16), rf"$\theta_{j}$={th[j]:.2f}", ha="center", fontsize=7,
            color=ink, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
  var_txt = r"$\Sigma_{jj}+1$" if c == 1 else r"$c^2(\Sigma_{jj}+1)$"
  ax.set_title(f"(a) c = 1" if c == 1 else f"(b) c = 1.6  (all thresholds and the mean x 1.6)",
               fontsize=8.5, loc="left", color=ink)
  ax.text(11.8, dens.max() * 0.75, f"mean = {mu:.2f}\n" + var_txt + f" = {sd**2:.2f}",
          ha="right", fontsize=7.5, color=ink2)
  ax.set_ylim(0, dens.max() * 1.3)
  clean(ax)
axes[1].set_xlabel(r"latent $Z_{ij} = M_{ij} + \varepsilon_{ij}$  (one column j, marginal)", fontsize=8, color=ink2)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_scale_invariance.png"))
plt.close(fig)


# ---------- 図 2 ----------
# MovieLens：EB1 の |θ_1| と EB2 の θ_2 - θ_1
rows = [
  dict(title=r"EB1 : $|\theta_1|$  (sign is fixed: $\theta_1<0$)", lo=abs(qF[0]), em=2.55943, xmax=4.0,
       marks=[(1.0, "idea " + r"$\theta_1=-1$", orange, "x"), (2 * abs(qF[0]), r"proposed $2|\Phi^{-1}(F_1)|$" + f"\n{2*abs(qF[0]):.2f}", blue, "*")]),
  dict(title=r"EB2 : $\theta_2-\theta_1$  ($\theta_1=0$ already fixed)", lo=qF[1] - qF[0], em=0.941091, xmax=1.6,
       marks=[(1.0, r"proposed $\theta_2=1$", blue, "*")]),
]
fig, axes = plt.subplots(2, 1, figsize=(6.6, 2.9), dpi=200)
for ax, r in zip(axes, rows):
  ax.axvspan(0, r["lo"], color=orange, alpha=0.18, linewidth=0)
  ax.axvspan(r["lo"], r["em"], color=grid, alpha=0.9, linewidth=0)
  ax.axvspan(r["em"], r["xmax"], color=blue, alpha=0.14, linewidth=0)
  ax.text(r["lo"] / 2, 0.80, "impossible\n" + r"(needs $\Sigma_{jj}<0$)", ha="center", va="center", fontsize=6.5, color=ink)
  ax.text((r["lo"] + r["em"]) / 2, 0.80, "depends on\n" + r"$\lambda_{\min}(\Sigma)$", ha="center", va="center",
          fontsize=6.5, color=ink)
  ax.text((r["em"] + r["xmax"]) / 2, 0.80, "always possible\n" + r"($c\geq 1$)", ha="center", va="center",
          fontsize=6.5, color=ink)
  ax.plot([r["em"]], [0.35], marker="o", color=ink2, markersize=5)
  ax.text(r["em"], 0.12, f"current EM\n{r['em']:.2f}", ha="center", va="center", fontsize=6.3, color=ink2)
  for v, lab, col, mk in r["marks"]:
    ax.plot([v], [0.35], marker=mk, color=col, markersize=8 if mk == "*" else 6, mew=1.6)
    ax.text(v, 0.12 if abs(v - r["em"]) > 0.12 * r["xmax"] else 0.58, lab, ha="center", va="center",
            fontsize=6.3, color=col)
  ax.set_xlim(0, r["xmax"])
  ax.set_ylim(0, 1)
  ax.set_title(r["title"], fontsize=8.5, loc="left", color=ink)
  clean(ax)
fig.tight_layout()
fig.savefig(os.path.join(out, "fig_feasible_scale.png"))
plt.close(fig)
print("saved:", out)
