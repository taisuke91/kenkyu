"""TRACENORM_MOVIELENS_NOTE の図 1 を作る（結果 CSV だけを使う）。
使い方: python3 -E make_figure.py <結果フォルダ> <出力 PNG>
"""
import sys, csv
import numpy as np
from scipy.stats import norm
from scipy.optimize import minimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d, out = sys.argv[1], sys.argv[2]

def read(name):
  with open(f"{d}/{name}") as fh:
    rows = list(csv.reader(fh))
  return rows[1:]

rows = read("table_rating_distribution.csv")
pi = np.array([float(x) for x in rows[0][1:]])
meanp = np.array([float(x) for x in [r for r in rows if r[0] == "TraceNorm_meanprob"][0][1:]])
th = np.array([float(x) for x in [r for r in read("table_theta.csv") if r[0] == "TraceNorm"][0][1:]])
P = np.array([[float(x) for x in r[1:]] for r in read("meanprob_by_true_TraceNorm.csv")])

# θ_c = μ + τ z_c の当てはめ（(a) 実際の頻度に合わせるのに必要な広がり、(b) 予測から読む実際の広がり）
def fit(cum):
  A = np.c_[np.ones(4), norm.ppf(cum[:4])]
  return np.linalg.lstsq(A, th, rcond=None)[0]
mu_a, tau_a = fit(np.cumsum(pi))
mu_b, tau_b = fit(np.cumsum(meanp))

# 真の評価ごとの正規近似で、θ だけを推定し直したときの予測分布を見積もる
gx, gw = np.polynomial.hermite_e.hermegauss(80)
gw = gw / gw.sum()
mus, sds = [], []
for y in range(5):
  m, t = fit(np.cumsum(P[y]))
  mus.append(m); sds.append(np.sqrt(max(t**2 - 1, 1e-6)))

def probs(theta):
  t = np.r_[-np.inf, theta, np.inf]
  out = np.zeros((5, 5))
  for y in range(5):
    mv = mus[y] + sds[y] * gx
    F = norm.cdf(t[None, :] - mv[:, None])
    out[y] = gw @ np.clip(np.diff(F, axis=1), 1e-300, None)
  return out

def negll(v):
  # 最尤推定なので「確率の平均の対数」ではなく「対数の平均」を使う
  theta = np.cumsum(np.r_[v[0], np.exp(v[1:])])
  t = np.r_[-np.inf, theta, np.inf]
  ce = 0.0
  for y in range(5):
    mv = mus[y] + sds[y] * gx
    p = norm.cdf(t[y+1] - mv) - norm.cdf(t[y] - mv)
    ce -= pi[y] * np.sum(gw * np.log(np.clip(p, 1e-300, None)))
  return ce
r = minimize(negll, np.r_[th[0], np.log(np.diff(th))], method="Nelder-Mead",
             options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
th_new = np.cumsum(np.r_[r.x[0], np.exp(r.x[1:])])
p_new = pi @ probs(th_new)
print("mu_a, tau_a =", mu_a, tau_a, " mu_b, tau_b =", mu_b, tau_b)
print("theta_new =", th_new, " p_new =", p_new)

# ---------------- 図 ----------------
plt.rcParams.update({
  "font.family": "Hiragino Sans", "font.size": 9,
  "axes.spines.top": False, "axes.spines.right": False,
  "axes.edgecolor": "#8a8984", "axes.labelcolor": "#0b0b0b",
  "xtick.color": "#52514e", "ytick.color": "#52514e",
})
ORANGE, BLUE, INK, MUTED, GRID = "#eb6834", "#2a78d6", "#0b0b0b", "#52514e", "#e4e3df"

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.3), dpi=220,
                               gridspec_kw=dict(width_ratios=[1.25, 1]))

# 左：潜在変数の軸
x = np.linspace(-7, 7, 800)
ya = norm.pdf(x, mu_a, tau_a); yb = norm.pdf(x, mu_b, tau_b)
ax1.plot(x, ya, color=BLUE, lw=2, ls=(0, (4, 2)), label=f"θ が前提にしている広がり（τ ≈ {tau_a:.2f}）")
ax1.plot(x, yb, color=ORANGE, lw=2, label=f"実際の M＋ノイズ（τ ≈ {tau_b:.2f}）")
ax1.fill_between(x, 0, yb, where=x < th[0], color=ORANGE, alpha=0.35, lw=0)
ax1.fill_between(x, 0, yb, where=x > th[3], color=ORANGE, alpha=0.35, lw=0)
ymax = yb.max() * 1.18
for i, t in enumerate(th):
  ax1.plot([t, t], [0, ymax * 0.80], color=MUTED, lw=1, ls=":")
  ax1.text(t, ymax * 0.83, f"θ{i+1}", ha="center", va="bottom", color=MUTED, fontsize=8)
for c, xc in zip(range(1, 6), [-5.2, (th[0]+th[1])/2, (th[1]+th[2])/2, (th[2]+th[3])/2, 4.6]):
  ax1.text(xc, ymax * 0.97, f"{c}", ha="center", color=INK, fontsize=9, fontweight="bold")
ax1.set_ylim(0, ymax * 1.12)
ax1.set_xlim(-7, 7)
ax1.set_yticks([])
ax1.set_xlabel("潜在変数（M＋ノイズ）の値")
ax1.set_title("TraceNorm の θ と M の広がりのずれ", fontsize=9.5, color=INK, loc="left")
ax1.legend(loc="upper left", bbox_to_anchor=(0.0, -0.22), frameon=False, fontsize=7.5)

# 右：評価の分布
cats = np.arange(1, 6); w = 0.26
ax2.bar(cats - w - 0.02, pi, w, color="#8a8984", label="実際の頻度（テスト）")
ax2.bar(cats, meanp, w, color=ORANGE, label="TraceNorm（今）")
ax2.bar(cats + w + 0.02, p_new, w, facecolor="white", edgecolor=BLUE, hatch="////", lw=1.2,
        label="θ を推定し直した見込み")
ax2.set_xticks(cats)
ax2.set_xlabel("評価")
ax2.set_ylabel("割合 / 予測確率の平均")
ax2.yaxis.grid(True, color=GRID, lw=0.8); ax2.set_axisbelow(True)
ax2.set_title("評価の分布", fontsize=9.5, color=INK, loc="left")
ax2.legend(frameon=False, fontsize=7.5, loc="upper left", bbox_to_anchor=(0.0, -0.22))
ax2.set_ylim(0, 0.62)

fig.tight_layout(w_pad=2.0)
fig.savefig(out, facecolor="white")
print("saved", out)
