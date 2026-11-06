"""MovieLens 順序版の結果 CSV から、TraceNorm の不調を数値で分析する。
使い方: python3 -I analyze_tracenorm.py <結果フォルダ>
"""
import sys, csv
import numpy as np
from scipy.stats import norm
from scipy.optimize import minimize

d = sys.argv[1]

def read(name):
  with open(f"{d}/{name}") as fh:
    rows = list(csv.reader(fh))
  return rows[0], rows[1:]

# 実際の頻度（テスト）
_, rows = read("table_rating_distribution.csv")
pi = np.array([float(x) for x in rows[0][1:]])
H = -np.sum(pi * np.log(pi))
print(f"[0] 出現率だけの予測の交差エントロピー = {H:.4f}")
cum_true = np.cumsum(pi)[:4]

# θ
_, rows = read("table_theta.csv")
theta = {r[0]: np.array([float(x) for x in r[1:]]) for r in rows}

# 予測確率の平均（真の評価ごと）
def meanprob(m):
  _, rows = read(f"meanprob_by_true_{m}.csv")
  return np.array([[float(x) for x in r[1:]] for r in rows])

# 実際の CE（真の評価ごと）
_, rows = read("table_CE_by_true_rating.csv")
ce_true = {r[0]: np.array([float(x) for x in r[1:]]) for r in rows}

# ---------------------------------------------------------------
# [1] θ が想定している潜在変数の広がり τ（= sqrt(σ^2 + Var M)）
#     θ_c = μ + τ z_c を、z_c = Φ^{-1}(累積頻度) に当てはめる
# ---------------------------------------------------------------
print("\n[1] θ と累積確率から読む、潜在変数の広がり τ = sqrt(1 + sd(M)^2)")
_, rows = read("table_rating_distribution.csv")
meanp = {r[0].replace("_meanprob", ""): np.array([float(x) for x in r[1:]])
         for r in rows if r[0].endswith("_meanprob")}
for m in ["MaxNorm", "TraceNorm", "MMGN"]:
  th = theta[m]
  # (a) 実際の頻度に合わせるのに必要な τ
  z = norm.ppf(cum_true)
  A = np.c_[np.ones(4), z]
  mu_a, tau_a = np.linalg.lstsq(A, th, rcond=None)[0]
  # (b) 予測確率の平均から読む、実際の τ
  zc = norm.ppf(np.cumsum(meanp[m])[:4])
  A = np.c_[np.ones(4), zc]
  mu_b, tau_b = np.linalg.lstsq(A, th, rcond=None)[0]
  sd_a = np.sqrt(max(tau_a**2 - 1, 0)); sd_b = np.sqrt(max(tau_b**2 - 1, 0))
  print(f"  {m:9s} θ幅={th[3]-th[0]:.2f}  必要な τ={tau_a:.2f} (sd(M)={sd_a:.2f})"
        f"  実際の τ={tau_b:.2f} (sd(M)={sd_b:.2f})  逐次の傾き(a)="
        + ", ".join(f"{(th[i+1]-th[i])/(z[i+1]-z[i]):.2f}" for i in range(3)))

# ---------------------------------------------------------------
# [2] Accuracy の差の内訳
# ---------------------------------------------------------------
print("\n[2] 正解数（真の評価ごと）")
def conf(m):
  _, rows = read(f"confusion_{m}.csv")
  return np.array([[int(x) for x in r[1:]] for r in rows])
N = conf("MMGN").sum()
for m in ["MaxNorm", "TraceNorm", "MMGN", "EB2"]:
  C = conf(m)
  diag = np.diag(C)
  print(f"  {m:9s} 正解 {diag}  計 {diag.sum()}  acc={diag.sum()/N:.4f}"
        f"  '5'と予測した割合={C[:,4].sum()/N:.3f}")
dT = np.diag(conf("TraceNorm")) - np.diag(conf("MMGN"))
print(f"  TraceNorm − MMGN = {dT}  計 {dT.sum()}  ({dT.sum()/N:+.4f})")

# ---------------------------------------------------------------
# [3] 真の評価ごとに M ~ N(μ_y, s_y^2) と近似して、
#     (a) 実際の CE を再現できるか確認し、(b) θ だけを推定し直したときの値を見積もる
# ---------------------------------------------------------------
gh_x, gh_w = np.polynomial.hermite_e.hermegauss(80)
gh_w = gh_w / gh_w.sum()

def cellprob(mvals, th):
  t = np.r_[-np.inf, th, np.inf]
  F = norm.cdf(t[None, :] - mvals[:, None])
  return np.clip(np.diff(F, axis=1), 1e-300, None)    # len(m) × 5

def fit_groups(m):
  P = meanprob(m); th = theta[m]
  mus, sds = [], []
  for y in range(5):
    zc = norm.ppf(np.cumsum(P[y])[:4])
    A = np.c_[np.ones(4), zc]
    mu, tau = np.linalg.lstsq(A, th, rcond=None)[0]
    mus.append(mu); sds.append(np.sqrt(max(tau**2 - 1, 1e-6)))
  return np.array(mus), np.array(sds)

def evaluate(mus, sds, th):
  ce = np.zeros(5); acc = np.zeros(5); mp = np.zeros((5, 5))
  for y in range(5):
    mv = mus[y] + sds[y] * gh_x
    P = cellprob(mv, th)
    ce[y] = -np.sum(gh_w * np.log(P[:, y]))
    acc[y] = np.sum(gh_w * (P.argmax(1) == y))
    mp[y] = gh_w @ P
  return ce, acc, mp

def refit_theta(mus, sds, th0):
  def negll(v):
    th = np.cumsum(np.r_[v[0], np.exp(v[1:])])
    ce, _, _ = evaluate(mus, sds, th)
    return np.sum(pi * ce)
  v0 = np.r_[th0[0], np.log(np.diff(th0))]
  r = minimize(negll, v0, method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-9, maxiter=4000))
  return np.cumsum(np.r_[r.x[0], np.exp(r.x[1:])])

def ece_cum(mus, sds, th):
  # 真の評価ごとの平均だけから作る「全体の符号つきずれ」（ECE の下限の目安）
  _, _, mp = evaluate(mus, sds, th)
  pred_cum = (pi @ mp).cumsum()[:4]
  return pred_cum - cum_true

print("\n[3] 真の評価ごとの正規近似")
for m in ["MaxNorm", "MMGN", "TraceNorm"]:
  mus, sds = fit_groups(m)
  ce, acc, _ = evaluate(mus, sds, theta[m])
  print(f"  {m:9s} μ_y={np.round(mus,2)}  s_y={np.round(sds,2)}")
  print(f"            近似の CE(真の評価ごと)={np.round(ce,2)}  実際={np.round(ce_true[m],2)}")
  print(f"            近似の CE 全体={np.sum(pi*ce):.4f}  近似の acc={np.sum(pi*acc):.4f}")
  th_new = refit_theta(mus, sds, theta[m])
  ce2, acc2, _ = evaluate(mus, sds, th_new)
  print(f"            θ を推定し直す: θ={np.round(th_new,2)} (幅 {th_new[3]-th_new[0]:.2f})"
        f"  CE={np.sum(pi*ce2):.4f}  acc={np.sum(pi*acc2):.4f}"
        f"  ずれ(前)={np.round(ece_cum(mus,sds,theta[m]),3)}"
        f"  ずれ(後)={np.round(ece_cum(mus,sds,th_new),3)}")
  sep = (mus[4] - mus[0]) / np.sqrt(1 + np.mean(sds**2))
  print(f"            判別力 (μ5−μ1)/sqrt(1+平均s^2) = {sep:.2f}")
