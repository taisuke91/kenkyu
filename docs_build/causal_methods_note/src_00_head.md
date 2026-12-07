---
title: "因果パネルの全手法のコード解説"
subtitle: "Naive から EB まで 1 行ずつ読む：何を計算しているか、プラセボ検査の表の数字がどう出てくるか"
date: "2026-12-04"
header-includes: |
  ```{=latex}
  \usepackage{etoolbox}
  \AtBeginEnvironment{longtable}{\small}
  \usepackage{needspace}
  \usepackage{fvextra}
  \DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,breakanywhere,fontsize=\small,commandchars=\\\{\}}
  \newcommand{\codelabel}[1]{\par\needspace{4\baselineskip}\smallskip\noindent{\footnotesize\ttfamily\detokenize{#1}}\par\nopagebreak}
  ```
---

\newpage

# 0. まとめ

> **要点**
>
> - **対象。** `causal_methods.m` が呼ぶ全手法です。貼ってもらった表の 12 手法（Naive, DiD, DiDprobit, MCNNM, MMGN, TraceNorm, MaxNorm, `MMGN_FE`, `TraceNorm_FE`, `MaxNorm_FE`, EB1, EB2）に加えて、今回の表には出ない共変量つきの DiDX・DiDprobitX・EB3 と、EB の信用区間を作る `EB_ATT_draws` も読みます。中で呼ばれる下請けの関数（`fe_design`, `fe_probit`, `obj_1bit`, `spgSolver` など）も含めて、約 1,900 行です。
> - **手法は 3 つの型に分かれます**（§1.5）。（a）0/1 をそのまま数として二乗誤差であてはめる**線形**の型（Naive, DiD, MCNNM）。（b）$\Pr(Y=1)=\Phi(M/\sigma)$ の潜在指標 $M$ を推定する **probit** の型（DiDprobit, MMGN, TraceNorm, MaxNorm, `*_FE`）。（c）行ごとの潜在ベクトルに正規分布の事前分布をおく**経験ベイズ**の型（EB1, EB2, EB3）。
> - **probit の型の違いは「$M$ にどんな形を許すか」です。** DiDprobit は $a_i+b_t$ だけ、MMGN・TraceNorm・MaxNorm は低ランクの $L$ だけ（それぞれランク・核ノルム・max ノルムで制限）、`*_FE` は $L+a_i+b_t$ です。ランクは、観測の 20% を取り分けて、そこでの対数尤度が最大になるものを選びます（§1.6）。
> - **EB はランクを選ばず、列（週）どうしの共分散 $\Sigma$（31 × 31）をデータから推定します**（§15）。モンテカルロ EM で $\Sigma$ を学び、予測は「観測が与えられたときの $\Phi(m_{it})$ の事後平均」です。EB1 は事前平均が 0 なので、どのセルも事前には $\Pr(Y=1)=0.5$ になります。1 の割合が 0.16 のこのデータでは、これが EB1 の予測の高すぎ（bias $-0.042$、ECE 0.16）の原因です（§16.3）。
> - **表の読み方**（§20）。Naive の行は表の数字だけで説明でき、プラセボ検査では一般に $\lvert\text{bias}\rvert\le\text{ECE}$ です。DiD と MCNNM の log loss が大きいのは、予測をちょうど 0 にクリップするためと考えられます。`MMGN_FE` と `TraceNorm_FE` はどちらもランク 0 を選んでいて、中身は「リッジ $\lambda=1$ の probit DiD」です。DiDprobit（$\lambda=0.01$）との log loss の差（0.53 と 0.72）は、この $\lambda$ の違いで説明できます（§20.5）。
> - **読んでいて気づいた点**（§21）。いちばん大きいのは、MCNNM・MMGN・TraceNorm・MaxNorm・`*_FE` が中で `rng(2022)` を呼ぶため、**後に走る EB の乱数が、スクリプトの `rng(mc)` ではなく 2022 の系列から始まる**ことです。ほかに、MMGN・TraceNorm のランク選択の初期値に検証用のセルが入っていること、`spgSolver` の `optTol` が停止に使われていないことなどです。`.m` ファイルは書き換えていません。

このノートは `.m` ファイルを読んで書きました。**MATLAB は実行していません。** 前回の `NAIVE_DID_CODE_NOTE`（Naive と DiD）の中身は、§1.1・§1.3・§2〜§5・§19・§20.1〜20.4・§22 の Q1〜Q6・付録 A にそのまま入れて、ほかの手法を足しました。表の数値は、出力フォルダ `outputs/causal_realdata_20261204_0935/` の中の `placebo/summary.txt`（貼ってもらった表と同じもの）から取りました。

**読み方。** §1 で、表ができるまでの流れと、全手法に共通する考え方（3 つの型、ランクの選び方）を見ます。§2〜§18 が手法ごとの解説で、どの節も「何をする手法か（数式）→ コードを 1 行ずつ」の順です。§19〜§20 で表の列の計算と読み方、§21 が気づいた点、§22 が Q&A、付録 A が MATLAB 関数のメモです。コードの行番号は、すべて実際のファイルの行番号です。コードの上の小さな文字は、そのファイルの場所です。長いコメント（説明書き）の行は、コードを載せずに行番号と要約だけ書きます。

\needspace{22\baselineskip}

**手法の一覧**

| 手法 | 中心になるファイル | 型 | 補完に使う $M$ の形 | 選ぶもの | 節 |
|:----|:--------------|:--|:----------------|:------|:--|
| Naive | `causal_methods`（114 行目） | 線形 | 定数 | なし | §2 |
| DiD | `DiD_impute` | 線形 | $a_i+b_t$ | なし | §3〜5 |
| DiDprobit | `DiD_probit`, `fe_probit` | probit | $a_i+b_t$ | なし | §6 |
| MCNNM | `MCNNM` | 線形 | $L+a_i+b_t$（核ノルムの罰則） | $\lambda$ | §7 |
| MMGN | `MMGN_probit` | probit | $UV^\top$（ランク $r$） | $r=1..10$ | §8 |
| TraceNorm | `TraceNorm_auto`, `spgSolver` | probit | $\lVert L\rVert_*\le\alpha\sqrt{pqr}$ | $r=1..10$ | §9 |
| MaxNorm | `Max_norm_modified` | probit | 行ノルムを制限した $UV^\top$ | $r=1..10$、歩幅 | §10 |
| `MMGN_FE` | `MMGN_FE_probit` | probit | $UV^\top+a_i+b_t$ | $r=0..10$ | §12 |
| `TraceNorm_FE` | `TraceNorm_FE` | probit | $L+a_i+b_t$ | $r=0..10$ | §13 |
| `MaxNorm_FE` | `Max_norm_FE` | probit | $UV^\top+a_i+b_t$ | $r=0..10$、歩幅 | §14 |
| EB1 | `EB1` | EB | $m_i\sim N(0,\Sigma)$ | なし | §15 |
| EB2 | `EB2` | EB | $m_i\sim N(\mu,\Sigma)$ | なし | §16 |
| EB3 | `EB3` | EB | $m_i\sim N(B^\top x_i,\Sigma)$ | なし | §17 |

# 1. 共通の土台

@@old 36 84@@

\needspace{20\baselineskip}

## 1.2 記号

| 記号 | 意味 | コードでは |
|:--|:--|:--|
| $Y_{it}$ | ユーザー $i$ が週 $t$ に活動したら 1 | `Yobs`, `Ycontrol`, `Ycf` |
| $y_{it}$ | 0/1 を $+1/-1$ に直したもの（未観測は 0） | `X`, `Ypm`（比較手法の中では `Y`） |
| $p,q$ | ユニット数（277）・期間数（31） | `p`, `q`（比較手法の中では `m`, `n` や `d1`, `d2`） |
| $\mathcal O$ | 制御セル（予測に使えるセル） | `~isnan(Ycf)`、`ind_omega`（0/1 の縦ベクトル） |
| $\mathcal T$ | 処置セル（ここではプラセボセル） | `treated` |
| $n$ | 処置セルの数 | `numel(ytr)` |
| $M_{it}$ | 潜在指標（probit の $\Phi$ に入れる前の値） | `Mhat` |
| $L$ | 低ランクの部分（交互作用） | `L`, `U*V'` |
| $a_i,b_t$ | ユニットと時点の固定効果 | `theta` の中身（§4） |
| $\sigma$ | probit の雑音の大きさ（ここでは 1） | `sigma` |
| $\Phi,\phi$ | 標準正規分布の分布関数と密度 | `normcdf`, `normpdf` |
| $\hat f_{it}$ | 手法の予測（クリップ前） | `fit` |
| $\hat p_{it}$ | 手法の予測（確率） | `pred` |
| $\bar y_{\mathcal T}$ | 処置セルでの $Y$ の平均 | `mean(ytr)` |

@@old 100 165@@

## 1.4 `causal_methods.m` の残りの部分（全手法の分岐）

§1.3 では Naive と DiD の分岐だけを見ました。ここで、残りの分岐と、オプションの既定値を見ます。

@@code causal/causal_methods.m 56 63@@

- **56〜63 行目**：`isfield` で、渡されなかったオプションに既定値を入れます。`causal_realdata` の `mopt` も同じ値（`sigma` = 1, `max_rank` = 10, `nmc_EB` = 100, `iter_EB` = 20, `ndraw` = 200, `burnin` = 50）を渡しています。`quiet` は渡していないので `false`（各手法の途中経過を表示する）です。

@@code causal/causal_methods.m 78 85@@

- **78 行目**：共変量を標準化します（平均 0、標準偏差 1）。今回は `X = []` なので `Xs = []` です。
- **79〜84 行目**：オプションを短い名前の変数に移します。
- **85 行目**：`alev` = $(1-0.95)/2=0.025$。信用区間の下側の確率です。

@@code causal/causal_methods.m 94 94@@

- **94 行目**：`*_FE` に渡すオプションです。`verbose` = `~quiet` = `true` なので、`*_FE` はランクごとの途中経過を表示します。

@@code causal/causal_methods.m 120 161@@

- **120〜125 行目**：DiDprobit（§6）。`DiD_probit` の 2 つ目の出力は**潜在指標**なので `Mhat` に入れ、ATT 用の `fit` には**確率** `pred` を入れ直します（122 行目）。DiDprobitX は共変量つき（今回は使わない）です。
- **126〜127 行目**：MCNNM（§7）。`fit` はクリップ前の値です。オプションは渡さないので既定値です。
- **128〜148 行目**：MMGN・TraceNorm・MaxNorm（§8〜§10）。`quiet` なら `evalc`（関数が画面に出す文字を文字列に取り込んで捨てる関数）で表示を消して呼び、そうでなければ普通に呼びます。入力は `Ycf`（0/1/NaN）、`ind_omega`（観測かどうかの 0/1 の縦ベクトル、90 行目）、`sigma`、`max_rank` です。3 つ目の出力 `rnk` は選んだランクで、表の `rank` になります。ATT には確率 `pred` を使います（`fit = pred`）。
- **149〜161 行目**：`*_FE`（§12〜§14）。共変量 `Xs` と `feopt` も渡します。`MMGN_FE` と `MaxNorm_FE` は `evalc` を使わず、表示は `feopt.verbose` で切りかえます。

@@code causal/causal_methods.m 162 190@@

- **162〜170 行目**：EB1（§15）。出力は $\Sigma$、予測確率、EM の回数です。`MU`（事前平均の行列）は 0 です。`Mhat = norminv(pred,0,sigma)` は、予測確率を probit の尺度に戻した値です。**事後平均 $\mathrm E[m_{it}]$ そのものではありません。**
- **171〜179 行目**：EB2（§16）。`mu`（$q\times1$）を全行に並べて `MU = ones(p,1)*mu'` にします。
- **180〜187 行目**：EB3（§17）。`MU` は EB3 が返します。
- **188〜189 行目**：知らない手法名ならエラーで止めます。

@@code causal/causal_methods.m 201 207@@

- **201 行目**：`MU` が空でない（EB のどれか）で、`ndraw` > 0 のときだけ、信用区間を作ります。
- **202 行目**：`EB_ATT_draws`（§18）で、ATT の事後分布から 200 個の値を引きます。
- **204〜205 行目**：その 2.5% 点と 97.5% 点を、95% 信用区間にします。表の `cover`（区間が真値 0 を含むか）と `len`（区間の幅）はここから計算されます（§19.1）。
- **207 行目**：手法名をフィールド名にして、結果を `res` に入れます。

## 1.5 手法の 3 つの型

**（a）線形の型**（Naive, DiD, MCNNM）。0/1 の $Y$ を、そのまま数として二乗誤差で近似します。

$$
\min\ \sum_{(i,t)\in\mathcal O}\bigl(Y_{it}-F_{it}\bigr)^2
$$

$F$ の形が、Naive は定数、DiD は $a_i+b_t$、MCNNM は $L+a_i+b_t$（$L$ には核ノルムの罰則）です。予測が 0〜1 をはみ出すことがあるので、指標には [0, 1] にクリップした `pred` を、ATT にはクリップ前の `fit` を使います（§22 の Q3）。

**（b）probit の型**（DiDprobit, MMGN, TraceNorm, MaxNorm, `*_FE`）。見えない連続の値 $M_{it}+\varepsilon_{it}$（$\varepsilon\sim N(0,\sigma^2)$）が 0 を超えたら $Y_{it}=1$、と考えます。すると

$$
\Pr(Y_{it}=1)=\Phi(M_{it}/\sigma)
$$

です。制御セルでの**負の対数尤度**

$$
\ell(M)=-\sum_{(i,t)\in\mathcal O}\Bigl[Y_{it}\log\Phi(M_{it}/\sigma)+(1-Y_{it})\log\bigl(1-\Phi(M_{it}/\sigma)\bigr)\Bigr]
$$

を小さくする $M$ を、決めた形の中で探し、処置セルでの $\Phi(\hat M_{it}/\sigma)$ を予測にします。$1-\Phi(x)=\Phi(-x)$ なので、$\pm1$ の $y$ を使うと $\ell(M)=-\sum_{\mathcal O}\log\Phi(y_{it}M_{it}/\sigma)$ と 1 つの式で書けます。比較手法のコードが 0/1 を $\pm1$ に直すのは、このためです（§22 の Q7）。$M$ の形は、DiDprobit が $a_i+b_t$、MMGN・TraceNorm・MaxNorm が低ランクの $L$、`*_FE` が $L+a_i+b_t$ です。予測は $\Phi$ を通すので、ちょうど 0 や 1 にはなりません。

**（c）経験ベイズの型**（EB1, EB2, EB3）。行 $i$ の潜在ベクトル $m_i=(m_{i1},\dots,m_{iq})$ が多変量正規分布 $N(\mu,\Sigma)$ に従い、$z_{it}=m_{it}+\varepsilon_{it}$（$\varepsilon\sim N(0,1)$）が 0 を超えたら $Y_{it}=1$、と考えます。$\Pr(Y_{it}=1\mid m)=\Phi(m_{it})$ です。$\mu$ と $\Sigma$（**ハイパーパラメータ**）をデータから推定し（経験ベイズ）、予測は「観測した $Y$ が与えられたときの $\Phi(m_{it})$ の平均（事後平均）」です。EB1 は $\mu=0$、EB2 は $\mu$ も推定、EB3 は $\mu$ を共変量の回帰にします。

## 1.6 ランクの選び方（共通の型）と `obj_1bit`

ランク（や罰則の強さ）を選ぶ手法は、どれも同じ手順です。

1. `rng(2022)` で乱数を固定し、観測セルの 80% を学習用、残り 20% を検証用に、無作為に分けます（`randsample`）。
2. ランクの候補 $r$ ごとに、学習用のセルだけであてはめます。
3. 検証用のセルでの対数尤度（$-$`obj_1bit`）を計算し、それが最大の $r$ を選びます（MCNNM だけは二乗誤差が最小の $\lambda$）。
4. 選んだ $r$ で、観測セル全部を使ってあてはめ直します（2. の結果を初期値にします）。

候補は、MMGN・TraceNorm・MaxNorm が $r=1,\dots,10$（ランク 0 は入らない）、`*_FE` が $r=0,\dots,10$ です。検証用の対数尤度を計算する関数が `obj_1bit` です。

@@code comparison_methods/MMGN/obj_1bit.m 18 21@@

- **18 行目**：`d` は 0/1 の観測（$d=(1+y)/2$）、`m` は潜在指標です。$d=1$ のセルの $m$ を取り出します。
- **19 行目**：$d=0$ のセルの $m$ です。
- **21 行目**：負の対数尤度 $-\sum_{d=1}\log f(m)-\sum_{d=0}\log\bigl(1-f(m)\bigr)$ です。`f` は呼ぶ側が渡す $\Phi(\cdot/\sigma)$ です。0 にならないようにする下限は付いていないので、$d=0$ で $f(m)$ が丸めでちょうど 1 になると（$m/\sigma$ が約 8.3 を超えると）値は無限大になります。その $r$ は選ばれなくなるだけで、止まりはしません。

@@old 166 492@@
