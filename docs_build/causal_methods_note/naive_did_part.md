---
title: "Naive と DiD_impute のコード解説"
subtitle: "1 行ずつ読む：何を計算しているか、プラセボ検査の表の数字がどう出てくるか"
date: "2026-12-04"
header-includes: |
  ```{=latex}
  \usepackage{etoolbox}
  \AtBeginEnvironment{longtable}{\small}
  \usepackage{needspace}
  \usepackage{fvextra}
  \DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,breakanywhere,fontsize=\small,commandchars=\\\{\}}
  ```
---

\newpage

# 0. まとめ

> **要点**
>
> - **Naive** は `causal_methods.m` の中の 2 行だけです（114〜115 行目）。制御セル（NaN でないセル）の 0/1 の平均 $\hat c$ を、全セルの予測にします。ATT は「処置セルの平均 - 制御セルの平均」という、ただの**平均の差**になります（§2）。
> - **DiD**（`DiD_impute.m`）は、制御セルだけで $Y_{it}\approx\alpha_i+\beta_t$（ユニットの効果 ＋ 時点の効果）を最小二乗法であてはめ、処置セルを $\hat\alpha_i+\hat\beta_t$ で埋めます。行列補完として見ると「ランク 2 以下の足し算の形だけで埋める」方法で、仮定は**平行トレンド**です（§3）。計画行列は `fe_design`（§4）が作り、連立方程式は `fe_lsq_solver`（§5）が解きます。
> - **ATT と指標では、使う予測が違います。** ATT は**クリップ前**の `fit` で、log loss・正解率・ECE は **[0, 1] にクリップした** `pred` で計算します（§1.3、§6）。
> - **貼ってもらった表**は、`causal_realdata.m` のプラセボ検査（MovieLens の「ユーザー × 週」パネル、真の ATT = 0、1 回だけの実行）の出力です（§1.1）。1 回だけなので、bias と RMSE は（絶対値が）同じになります。
> - **Naive の行は、表の数字だけで全部説明できます**（§7.1）。bias と ECE が同じ 0.0223 になるのは偶然ではなく、定数の予測では必ずそうなります。正解率から、プラセボセルの活動率 0.178 と制御セルの活動率 $\hat c=0.155$ が逆算でき、log loss の 0.4695 も再現できます。
> - **一般に、プラセボ検査では $\lvert\text{bias}\rvert\le\text{ECE}$ です**（予測をクリップしない手法の場合。§7.2）。表の全部の行がこれを満たしています。
> - **DiD の log loss 1.08 が大きいのは**、クリップで予測がちょうど 0 になったセルで実際は 1（活動あり）だったとき、1 セルで $-\log 10^{-12}\approx 27.6$ もの損失が入るからだと考えられます（§7.3）。同じクリップをする MCNNM も 0.93 と大きく、クリップしない DiDprobit は 0.72 です。
> - **注意。** この表は 1 回のランダムなプラセボ割当だけの結果なので、手法の間の数値の差が偶然かどうかは判断できません。また、このデータには本当の処置がないため、`k_placebo` = 5 は実際には使われていません（§7.4）。

このノートは `.m` ファイルを読んで書きました。**MATLAB は実行していません。** 表の数値は、出力フォルダ `outputs/causal_realdata_20261204_0935/` の中の `placebo/summary.txt`（貼ってもらった表と同じもの）から取りました。12/03 12:28 の実行とは、計算時間以外の数字がすべて同じです（理由は §1.1）。

**読み方。** §1 で表ができるまでの流れと共通の部分を見ます。§2〜§5 で Naive・DiD とその部品を 1 行ずつ読みます。§6 で表の列の計算、§7 で表の Naive・DiD の行の読み方、§8 は Q&A です。付録 A に、出てくる MATLAB 関数のメモを置きました。コードの行番号は、すべて実際のファイルの行番号です。

# 1. 表ができるまで

## 1.1 プラセボ検査の流れ（`causal_realdata.m`）

**プラセボ検査**とは、本当は処置を受けていないセルを「処置を受けた」ことにして推定してみる検査です。本当の効果は 0 なので、推定した ATT が 0 から離れていれば、その分が手法の誤差です。また、そのセルの本当の $Y(0)$（＝ 実際の観測値）が分かるので、予測の良さ（log loss など）も測れます。

`causal/panel.csv` が無いので、MovieLens からパネルを作ります。

```{.matlab .numberLines startFrom="49"}
    disp('panel.csv not found: using the MovieLens user x week activity panel (placebo check only).');
    [Yobs,W,X] = movielens_activity_panel(fullfile(here, 'movielens100K'));
```

- **50 行目**：`movielens_activity_panel` で、「ユーザー × 週」の 0/1 行列 `Yobs` を作ります。$Y_{it}=1$ は「ユーザー $i$ が週 $t$ に 1 本以上評価した」ことです。2 週以上活動したユーザーだけを残すので、**277 ユーザー × 31 週**、1 の割合は約 0.16 です（`CAUSAL_CODE_GUIDE` §4.6）。全セルが観測されていて、NaN はありません。本当の処置は無いので `W` は全部 0、共変量も無いので `X = []` です。

```{.matlab .numberLines startFrom="69"}
% (2) placebo check
Wpl = placebo_assign(W,k_placebo);
Ycontrol = Yobs;
Ycontrol(W==1) = NaN;
res_pl = causal_methods(Ycontrol,Wpl,X,mopt);
Dpl = struct();
Dpl.treated = (Wpl==1) & ~isnan(Ycontrol);
Dpl.ATT = 0;
Dpl.Y0 = Ycontrol;
met_pl = causal_metrics(res_pl,Dpl);
R = causal_store(struct(),met_pl,1,1,1,1);
fprintf('\n===== placebo check (true ATT = 0) =====\n');
causal_summary(R,'k_placebo',k_placebo);
```

- **70 行目**：偽の処置 `Wpl` を作ります。`W` に 1 が 1 つも無いので、`placebo_assign` は次の分岐に入ります。

  ```{.matlab .numberLines startFrom="20"}
      if ~any(W(:)==1)
          Wpl = assign_staggered(randn(p,1),q,0,0.3,floor(q/2),'staggered');
          return;
      end
  ```

  `assign_staggered` の第 3 引数 `conf` = 0 なので、交絡のない完全にランダムな割当です。各ユーザーが確率 0.3 で独立に「処置群」になり（277 人なら平均で約 83 人）、処置群のユーザーは開始週 $T_i$ を $\{16,\dots,31\}$ から一様に選び（$T_0=\lfloor 31/2\rfloor=15$）、$T_i$ 週から最後の 31 週まで `Wpl` = 1 になります。処置の長さは 1〜16 週で平均 8.5 週なので、**プラセボセルの数 $n$ は平均で約 83 × 8.5 ≈ 700** です（実際の数は保存されていません）。プラセボセルはすべて**後半の週**にある、という点が §7 で効いてきます。

  スクリプトの最初（10 行目）で `rng('default')` としているので、この割当は毎回同じです。12/03 と 12/04 の実行で数字が同じなのはこのためです。

- **71〜72 行目**：本当の処置セルを NaN にします。`W` は全部 0 なので、ここでは何も変わりません（`Ycontrol` = `Yobs`）。
- **73 行目**：`Wpl` を処置として、全手法を走らせます（§1.3）。
- **74〜77 行目**：答え合わせ用の「真値」`Dpl` を作ります。`treated` は ATT を計算するセル、`ATT` = 0（プラセボなので本当の効果は 0）、`Y0` は本当の $Y(0)$ です（プラセボセルの $Y(0)$ は、実際に観測した値そのものです）。
- **78 行目**：`causal_metrics` で、各手法の ATT と予測を真値と比べます（§6）。
- **79 行目**：結果を配列にためます。引数の `1,1,1,1` は「パラメータ 1 個、繰り返し 1 回」の意味です。**繰り返しは 1 回だけ**です。
- **81 行目**：表を印字します。これが貼ってもらった表です。

\needspace{16\baselineskip}

## 1.2 記号


| 記号 | 意味 | コードでは |
|:--|:--|:--|
| $Y_{it}$ | ユーザー $i$ が週 $t$ に活動したら 1 | `Yobs`, `Ycontrol` |
| $\mathcal O$ | 制御セル（予測に使えるセル） | `~isnan(Ycf)` |
| $\mathcal T$ | 処置セル（ここではプラセボセル） | `treated` |
| $n$ | 処置セルの数 | `numel(ytr)` |
| $\hat f_{it}$ | 手法の予測（クリップ前） | `fit` |
| $\hat p_{it}$ | 手法の予測（[0, 1] にクリップ） | `pred` |
| $\bar y_{\mathcal T}$ | 処置セルでの $Y$ の平均 | `mean(ytr)` |

## 1.3 `causal_methods.m` の共通部分

Naive も DiD も、`causal_methods` の中で呼ばれます。まず、全手法に共通の準備です。

```{.matlab .numberLines startFrom="87"}
    [p,q] = size(Yobs);
    Ycf = Yobs;
    Ycf(W==1) = NaN; %make the value nan for the place of treatment
    ind_omega = double(~isnan(Ycf(:)));
    treated = (W==1) & ~isnan(Yobs); %observed だが、W=1 (attがわかる)
    ytr = Yobs(treated);
```

- **87 行目**：行数 $p$（ユニット数 = 277）と列数 $q$（期間数 = 31）を取ります。
- **88 行目**：観測行列をコピーします。`cf` は counterfactual（反実仮想）の略です。
- **89 行目**：処置セルを NaN にします。**これが「補完すべきセル」になります。** 処置セルの $Y(0)$ は観測できないので、各手法には見せません。プラセボ検査では `W` = `Wpl` です。
- **90 行目**：観測されているかどうかの 0/1 を縦ベクトルにします。MMGN・TraceNorm などが使うもので、Naive と DiD は使いません。
- **91 行目**：ATT を計算するセルを決めます。「処置を受けた」かつ「結果が観測されている」セルです。このパネルは全セル観測なので、`Wpl == 1` と同じです。
- **92 行目**：処置セルで観測された結果を縦ベクトルにします。本当の処置なら $Y(1)$ ですが、プラセボ検査では処置が偽物なので、$Y(0)$ そのものです。

次に、手法ごとの分岐です。

```{.matlab .numberLines startFrom="111"}
        t0 = tic;
        switch name
            case 'Naive'
                pred = mean(Ycf(~isnan(Ycf)))*ones(p,q);
                fit = pred;
            case 'DiD'
                [pred,fit] = DiD_impute(Ycf,[]);
            case 'DiDX'
                [pred,fit] = DiD_impute(Ycf,Xs);
```

- **111 行目**：計算時間を測り始めます。表の `time` 列になります。
- **113〜115 行目**：Naive（§2）。
- **116〜117 行目**：DiD。`DiD_impute` に、処置セルを NaN にした `Ycf` と、共変量なし（`[]`）を渡します（§3）。
- **118〜119 行目**：DiDX は共変量つきの DiD です。今回は `X = []` なので、70〜77 行目で手法の一覧から外されていて、表に出てきません（DiDprobitX、EB3 も同じ理由で出てきません）。

最後に、全手法に共通の後処理です。

```{.matlab .numberLines startFrom="191"}
        time = toc(t0);

        out = struct();
        out.pred = pred;
        out.Mhat = Mhat;
        out.ATT = mean(ytr-fit(treated));
        out.ci = [NaN NaN];
        out.draws = [];
        out.time = time;
        out.rank = rnk;
        if ~isempty(MU) && ndraw > 0
```

- **191 行目**：計算時間を止めます。
- **196 行目**：**ATT の推定値はこの 1 行です。**

  $$
  \widehat{\mathrm{ATT}}=\frac1n\sum_{(i,t)\in\mathcal T}\bigl(Y_{it}-\hat f_{it}\bigr)
  $$

  「処置セルで実際に観測した値」から「処置がなかったらの予測」を引いて平均します。使うのは**クリップ前の `fit`** です（理由は §8 の Q3）。
- **197 行目**：信用区間は NaN にしておきます。
- **201 行目**：`MU` を設定するのは EB だけなので、Naive と DiD はこの中に入りません。そのため信用区間は NaN のままで、表の `cover` と `len` も NaN になります。

# 2. Naive

## 2.1 コード

Naive に専用のファイルはなく、`causal_methods.m` の 2 行だけです。

```{.matlab .numberLines startFrom="114"}
                pred = mean(Ycf(~isnan(Ycf)))*ones(p,q);
                fit = pred;
```

## 2.2 1 行ずつ

**114 行目**は、内側から順に読みます。

1. `~isnan(Ycf)`：NaN でないセル、つまり**制御セル**が `true` の、$p\times q$ の論理行列です。
2. `Ycf(~isnan(Ycf))`：制御セルの値（0 か 1）だけを取り出した縦ベクトルです（論理インデックス。付録 A）。
3. `mean(...)`：その平均 $\hat c$ です。0/1 の平均なので「制御セルのうち 1 の割合」、ここでは「制御セルでの活動率」になります。
4. `*ones(p,q)`：全要素が 1 の $p\times q$ 行列に $\hat c$ を掛けて、**全セルが $\hat c$ の行列**にします。

**115 行目**：`fit` も同じ値にします。$\hat c$ は 0 と 1 の平均なので、はじめから [0, 1] に入っていて、クリップは要りません。

## 2.3 数式で書くと

$$
\hat c=\frac{1}{\#\mathcal O}\sum_{(i,t)\in\mathcal O}Y_{it},\qquad
\hat f_{it}=\hat p_{it}=\hat c\quad(\text{全セル})
$$

これを 196 行目に入れると、

$$
\widehat{\mathrm{ATT}}_{\text{Naive}}=\frac1n\sum_{\mathcal T}\bigl(Y_{it}-\hat c\bigr)=\bar y_{\mathcal T}-\hat c
$$

となり、**処置セルの平均と制御セルの平均の差**です。行列補完として見ると、欠けたセルを「定数の行列 $\hat c\,\mathbf 1\mathbf 1^\top$（ランク 1）」で埋めています。ユニットの違いも時点の違いも、まったく使いません。

## 2.4 小さな例

ユニット 2 つ、期間 3 つで、ユニット 2 が 3 期目に処置を受けたとします（* が処置セル）。

$$
Y=\begin{pmatrix}0&1&1\\0&0&1^{*}\end{pmatrix},\qquad
\texttt{Ycf}=\begin{pmatrix}0&1&1\\0&0&\mathrm{NaN}\end{pmatrix}
$$

制御セルは 5 つで、1 は 2 つなので $\hat c=2/5=0.4$ です。処置セルの観測値は 1 なので、$\widehat{\mathrm{ATT}}=1-0.4=0.6$ になります。

## 2.5 いつ正しいか

Naive が正しく ATT を推定できるのは、**処置セルが全セルからランダムに選ばれている**ときだけです。今回のプラセボ割当では、ユーザーはランダムに選ばれていますが、プラセボセルは**後半の週（16〜31 週）にしかありません**。一方、制御セルには全部の週が入っています。そのため、週によって活動率が違えば、その差がそのまま Naive の ATT に入ります。§7.1 で見るように、今回は後半の週の方が活動率が少し高く、Naive の ATT が +0.022 になりました。

# 3. DiD_impute

## 3.1 コード（全体）

```{.matlab .numberLines startFrom="1"}
function [pred,fit] = DiD_impute(Y,X)
%
% Difference-in-differences by imputation (linear probability model).
% Fits on the observed (control) cells by least squares
%   Y_it = a_i + b_t + (covariate term) + e_it     (see fe_design)
% and imputes Y(0) on all cells. This is matrix completion with the
% rank-2 additive structure a_i + b_t (parallel trends; with X:
% conditional parallel trends).
%
% Input:
%   Y:      binary (0-1) data matrix (p times q), NaN = not used
%           (treated cells and unobserved entries)
%   X:      covariates ([], p x d, or p x q x d)
%
% Output:
%   pred:   imputed probabilities clipped to [0,1] (p times q)
%   fit:    imputed values without clipping (p times q)
%
    [p,q] = size(Y);
    obs = ~isnan(Y);
    [ii,tt] = find(obs);
    y = Y(obs);
    A = fe_design(ii,tt,p,q,X);
    solve = fe_lsq_solver(A,1e-10);
    theta = solve(A'*y);
    [ia,ta] = ndgrid(1:p,1:q);
    fit = reshape(fe_design(ia(:),ta(:),p,q,X)*theta,p,q);
    pred = min(max(fit,0),1);
end
```

2〜18 行目はコメント（説明書き）です。要約すると、「制御セルで $Y_{it}=a_i+b_t+e_{it}$ を最小二乗法であてはめ、全セルの $Y(0)$ を補完する。$a_i+b_t$ はランク 2 の足し算の形の行列補完で、仮定は平行トレンド」です。**線形確率モデル**とは、0/1 の結果を、そのまま普通の回帰（直線のモデル）であてはめることです。予測値を「1 になる確率」と読みますが、0〜1 からはみ出すことがあります（28 行目でクリップします）。

## 3.2 1 行ずつ

```{.matlab .numberLines startFrom="1"}
function [pred,fit] = DiD_impute(Y,X)
```

**1 行目**：関数の宣言です。入力 `Y` は処置セルを NaN にした `Ycf`、`X` は共変量（DiD では `[]`）です。出力はクリップ後の `pred` とクリップ前の `fit` の 2 つです。

```{.matlab .numberLines startFrom="19"}
    [p,q] = size(Y);
    obs = ~isnan(Y);
```

**19 行目**：大きさ $p\times q$ を取ります。**20 行目**：制御セル（NaN でないセル）を `true` にした論理行列 `obs` を作ります。これが $\mathcal O$ です。

```{.matlab .numberLines startFrom="21"}
    [ii,tt] = find(obs);
    y = Y(obs);
```

**21 行目**：`find` に出力を 2 つ指定すると、`true` のセルの**行番号 `ii`** と**列番号 `tt`** が返ります。$k$ 番目の制御セルは $(i,t)=(\texttt{ii}(k),\texttt{tt}(k))$ です。並び順は**列優先**（1 列目を上から下へ、次に 2 列目……）です。

**22 行目**：制御セルの値を縦ベクトル `y` にします。論理インデックスも列優先で並ぶので、**`y(k)` はちょうど $(\texttt{ii}(k),\texttt{tt}(k))$ のセルの値**です。21 行目と 22 行目の並びがそろっていることが、次の 23 行目の前提です。

```{.matlab .numberLines startFrom="23"}
    A = fe_design(ii,tt,p,q,X);
```

**23 行目**：**計画行列** $A$ を作ります（中身は §4）。$A$ は「制御セルの数」行 × $(p+q-1)$ 列の疎行列（ほとんどが 0 の行列）で、$k$ 行目は「ユニット $\texttt{ii}(k)$ の列」と「時点 $\texttt{tt}(k)$ の列」だけが 1 です。パラメータを

$$
\theta=(a_1,\dots,a_p,\ b_2,\dots,b_q)^\top
$$

と並べると、$(A\theta)_k=a_i+b_t$ になります。$b_1$ は 0 に固定しています（理由は §8 の Q2）。

```{.matlab .numberLines startFrom="24"}
    solve = fe_lsq_solver(A,1e-10);
```

**24 行目**：$(A^\top A+10^{-10}I)^{-1}b$ を計算する**関数**を作ります（中身は §5）。`solve` は値ではなく関数で、`solve(b)` のように使います。$10^{-10}I$ はごく小さなリッジ（対角に足す小さな数）で、万一 $A^\top A$ が逆行列を持たないときのための安全策です。

```{.matlab .numberLines startFrom="25"}
    theta = solve(A'*y);
```

**25 行目**：最小二乗法の解を求めます。

$$
\hat\theta=(A^\top A+10^{-10}I)^{-1}A^\top y
\;\approx\;\arg\min_{\theta}\sum_{(i,t)\in\mathcal O}\bigl(Y_{it}-a_i-b_t\bigr)^2
$$

これは「正規方程式」$A^\top A\theta=A^\top y$ を解くことと同じです（§3.3）。`A'*y` の中身は、前半の $p$ 個が「ユニット $i$ の制御セルでの $Y$ の合計」、後半の $q-1$ 個が「時点 $t$（$t\ge2$）の制御セルでの $Y$ の合計」です。

```{.matlab .numberLines startFrom="26"}
    [ia,ta] = ndgrid(1:p,1:q);
```

**26 行目**：全セルの番号を作ります。`ia(i,t)` = $i$、`ta(i,t)` = $t$ の $p\times q$ 行列です。

```{.matlab .numberLines startFrom="27"}
    fit = reshape(fe_design(ia(:),ta(:),p,q,X)*theta,p,q);
```

**27 行目**：内側から読みます。

1. `ia(:)`, `ta(:)`：全 $pq$ セルの行番号・列番号を、列優先の縦ベクトルにします。
2. `fe_design(..., p, q, X)`：**全セル**の計画行列（$pq$ 行）を作ります。23 行目は制御セルだけでしたが、ここは処置セルも含みます。
3. `*theta`：各セルの $\hat a_i+\hat b_t$ を計算します。
4. `reshape(..., p, q)`：縦ベクトルを $p\times q$ 行列に戻します。1. と同じ列優先なので、正しい位置に戻ります。

こうして、制御セルではあてはめ値、**処置セルでは補完した $Y(0)$ の予測**が入った `fit` ができます。

```{.matlab .numberLines startFrom="28"}
    pred = min(max(fit,0),1);
```

**28 行目**：`max(fit,0)` で 0 より小さい値を 0 に、`min(...,1)` で 1 より大きい値を 1 にします（**クリップ**）。線形モデルの予測は 0〜1 をはみ出すことがあるので、確率として使う `pred` はこの範囲に収めます。ちょうど 0 や 1 になるセルができることが、§7.3 の log loss の話につながります。

## 3.3 数式で書くと：正規方程式

$\hat\theta$ は、$a_i$ と $b_t$ で微分して 0 とおいた式（正規方程式）を満たします。

$$
\sum_{t:\,(i,t)\in\mathcal O}\bigl(Y_{it}-\hat a_i-\hat b_t\bigr)=0\quad(\text{各ユニット } i),\qquad
\sum_{i:\,(i,t)\in\mathcal O}\bigl(Y_{it}-\hat a_i-\hat b_t\bigr)=0\quad(\text{各時点 } t\ge 2)
$$

つまり、**残差（実際の値 - あてはめ値）の合計が、どの行でも、どの列でも 0** になります（全体の合計も 0 なので、$t=1$ の列も 0 になります）。とくに、ユニット $i$ の式を書き直すと、

$$
\hat a_i=\frac{1}{\#\mathcal O_i}\sum_{t\in\mathcal O_i}\bigl(Y_{it}-\hat b_t\bigr)
\qquad(\mathcal O_i=\text{ユニット } i \text{ の制御セルの週})
$$

です。$\hat a_i$ は「そのユニットの、時点の効果を引いた平均」です。この式は §7.3 で使います。

全セルが観測されている（欠測がない）場合は、答えが「行の平均 ＋ 列の平均 - 全体の平均」という閉じた形になります。処置セルを抜くと行列に穴が開くので、閉じた形にはならず、連立方程式を解く必要があります。それを §4・§5 の部品が行います。

**行列補完としての意味。** 補完に使う行列 $\hat a\mathbf 1^\top+\mathbf 1\hat b^\top$ は、ランク 1 の行列 2 つの和なので、ランク 2 以下です。MMGN や TraceNorm は「低ランクなら何でもよい」行列で埋めますが、DiD は「行の効果 ＋ 列の効果」という特別なランク 2 の形だけで埋めます。

**平行トレンドの意味。** モデルが $Y_{it}(0)=a_i+b_t+e_{it}$ なら、どのユニットも、時点の変化 $b_t$ は共通で、違うのは水準 $a_i$ だけです。言いかえると、処置がなければ、どのユニットの $Y(0)$ も**平行に動く**ということです。これが DiD の仮定です。

## 3.4 小さな例

§2.4 と同じ例で計算します。制御セルは 5 つ、パラメータは $a_1,a_2,b_2,b_3$ の 4 つです。

- $b_3$ が出てくるのはセル $(1,3)$ だけなので、そこはぴったり合わせられます：$\hat a_1+\hat b_3=1$。
- 残りの 4 セル（$t=1,2$）は、2 × 2 の普通の DiD です。$\hat b_2$ は「各ユニットの 1 期目から 2 期目への変化」の平均で $(1+0)/2=0.5$、$\hat a_1=\bigl(0+(1-0.5)\bigr)/2=0.25$、$\hat a_2=\bigl(0+(0-0.5)\bigr)/2=-0.25$ です。
- よって $\hat b_3=1-0.25=0.75$ です。

$$
\texttt{fit}=\begin{pmatrix}0.25&0.75&1.00\\-0.25&0.25&0.50\end{pmatrix},\qquad
\texttt{pred}=\begin{pmatrix}0.25&0.75&1.00\\0&0.25&0.50\end{pmatrix}
$$

処置セル $(2,3)$ の補完値は $\hat a_2+\hat b_3=0.5$ で、$\widehat{\mathrm{ATT}}=1-0.5=0.5$ です（Naive は 0.6 でした）。

読み方：1〜2 期目で、ユニット 2 はユニット 1 より平均 0.5 低い（差は 0 と 1）。3 期目のユニット 1 は 1 なので、平行に動いたとすれば、ユニット 2 は $1-0.5=0.5$ のはず、という計算です。残差は $(-0.25,\ 0.25,\ 0)$ と $(0.25,\ -0.25)$ で、§3.3 のとおり各行・各列の合計が 0 です。

制御セル $(2,1)$ の `fit` が $-0.25$ と負になり、`pred` で 0 にクリップされている点にも注意してください。

**予測がちょうど 0 になる例。** $Y$ の 1 行目を $(1,1,0)$ に変えると、$\hat a_1=1$、$\hat b_2=0$、$\hat a_2=0$、$\hat b_3=-1$ となり、処置セルの `fit` は $0+(-1)=-1$、`pred` は 0 です。もし本当の $Y(0)$ が 1 なら、このセルの log loss は $-\log 10^{-12}\approx 27.6$ になります（§6、§7.3）。

# 4. `fe_design`：計画行列を作る

## 4.1 コード

```{.matlab .numberLines startFrom="22"}
    ii = ii(:);
    tt = tt(:);
    n = numel(ii);
    k = find(tt >= 2);
    I = [(1:n)'; k];
    J = [ii; p+tt(k)-1];
    V = [ones(n,1); ones(numel(k),1)];
    ncol = p+q-1;
    if ~isempty(X)
        if ndims(X) == 3
            d = size(X,3);
            X2 = reshape(X,p*q,d);
            li = ii+(tt-1)*p;
            for j=1:d
                I = [I; (1:n)'];
                J = [J; (ncol+j)*ones(n,1)];
                V = [V; X2(li,j)];
            end
            ncol = ncol+d;
        else
            d = size(X,2);
            for j=1:d
                I = [I; k];
                J = [J; ncol+(tt(k)-2)*d+j];
                V = [V; X(ii(k),j)];
            end
            ncol = ncol+d*(q-1);
        end
    end
    A = sparse(I,J,V,n,ncol);
```

（1〜21 行目は関数の宣言とコメントです。）**疎行列**は、0 でない要素の「行番号 `I`・列番号 `J`・値 `V`」の 3 つ組のリストで作ります。このコードは、そのリストを順に積み上げて、最後に 51 行目で行列にしています。

## 4.2 1 行ずつ

- **22〜23 行目**：`ii`, `tt` を必ず縦ベクトルにします（27 行目で全セルを渡すときなど、形がそろっていなくても動くように）。
- **24 行目**：セルの数 $n$ です。これが $A$ の行数になります。
- **25 行目**：時点が 2 以上のセルの**位置**（何番目のセルか）を `k` に入れます。時点 1 のセルには時点のダミー（0/1 の列）を立てません。$b_1=0$ だからです。
- **26 行目**：0 でない要素の**行番号**です。前半の $n$ 個（`(1:n)'`）は「各セルにユニットのダミーを 1 つずつ」、後半（`k`）は「時点 2 以上のセルに時点のダミーを 1 つずつ」です。
- **27 行目**：それぞれの**列番号**です。ユニットのダミーはユニット番号 $i$ の列に、時点 $t$ のダミーは $p+t-1$ 列目に置きます（$t=2$ が $p+1$ 列目、$t=q$ が $p+q-1$ 列目）。
- **28 行目**：値は全部 1 です。
- **29 行目**：ここまでの列数は $p+(q-1)$ です。
- **30〜50 行目**：共変量の列です。**DiD では `X = []` なので、ここは通りません**（DiDX のときだけ使います）。
  - **31〜40 行目**（$p\times q\times d$、時点で変わる共変量）：共変量 $j$ ごとに 1 列足し、値は $X_{itj}$ です。係数 $\gamma_j$ は全時点で共通です。33 行目で $pq\times d$ の行列に直し、34 行目でセル $(i,t)$ の通し番号 $i+(t-1)p$（列優先）を計算して、その値を取り出します。
  - **41〜49 行目**（$p\times d$、ユニットの共変量）：時点 $t\ge2$ ごと・共変量 $j$ ごとに列を作り（$d(q-1)$ 列）、値は $X_{ij}$ です。係数 $g_{tj}$ は時点ごとに違います。時点で変わらない係数 $X_i^\top\gamma$ にすると $a_i$ と区別できなくなるので、時点ごとの係数（$g_1=0$）にしています。
- **51 行目**：3 つ組のリストから、$n$ 行 × `ncol` 列の疎行列 $A$ を作ります。

## 4.3 小さな例

§2.4 の例（$p=2$, $q=3$、制御セル 5 つ）で、23 行目の呼び出しを追います。`find` は列優先なので、制御セルの順番は $(1,1),(2,1),(1,2),(2,2),(1,3)$ です。

- `ii` = (1, 2, 1, 2, 1)、`tt` = (1, 1, 2, 2, 3)、`y` = (0, 0, 1, 0, 1)
- `k` = (3, 4, 5)（3〜5 番目のセルが時点 2 以上）
- `I` = (1, 2, 3, 4, 5, 3, 4, 5)、`J` = (1, 2, 1, 2, 1, 3, 3, 4)（時点 2 → 2 + 2 - 1 = 3 列目、時点 3 → 4 列目）

できる行列と、25 行目で使う量は次のとおりです（列の順は $a_1,a_2,b_2,b_3$）。

$$
A=\begin{pmatrix}1&0&0&0\\0&1&0&0\\1&0&1&0\\0&1&1&0\\1&0&0&1\end{pmatrix},\qquad
A^\top A=\begin{pmatrix}3&0&1&1\\0&2&1&0\\1&1&2&0\\1&0&0&1\end{pmatrix},\qquad
A^\top y=\begin{pmatrix}2\\0\\1\\1\end{pmatrix}
$$

$A^\top A$ の対角は「ユニット $i$ の制御セル数」と「時点 $t$ の制御セル数」、対角の外は「ユニット $i$ が時点 $t$ に制御セルを持つか（1/0）」です。$A^\top y$ は §3.2 で述べた行・列の合計です。$\hat\theta=(0.25,\,-0.25,\,0.5,\,0.75)$ を入れると $A^\top A\hat\theta=A^\top y$ が成り立つことを、手で確かめられます。

# 5. `fe_lsq_solver`：連立方程式を速く解く

## 5.1 コード

```{.matlab .numberLines startFrom="16"}
    if nargin < 2
        ridge = 1e-8;
    end
    P = size(Aobs,2);
    H = Aobs'*Aobs+ridge*speye(P);
    H = (H+H')/2;
    [R,flag,S] = chol(H);
    if flag ~= 0
        H = H+1e-6*speye(P);
        [R,~,S] = chol(H);
    end
    solve = @(b) S*(R\(R'\(S'*b)));
```

（1〜15 行目は宣言とコメントです。）

## 5.2 1 行ずつ

- **16〜18 行目**：リッジを渡されなかったときの既定値（$10^{-8}$）です。DiD は $10^{-10}$ を渡すので、使いません。
- **19 行目**：パラメータの数 $P$（DiD では $p+q-1=307$）です。
- **20 行目**：$H=A^\top A+\text{ridge}\cdot I$ を作ります。`speye` は疎行列の単位行列です。
- **21 行目**：$H$ を $(H+H^\top)/2$ に置きかえます。数学的には $H$ は対称ですが、計算の丸め誤差でごくわずかに非対称になることがあり、次のコレスキー分解は対称な行列を前提とするので、念のため対称にそろえます。
- **22 行目**：**コレスキー分解**をします。対称で正定値（逆行列を持つ性質のよい行列）な $H$ を、上三角行列 $R$ を使って $R^\top R$ と分解する方法です。疎行列で出力を 3 つ指定すると、計算が速くなるように行と列を並べかえる置換行列 $S$ も返り、$R^\top R=S^\top HS$ になります。`flag` は成功なら 0 です。
- **23〜26 行目**：失敗した（$H$ が正定値でない）ときは、対角に $10^{-6}$ を足してやり直します。
- **27 行目**：$Hx=b$ の解 $x$ を返す**無名関数**を作ります。$H=SR^\top RS^\top$ なので、
  $$
  x=S\,R^{-1}\bigl(R^{\top}\bigr)^{-1}S^\top b
  $$
  です。`R'\(...)` と `R\(...)` は三角行列の連立方程式で、逆行列を作らずに速く解けます。分解（22 行目）は 1 回だけで、`solve` を何度呼んでも使い回せます。DiD では 1 回しか呼びませんが、`Max_norm_FE` のように繰り返しの中で何度も解く手法と、部品を共有しています。

## 5.3 リッジはこのデータで効くか

効きません。$A^\top A$ が逆行列を持たないのは、たとえば「制御セルが 1 つもないユニット」（1 期目から処置を受けたユニット）や「制御セルが 1 つもない時点」があるときです。今回のプラセボ割当では、処置群のユーザーにも 1〜15 週の制御セルがあり、どの週にも処置を受けないユーザー（約 7 割）がいるので、$A^\top A$ はもともと逆行列を持ちます。$10^{-10}$ のリッジが結果に与える影響は、表の桁では見えません。

もし制御セルが 1 つもないユニットがあると、$A$ のその列は全部 0 になり、$H$ の対角はリッジの $10^{-10}$ だけになります。その $\hat a_i$ は 0 になり、そのユニットの予測は $\hat b_t$ だけになります。

# 6. 表の列はどう計算されるか

## 6.1 `causal_metrics.m`

```{.matlab .numberLines startFrom="53"}
    if has_Y0
        y0 = D.Y0(treated);
        ok = ~isnan(y0);
        y0 = y0(ok);
    end
```

- **53〜57 行目**：処置セルの本当の $Y(0)$ を取り出します（プラセボ検査では全部観測されているので、`ok` は全部 `true` です）。並び順は列優先で、`causal_methods` の `ytr` と同じです。
- 真の確率 `P0` は無いので（34 行目の `has_P0` が偽）、`KL` と `Hell` は NaN になり、`Oracle` の行も作られません。

```{.matlab .numberLines startFrom="65"}
        m.ATT = r.ATT;
        m.ATT_err = r.ATT-D.ATT;
        pr = min(max(r.pred(treated),tiny),1-tiny);
```

- **65〜66 行目**：ATT の誤差 = 推定値 - 真値です。プラセボ検査では真値が 0 なので、**誤差 = 推定値そのもの**です。
- **67 行目**：処置セルの**クリップ後の `pred`** を取り出し、さらに $[10^{-12},\ 1-10^{-12}]$ に収めます（`tiny` = 1e-12）。$\log 0$ を避けるためです。

```{.matlab .numberLines startFrom="80"}
        if has_Y0
            pq = pr(ok);
            m.logloss_unobs = mean(-y0.*log(pq)-(1-y0).*log(1-pq));
            m.accuracy_unobs = mean((pq>=.5)==y0);
            bin = max(1,ceil(pq*nbin));
            calib = accumarray(bin,pq-y0,[nbin 1]);
            m.ECE_unobs = sum(abs(calib))/numel(pq);
        end
```

- **82 行目**：log loss（交差エントロピー）です。
  $$
  \text{logloss}=\frac1n\sum_{\mathcal T}\Bigl[-Y_{it}\log\hat p_{it}-(1-Y_{it})\log(1-\hat p_{it})\Bigr]
  $$
  自信を持って外す（$Y=1$ なのに $\hat p\approx0$ など）と、非常に大きな値になります。
- **83 行目**：正解率です。$\hat p\ge0.5$ なら 1、そうでなければ 0 と予測したときに当たった割合です。
- **84 行目**：各セルを、予測確率で 10 個のビン（区間）$(0,0.1],(0.1,0.2],\dots,(0.9,1]$ に分けます。`ceil(pq*10)` が「何番目のビンか」で、`max(1,...)` は念のための下限です。
- **85 行目**：`accumarray` で、ビンごとに「予測 - 実際」$(\hat p-Y)$ を**合計**します。
- **86 行目**：その絶対値の合計をセル数で割ったものが ECE です。
  $$
  \mathrm{ECE}=\frac1n\sum_{b=1}^{10}\Bigl\lvert\sum_{(i,t)\in\mathcal T_b}\bigl(\hat p_{it}-Y_{it}\bigr)\Bigr\rvert
  =\sum_{b=1}^{10}\frac{n_b}{n}\bigl\lvert\bar p_b-\bar y_b\bigr\rvert
  $$
  （$\mathcal T_b$ はビン $b$ のセル、$n_b$ はその数、$\bar p_b,\bar y_b$ はビンの中の予測と実際の平均です。）

```{.matlab .numberLines startFrom="99"}
        m.cover = NaN;
        m.len = NaN;
        if ~any(isnan(r.ci))
```

- **99〜101 行目**：信用区間が NaN（Naive・DiD など EB 以外）なら、`cover` と `len` は NaN のままです。

## 6.2 `causal_summary.m`

```{.matlab .numberLines startFrom="22"}
            e = s.ATT_err(ip,:);
            v = [nmean(e), sqrt(nmean(e.^2)), nmean(s.KL_unobs(ip,:)), ...
```

- **22 行目**：繰り返しごとの ATT の誤差を取り出します。今回は繰り返し 1 回なので、値は 1 つです。
- **23 行目**：`bias` = 誤差の平均、`RMSE` = 誤差の 2 乗平均の平方根です。値が 1 つだけなら、bias = $e$、RMSE = $\lvert e\rvert$ です。**表で bias と RMSE が同じ（MaxNorm と EB1 は符号だけ違う）のはこのため**です。残りの列は、§6.1 の指標の平均（ここでは 1 回分の値そのもの）です。

# 7. 表の Naive・DiD の行を読む

| 手法 | bias | RMSE | logloss | acc | ECE | time |
|:--|--:|--:|--:|--:|--:|--:|
| Naive | 0.0223 | 0.0223 | 0.4695 | 0.8224 | 0.0223 | 0.00 |
| DiD | 0.0434 | 0.0434 | 1.0766 | 0.8052 | 0.0859 | 0.02 |

## 7.1 Naive の行は、表だけで全部説明できる

記号を $\bar y=\bar y_{\mathcal T}$（プラセボセルでの活動率）、$\hat c$（制御セルでの活動率 ＝ Naive の予測）とします。

1. **bias**：§2.3 より $\widehat{\mathrm{ATT}}=\bar y-\hat c$、真値は 0 なので、bias $=\bar y-\hat c=0.0223$。
2. **acc**：$\hat c<0.5$ なので、Naive は全セルで「0（活動なし）」と予測します。当たるのは実際に 0 のセルなので、acc $=1-\bar y=0.8224$。よって **$\bar y=0.1776$**。
3. **ECE**：全セルの予測が同じ $\hat c$ なので、全セルが 1 つのビンに入ります。§6.1 の式でビンが 1 つだけなら、ECE $=\lvert\hat c-\bar y\rvert$。**これは bias の絶対値と同じ**です（summary.txt では、どちらも 0.02235）。
4. 1. と 2. から **$\hat c=0.1776-0.0223=0.1553$**。
5. **logloss**：予測が全セル $\hat c$ なので、
   $$
   -\bigl[\bar y\log\hat c+(1-\bar y)\log(1-\hat c)\bigr]
   =0.1776\times1.863+0.8224\times0.169\approx0.4696
   $$
   となり、表の 0.4695 と丸めの誤差の範囲で一致します（acc が 4 桁に丸められているため）。

**読み取れること。** プラセボセル（16〜31 週）の活動率は 17.8%、制御セル全体は 15.5% で、本当の効果は 0 なのに、Naive は「処置で活動率が 2.2 ポイント上がった」と答えています。§2.5 のとおり、比べている週が違うことによる偏りです（ただし、§7.4 の注意も見てください）。

## 7.2 一般に、プラセボ検査では |bias| ≤ ECE

7.1 の 3. を一般化します。プラセボ検査では真値が 0 なので、予測をクリップしない手法（$\hat f=\hat p$）では、

$$
\text{bias}=\frac1n\sum_{\mathcal T}\bigl(Y_{it}-\hat p_{it}\bigr)
=-\frac1n\sum_{b=1}^{10}\sum_{\mathcal T_b}\bigl(\hat p_{it}-Y_{it}\bigr)
$$

です。三角不等式（和の絶対値 ≤ 絶対値の和）から、

$$
\lvert\text{bias}\rvert\le\frac1n\sum_{b=1}^{10}\Bigl\lvert\sum_{\mathcal T_b}\bigl(\hat p_{it}-Y_{it}\bigr)\Bigr\rvert=\mathrm{ECE}
$$

が成り立ちます。**等号は、どのビンでも予測が同じ向きにずれているとき**で、ビンが 1 つしかない Naive は必ず等号になります。言いかえると、**ECE（キャリブレーション誤差）は、プラセボの ATT の偏りの上限**です。ECE が小さければ ATT の偏りも小さいのですが、逆は言えません（ビンごとのずれが打ち消し合えば、ECE が大きくても bias は小さくなります）。

\needspace{16\baselineskip}

表で確かめると、全部の行で成り立っています。

| 手法 | \|bias\| | ECE | \|bias\| / ECE |
|:--|--:|--:|--:|
| Naive | 0.0223 | 0.0223 | 1.00 |
| DiD | 0.0434 | 0.0859 | 0.51 |
| DiDprobit | 0.0420 | 0.0904 | 0.46 |
| MCNNM | 0.0420 | 0.0975 | 0.43 |
| MMGN | 0.0366 | 0.0873 | 0.42 |
| TraceNorm | 0.0276 | 0.0698 | 0.40 |
| MaxNorm | 0.1180 | 0.1251 | 0.94 |
| `MMGN_FE` | 0.0387 | 0.0842 | 0.46 |
| `TraceNorm_FE` | 0.0386 | 0.0785 | 0.49 |
| `MaxNorm_FE` | 0.0659 | 0.1150 | 0.57 |
| EB1 | 0.0418 | 0.1599 | 0.26 |
| EB2 | 0.0276 | 0.0453 | 0.61 |

比が 1 に近いほど、どのビンでも同じ向きにずれています。MaxNorm（0.94）は bias が負なので、ほぼどのビンでも予測が高すぎる、と読めます。DiD と MCNNM は ATT に `fit`、ECE に `pred` を使うので厳密にはこの不等式の対象外ですが、クリップされるセルが少なければほぼ成り立ちます（実際に成り立っています）。

## 7.3 DiD の行

**bias 0.0434。** 196 行目の式のとおり、プラセボセルでの $Y_{it}-(\hat a_i+\hat b_t)$ の平均です。DiD の補完値は、実際の活動率より平均で 0.043 低かった、ということです。DiD は週の効果 $\hat b_t$ を引くので、Naive の「週が違う」ことによる偏りは取り除けるはずです。それでも偏りが残る（しかも Naive より大きい）理由は、コードからは決まりません。考えられるのは次の 2 つです。

- **平行トレンドが成り立っていない。** たとえば、MovieLens に途中から加わったユーザーは、前半の週の活動が 0 で、後半から急に活動します。早くからいて途中でやめたユーザーは、その逆です。どちらも「水準 $a_i$ ＋ 共通の週の効果 $b_t$」の形には乗りません。
- **1 回だけの割当による偶然のばらつき**（§7.4）。

**logloss 1.0766 が大きい理由。** §3.3 の $\hat a_i$ の式を、前半の週に一度も活動しなかったユーザー（制御セルの $Y$ が全部 0）に当てはめると、

$$
\hat a_i=-\frac{1}{\#\mathcal O_i}\sum_{s\in\mathcal O_i}\hat b_s,\qquad
\hat f_{it}=\hat b_t-\frac{1}{\#\mathcal O_i}\sum_{s\in\mathcal O_i}\hat b_s
$$

となります。つまり、プラセボ期間の週の効果 $\hat b_t$ が前半の週の平均より小さいと、$\hat f_{it}<0$ になり、28 行目で `pred` = 0 にクリップされます。そのユーザーがプラセボ期間に活動を始めると（$Y_{it}=1$）、`causal_metrics` の 67 行目で $\hat p=10^{-12}$ になり、

$$
-\log\bigl(10^{-12}\bigr)=12\log 10\approx 27.6
$$

という損失が 1 セルで入ります（予測 0.1 で外しても $-\log 0.1\approx2.3$ なので、桁違いの大きさです）。$n\approx700$ なら、こういうセルが 1 つあるだけで log loss が約 $27.6/700\approx0.04$ 増えます。ほかの手法並みの 0.5 前後から 1.08 まで上げるには、15 セル前後（プラセボセルの 2% 程度）あれば足ります（あくまで目安です）。

同じクリップ（`min(max(fit,0),1)`、`MCNNM.m` の 76 行目）をする **MCNNM も 0.93** と大きく、正規分布の累積分布関数 `normcdf` で確率にするので**ちょうど 0 にはならない DiDprobit は 0.72** です。この違いは、この説明と合っています。なお、これは**予測確率の評価**の問題で、DiD の ATT（クリップ前の `fit` で計算）には影響しません。

確かめたい場合は、`causal_realdata` を実行したあとの MATLAB のワークスペース（スクリプトの変数が残っている状態）で、次の 2 行で数えられます（新しく実行する必要はありません。ただし `res_pl` は `.mat` に保存されていないので、実行直後のワークスペースが必要です）。

```matlab
c = Dpl.treated;                                % プラセボセル
[sum(res_pl.DiD.pred(c)==0 & Ycontrol(c)==1), nnz(c)]   % 予測 0 で実際は活動あり / n
```

**acc 0.8052。** 全部 0 と予測する Naive（0.8224）より低い値です。1 の割合が 0.18 しかないデータでは、「全部 0」がすでに 0.82 当たるので、0.5 で切る正解率は手法の違いを見るのに向きません（§8 の Q6）。

**ECE 0.0859。** 予測が 0 から 1 まで散らばるので、ビンが複数になり、Naive と違って bias とは一致しません（§7.2）。

**time 0.02 秒。** 制御セル約 7,900 個 × 307 列の疎な最小二乗を 1 回解くだけなので、一瞬です。

## 7.4 表を読むときの注意

（1）**繰り返しは 1 回だけです。** プラセボ割当（どのユーザーを、何週から）は乱数で 1 回だけ決めています。`rng('default')` なので毎回同じ割当になりますが、「1 つの割当での結果」であることに変わりはありません。手法の間の 0.01〜0.04 程度の差が、割当をやり直しても同じ順に出るかは、この表からは分かりません。判断するには、割当を何通りか（たとえば `rng(mc)` で 10 通り）変えて平均する必要があります。

（2）**`k_placebo` = 5 は使われていません。** `placebo_assign` は、本当の処置があるデータでは「処置が始まる直前の $k$ 週」を偽の処置にしますが、このデータには本当の処置が無いので、§1.1 の分岐でランダムな割当に切りかわり、$k$ は使われません。表の見出しの「k_placebo = 5」は、ただのラベルです。`panel.csv` に本当の処置があるデータを入れたときは、$k$ が使われます。

# 8. Q&A

\needspace{14\baselineskip}

**Q1. Naive と DiD は、何が違うのですか？**

| | Naive | DiD |
|:--|:--|:--|
| 補完に使う形 | 定数 $\hat c$ | $\hat a_i+\hat b_t$ |
| 行列のランク | 1 | 2 以下 |
| 使う情報 | 制御セル全体の平均だけ | ユニットの水準と週の効果 |
| 正しくなる条件 | 処置セルが全セルからランダム | 平行トレンド |
| パラメータ数 | 1 | $p+q-1$（ここでは 307） |

Naive は「DiD から $a_i$ と $b_t$ を取り去り、切片だけにしたもの」と見ることもできます。

**Q2. なぜ $b_1=0$ に固定するのですか？**

$a_i$ を全部 $+1$、$b_t$ を全部 $-1$ にしても、$a_i+b_t$ は変わりません。このままでは答えが 1 つに決まらないので、$b_1=0$ と決めて基準にします。行列で言うと、ユニットのダミーの列の和も、時点のダミーの列の和も、どちらも「全部 1 の列」になり、$A$ の列が 1 本余分になる（$A^\top A$ が逆行列を持たない）のを防いでいます。$b_t$ は「1 週目と比べた週 $t$ の効果」、$a_i$ は「1 週目でのユニット $i$ の水準」と読めます。

**Q3. なぜ ATT はクリップ前の `fit` で計算するのですか？**

$Y_{it}(0)=a_i+b_t+e_{it}$（$e$ の平均は 0）が正しければ、最小二乗法の補完値 $\hat a_i+\hat b_t$ は $\mathrm E[Y_{it}(0)]$ の偏りのない推定値になり、ATT の推定も偏りません。クリップすると、負の値が 0 に上げられて予測の平均が変わるので、この性質が崩れます。一方、log loss などの指標は「確率」として 0〜1 の値が必要なので、クリップした `pred` を使います。役割に合わせて使い分けている、ということです。

**Q4. リッジ $10^{-10}$ は結果を変えますか？**

このデータでは変えません（§5.3）。制御セルが 1 つもないユニットや時点があるときに、計算が止まらないようにするための安全策です。

**Q5. DiDprobit とは何が違うのですか？**

DiDprobit は、$\Pr(Y_{it}=1)=\Phi\bigl((a_i+b_t)/\sigma\bigr)$ と、潜在的な値（正規分布の累積分布関数 $\Phi$ に入れる前の値）の尺度で $a_i+b_t$ を仮定します。確率は必ず 0 と 1 の間に入り、ちょうど 0 や 1 にはならないので、log loss が極端に大きくなりにくいです（§7.3）。平行トレンドを「確率」で仮定するか、「潜在的な値」で仮定するかの違いです。

**Q6. なぜ Naive の正解率がいちばん高いのですか？**

1 の割合が約 0.18 と低いので、「全部 0」と予測するだけで 0.82 当たります。Naive の $\hat c=0.155<0.5$ はまさにそれです。ほかの手法は、一部のセルで 0.5 以上を予測し、そこで外れることがあるので、正解率が少し下がります。1 の割合が 0.5 から遠いデータでは、正解率よりも log loss や ECE の方が、予測の良さをよく表します。

# 付録 A. 出てくる MATLAB 関数のメモ

| 関数・書き方 | 意味 |
|:--|:--|
| `isnan(Y)` | 各要素が NaN なら `true` の論理行列 |
| `Y(mask)` | 論理インデックス。`mask` が `true` の要素を、列優先の縦ベクトルで取り出す |
| `[ii,tt] = find(M)` | `true`（0 でない）要素の行番号と列番号。列優先の順 |
| `x(:)` | 行列を列優先の縦ベクトルにする |
| `reshape(v,p,q)` | 縦ベクトルを列優先で $p\times q$ 行列に戻す |
| `ndgrid(1:p,1:q)` | `ia(i,t)=i`, `ta(i,t)=t` となる番号の行列を 2 つ作る |
| `ones(p,q)` | 全要素が 1 の $p\times q$ 行列 |
| `sparse(I,J,V,m,n)` | `A(I(k),J(k)) = V(k)` の $m\times n$ 疎行列 |
| `speye(P)` | 疎行列の $P\times P$ 単位行列 |
| `[R,flag,S] = chol(H)` | 疎行列のコレスキー分解。$R^\top R=S^\top HS$、成功なら `flag` = 0 |
| `R\b` | $Rx=b$ を解く（逆行列は作らない） |
| `@(b) ...` | 無名関数。`solve(b)` のように呼べる |
| `min(max(x,0),1)` | 要素ごとに [0, 1] に収める（クリップ） |
| `tic` / `toc(t0)` | 計算時間の計測 |
| `ceil(x)` | 切り上げ |
| `accumarray(bin,v,[nb 1])` | `bin` の番号ごとに `v` を合計し、長さ `nb` のベクトルにする |
