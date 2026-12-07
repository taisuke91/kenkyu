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

\needspace{16\baselineskip}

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

\needspace{16\baselineskip}

# 1. 共通の土台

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

  `assign_staggered` の第 3 引数 `conf` = 0 なので、交絡のない完全にランダムな割当です。各ユーザーが確率 0.3 で独立に「処置群」になり（277 人なら平均で約 83 人）、処置群のユーザーは開始週 $T_i$ を $\{16,\dots,31\}$ から一様に選び（$T_0=\lfloor 31/2\rfloor=15$）、$T_i$ 週から最後の 31 週まで `Wpl` = 1 になります。処置の長さは 1〜16 週で平均 8.5 週なので、**プラセボセルの数 $n$ は平均で約 83 × 8.5 ≈ 700** です（実際の数は保存されていません）。プラセボセルはすべて**後半の週**にある、という点が §20 で効いてきます。

  スクリプトの最初（10 行目）で `rng('default')` としているので、この割当は毎回同じです。12/03 と 12/04 の実行で数字が同じなのはこのためです。

- **71〜72 行目**：本当の処置セルを NaN にします。`W` は全部 0 なので、ここでは何も変わりません（`Ycontrol` = `Yobs`）。
- **73 行目**：`Wpl` を処置として、全手法を走らせます（§1.3）。
- **74〜77 行目**：答え合わせ用の「真値」`Dpl` を作ります。`treated` は ATT を計算するセル、`ATT` = 0（プラセボなので本当の効果は 0）、`Y0` は本当の $Y(0)$ です（プラセボセルの $Y(0)$ は、実際に観測した値そのものです）。
- **78 行目**：`causal_metrics` で、各手法の ATT と予測を真値と比べます（§19）。
- **79 行目**：結果を配列にためます。引数の `1,1,1,1` は「パラメータ 1 個、繰り返し 1 回」の意味です。**繰り返しは 1 回だけ**です。
- **81 行目**：表を印字します。これが貼ってもらった表です。


\needspace{20\baselineskip}

\needspace{10\baselineskip}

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

\needspace{10\baselineskip}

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

  「処置セルで実際に観測した値」から「処置がなかったらの予測」を引いて平均します。使うのは**クリップ前の `fit`** です（理由は §22 の Q3）。
- **197 行目**：信用区間は NaN にしておきます。
- **201 行目**：`MU` を設定するのは EB だけなので、Naive と DiD はこの中に入りません。そのため信用区間は NaN のままで、表の `cover` と `len` も NaN になります。


\needspace{10\baselineskip}

## 1.4 `causal_methods.m` の残りの部分（全手法の分岐）

§1.3 では Naive と DiD の分岐だけを見ました。ここで、残りの分岐と、オプションの既定値を見ます。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="56"}
    if ~isfield(opts,'sigma'),    opts.sigma = 1; end
    if ~isfield(opts,'max_rank'), opts.max_rank = 10; end
    if ~isfield(opts,'nmc_EB'),   opts.nmc_EB = 100; end
    if ~isfield(opts,'iter_EB'),  opts.iter_EB = 20; end
    if ~isfield(opts,'ndraw'),    opts.ndraw = 200; end
    if ~isfield(opts,'burnin'),   opts.burnin = 50; end
    if ~isfield(opts,'level'),    opts.level = 0.95; end
    if ~isfield(opts,'quiet'),    opts.quiet = false; end
```


- **56〜63 行目**：`isfield` で、渡されなかったオプションに既定値を入れます。`causal_realdata` の `mopt` も同じ値（`sigma` = 1, `max_rank` = 10, `nmc_EB` = 100, `iter_EB` = 20, `ndraw` = 200, `burnin` = 50）を渡しています。`quiet` は渡していないので `false`（各手法の途中経過を表示する）です。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="78"}
    Xs = standardize(X);
    sigma = opts.sigma;
    max_rank = opts.max_rank;
    nmc_EB = opts.nmc_EB;
    iter_EB = opts.iter_EB;
    ndraw = opts.ndraw;
    burnin = opts.burnin;
    alev = (1-opts.level)/2;
```


- **78 行目**：共変量を標準化します（平均 0、標準偏差 1）。今回は `X = []` なので `Xs = []` です。
- **79〜84 行目**：オプションを短い名前の変数に移します。
- **85 行目**：`alev` = $(1-0.95)/2=0.025$。信用区間の下側の確率です。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="94"}
    feopt = struct('verbose',~opts.quiet);   % *_FE の途中経過の表示
```


- **94 行目**：`*_FE` に渡すオプションです。`verbose` = `~quiet` = `true` なので、`*_FE` はランクごとの途中経過を表示します。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="120"}
            case 'DiDprobit'
                [pred,Mhat] = DiD_probit(Ycf,[],sigma);
                fit = pred;
            case 'DiDprobitX'
                [pred,Mhat] = DiD_probit(Ycf,Xs,sigma);
                fit = pred;
            case 'MCNNM'
                [pred,fit] = MCNNM(Ycf);
            case 'MMGN'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = MMGN(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = MMGN(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'TraceNorm'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = TraceNorm(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = TraceNorm(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'MaxNorm'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = MaxNorm(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = MaxNorm(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'MMGN_FE'
                [pred,Mhat,rnk] = MMGN_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                fit = pred;
            case 'TraceNorm_FE'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = TraceNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);');
                else
                    [pred,Mhat,rnk] = TraceNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                end
                fit = pred;
            case 'MaxNorm_FE'
                [pred,Mhat,rnk] = MaxNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                fit = pred;
```


- **120〜125 行目**：DiDprobit（§6）。`DiD_probit` の 2 つ目の出力は**潜在指標**なので `Mhat` に入れ、ATT 用の `fit` には**確率** `pred` を入れ直します（122 行目）。DiDprobitX は共変量つき（今回は使わない）です。
- **126〜127 行目**：MCNNM（§7）。`fit` はクリップ前の値です。オプションは渡さないので既定値です。
- **128〜148 行目**：MMGN・TraceNorm・MaxNorm（§8〜§10）。`quiet` なら `evalc`（関数が画面に出す文字を文字列に取り込んで捨てる関数）で表示を消して呼び、そうでなければ普通に呼びます。入力は `Ycf`（0/1/NaN）、`ind_omega`（観測かどうかの 0/1 の縦ベクトル、90 行目）、`sigma`、`max_rank` です。3 つ目の出力 `rnk` は選んだランクで、表の `rank` になります。ATT には確率 `pred` を使います（`fit = pred`）。
- **149〜161 行目**：`*_FE`（§12〜§14）。共変量 `Xs` と `feopt` も渡します。`MMGN_FE` と `MaxNorm_FE` は `evalc` を使わず、表示は `feopt.verbose` で切りかえます。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="162"}
            case 'EB1'
                if opts.quiet
                    evalc('[SIGMA,pred,cnt] = EB1(Ycf,nmc_EB,iter_EB);');
                else
                    [SIGMA,pred,cnt] = EB1(Ycf,nmc_EB,iter_EB);
                end
                MU = zeros(p,q);
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            case 'EB2'
                if opts.quiet
                    evalc('[mu,SIGMA,pred,cnt] = EB2(Ycf,nmc_EB,iter_EB);');
                else
                    [mu,SIGMA,pred,cnt] = EB2(Ycf,nmc_EB,iter_EB);
                end
                MU = ones(p,1)*mu';
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            case 'EB3'
                if opts.quiet
                    evalc('[B,SIGMA,pred,cnt,MU] = EB3(Ycf,Xs,nmc_EB,iter_EB);');
                else
                    [B,SIGMA,pred,cnt,MU] = EB3(Ycf,Xs,nmc_EB,iter_EB);
                end
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            otherwise
                error('causal_methods: unknown method %s',name);
        end
```


- **162〜170 行目**：EB1（§15）。出力は $\Sigma$、予測確率、EM の回数です。`MU`（事前平均の行列）は 0 です。`Mhat = norminv(pred,0,sigma)` は、予測確率を probit の尺度に戻した値です。**事後平均 $\mathrm E[m_{it}]$ そのものではありません。**
- **171〜179 行目**：EB2（§16）。`mu`（$q\times1$）を全行に並べて `MU = ones(p,1)*mu'` にします。
- **180〜187 行目**：EB3（§17）。`MU` は EB3 が返します。
- **188〜189 行目**：知らない手法名ならエラーで止めます。

\codelabel{causal/causal_methods.m}

```{.matlab .numberLines startFrom="201"}
        if ~isempty(MU) && ndraw > 0
            draws = EB_ATT_draws(Ycf,Yobs,treated,MU,SIGMA,ndraw,burnin);
            out.draws = draws;
            ci = quantile(draws,[alev 1-alev]);
            out.ci = ci(:)';
        end
        res.(name) = out;
```


- **201 行目**：`MU` が空でない（EB のどれか）で、`ndraw` > 0 のときだけ、信用区間を作ります。
- **202 行目**：`EB_ATT_draws`（§18）で、ATT の事後分布から 200 個の値を引きます。
- **204〜205 行目**：その 2.5% 点と 97.5% 点を、95% 信用区間にします。表の `cover`（区間が真値 0 を含むか）と `len`（区間の幅）はここから計算されます（§19.1）。
- **207 行目**：手法名をフィールド名にして、結果を `res` に入れます。

\needspace{10\baselineskip}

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

\needspace{10\baselineskip}

## 1.6 ランクの選び方（共通の型）と `obj_1bit`

ランク（や罰則の強さ）を選ぶ手法は、どれも同じ手順です。

1. `rng(2022)` で乱数を固定し、観測セルの 80% を学習用、残り 20% を検証用に、無作為に分けます（`randsample`）。
2. ランクの候補 $r$ ごとに、学習用のセルだけであてはめます。
3. 検証用のセルでの対数尤度（$-$`obj_1bit`）を計算し、それが最大の $r$ を選びます（MCNNM だけは二乗誤差が最小の $\lambda$）。
4. 選んだ $r$ で、観測セル全部を使ってあてはめ直します（2. の結果を初期値にします）。

候補は、MMGN・TraceNorm・MaxNorm が $r=1,\dots,10$（ランク 0 は入らない）、`*_FE` が $r=0,\dots,10$ です。検証用の対数尤度を計算する関数が `obj_1bit` です。

\codelabel{comparison_methods/MMGN/obj_1bit.m}

```{.matlab .numberLines startFrom="18"}
    m1 = m(d>0); % entries corresponding to d_ij = 1
    m0 = m(d==0); % entries corresponding to d_ij = 0

    obj = -sum(log(f(m1))) - sum(log(1 - f(m0)));
```


- **18 行目**：`d` は 0/1 の観測（$d=(1+y)/2$）、`m` は潜在指標です。$d=1$ のセルの $m$ を取り出します。
- **19 行目**：$d=0$ のセルの $m$ です。
- **21 行目**：負の対数尤度 $-\sum_{d=1}\log f(m)-\sum_{d=0}\log\bigl(1-f(m)\bigr)$ です。`f` は呼ぶ側が渡す $\Phi(\cdot/\sigma)$ です。0 にならないようにする下限は付いていないので、$d=0$ で $f(m)$ が丸めでちょうど 1 になると（$m/\sigma$ が約 8.3 を超えると）値は無限大になります。その $r$ は選ばれなくなるだけで、止まりはしません。

\needspace{16\baselineskip}

# 2. Naive

## 2.1 コード

Naive に専用のファイルはなく、`causal_methods.m` の 2 行だけです。

```{.matlab .numberLines startFrom="114"}
                pred = mean(Ycf(~isnan(Ycf)))*ones(p,q);
                fit = pred;
```

\needspace{10\baselineskip}

## 2.2 1 行ずつ

**114 行目**は、内側から順に読みます。

1. `~isnan(Ycf)`：NaN でないセル、つまり**制御セル**が `true` の、$p\times q$ の論理行列です。
2. `Ycf(~isnan(Ycf))`：制御セルの値（0 か 1）だけを取り出した縦ベクトルです（論理インデックス。付録 A）。
3. `mean(...)`：その平均 $\hat c$ です。0/1 の平均なので「制御セルのうち 1 の割合」、ここでは「制御セルでの活動率」になります。
4. `*ones(p,q)`：全要素が 1 の $p\times q$ 行列に $\hat c$ を掛けて、**全セルが $\hat c$ の行列**にします。

**115 行目**：`fit` も同じ値にします。$\hat c$ は 0 と 1 の平均なので、はじめから [0, 1] に入っていて、クリップは要りません。

\needspace{10\baselineskip}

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

\needspace{10\baselineskip}

## 2.4 小さな例

ユニット 2 つ、期間 3 つで、ユニット 2 が 3 期目に処置を受けたとします（* が処置セル）。

$$
Y=\begin{pmatrix}0&1&1\\0&0&1^{*}\end{pmatrix},\qquad
\texttt{Ycf}=\begin{pmatrix}0&1&1\\0&0&\mathrm{NaN}\end{pmatrix}
$$

制御セルは 5 つで、1 は 2 つなので $\hat c=2/5=0.4$ です。処置セルの観測値は 1 なので、$\widehat{\mathrm{ATT}}=1-0.4=0.6$ になります。

\needspace{10\baselineskip}

## 2.5 いつ正しいか

Naive が正しく ATT を推定できるのは、**処置セルが全セルからランダムに選ばれている**ときだけです。今回のプラセボ割当では、ユーザーはランダムに選ばれていますが、プラセボセルは**後半の週（16〜31 週）にしかありません**。一方、制御セルには全部の週が入っています。そのため、週によって活動率が違えば、その差がそのまま Naive の ATT に入ります。§20.1 で見るように、今回は後半の週の方が活動率が少し高く、Naive の ATT が +0.022 になりました。

\needspace{16\baselineskip}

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

\needspace{10\baselineskip}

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

と並べると、$(A\theta)_k=a_i+b_t$ になります。$b_1$ は 0 に固定しています（理由は §22 の Q2）。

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

**28 行目**：`max(fit,0)` で 0 より小さい値を 0 に、`min(...,1)` で 1 より大きい値を 1 にします（**クリップ**）。線形モデルの予測は 0〜1 をはみ出すことがあるので、確率として使う `pred` はこの範囲に収めます。ちょうど 0 や 1 になるセルができることが、§20.3 の log loss の話につながります。

\needspace{10\baselineskip}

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

です。$\hat a_i$ は「そのユニットの、時点の効果を引いた平均」です。この式は §20.3 で使います。

全セルが観測されている（欠測がない）場合は、答えが「行の平均 ＋ 列の平均 - 全体の平均」という閉じた形になります。処置セルを抜くと行列に穴が開くので、閉じた形にはならず、連立方程式を解く必要があります。それを §4・§5 の部品が行います。

**行列補完としての意味。** 補完に使う行列 $\hat a\mathbf 1^\top+\mathbf 1\hat b^\top$ は、ランク 1 の行列 2 つの和なので、ランク 2 以下です。MMGN や TraceNorm は「低ランクなら何でもよい」行列で埋めますが、DiD は「行の効果 ＋ 列の効果」という特別なランク 2 の形だけで埋めます。

**平行トレンドの意味。** モデルが $Y_{it}(0)=a_i+b_t+e_{it}$ なら、どのユニットも、時点の変化 $b_t$ は共通で、違うのは水準 $a_i$ だけです。言いかえると、処置がなければ、どのユニットの $Y(0)$ も**平行に動く**ということです。これが DiD の仮定です。

\needspace{10\baselineskip}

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

**予測がちょうど 0 になる例。** $Y$ の 1 行目を $(1,1,0)$ に変えると、$\hat a_1=1$、$\hat b_2=0$、$\hat a_2=0$、$\hat b_3=-1$ となり、処置セルの `fit` は $0+(-1)=-1$、`pred` は 0 です。もし本当の $Y(0)$ が 1 なら、このセルの log loss は $-\log 10^{-12}\approx 27.6$ になります（§19、§20.3）。

\needspace{16\baselineskip}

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

\needspace{10\baselineskip}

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

\needspace{10\baselineskip}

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

\needspace{16\baselineskip}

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

\needspace{10\baselineskip}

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

\needspace{10\baselineskip}

## 5.3 リッジはこのデータで効くか

効きません。$A^\top A$ が逆行列を持たないのは、たとえば「制御セルが 1 つもないユニット」（1 期目から処置を受けたユニット）や「制御セルが 1 つもない時点」があるときです。今回のプラセボ割当では、処置群のユーザーにも 1〜15 週の制御セルがあり、どの週にも処置を受けないユーザー（約 7 割）がいるので、$A^\top A$ はもともと逆行列を持ちます。$10^{-10}$ のリッジが結果に与える影響は、表の桁では見えません。

もし制御セルが 1 つもないユニットがあると、$A$ のその列は全部 0 になり、$H$ の対角はリッジの $10^{-10}$ だけになります。その $\hat a_i$ は 0 になり、そのユニットの予測は $\hat b_t$ だけになります。


\needspace{16\baselineskip}

# 6. DiDprobit（`DiD_probit.m` と `fe_probit.m`）

## 6.1 何をする手法か

DiD の probit 版です。制御セルで

$$
\Pr(Y_{it}=1)=\Phi\bigl((a_i+b_t)/\sigma\bigr)
$$

をあてはめ、処置セルの $\Pr(Y_{it}(0)=1)$ を補完します。平行トレンドを、確率ではなく**潜在指標の尺度**で仮定します。パラメータ $\theta=(a_1,\dots,a_p,b_2,\dots,b_q)$ は、**罰則つき対数尤度**

$$
\ell_\lambda(\theta)=\sum_{(i,t)\in\mathcal O}\Bigl[Y_{it}\log\Phi(\eta_{it})+(1-Y_{it})\log\bigl(1-\Phi(\eta_{it})\bigr)\Bigr]-\frac{\lambda}{2}\lVert\theta\rVert^2,
\qquad \eta_{it}=\frac{a_i+b_t}{\sigma}
$$

を**最大化**して決めます（$\lambda=0.01$）。罰則（リッジ）が要る理由は §6.4 です。

\needspace{10\baselineskip}

## 6.2 `DiD_probit.m` を 1 行ずつ

（1〜20 行目は宣言とコメントです。）

\codelabel{causal/DiD_probit.m}

```{.matlab .numberLines startFrom="21"}
    if nargin < 3 || isempty(sigma)
        sigma = 1;
    end
    if nargin < 4 || isempty(lambda)
        lambda = 1e-2;
    end
    [p,q] = size(Y);
    obs = ~isnan(Y);
    [ii,tt] = find(obs);
    A = fe_design(ii,tt,p,q,X);
    theta = fe_probit(Y(obs),A,[],sigma,lambda);
    [ia,ta] = ndgrid(1:p,1:q);
    fit = reshape(fe_design(ia(:),ta(:),p,q,X)*theta,p,q);
    pred = normcdf(fit,0,sigma);
```


- **21〜26 行目**：既定値です。$\sigma=1$、$\lambda=0.01$。`causal_methods` は `sigma` だけ渡すので、$\lambda$ は 0.01 です。
- **27〜30 行目**：`DiD_impute` の 19〜23 行目と同じです（§3.2）。制御セルの番号と、計画行列 $A$（$A\theta=a_i+b_t$）を作ります。
- **31 行目**：`fe_probit`（§6.3）で $\hat\theta$ を求めます。`Y(obs)` は 0/1 の値、3 つ目の引数 `[]` は「オフセット（足しておく既知の値）なし」です。
- **32〜33 行目**：全セルの潜在指標 $\hat a_i+\hat b_t$ を作ります（`DiD_impute` の 26〜27 行目と同じ）。これが 2 つ目の出力で、`causal_methods` では `Mhat` になります。
- **34 行目**：`normcdf(fit,0,sigma)` $=\Phi(\text{fit}/\sigma)$ で確率に直します。必ず 0 と 1 の間で、ちょうど 0 にはなりません。

\needspace{10\baselineskip}

## 6.3 `fe_probit.m` を 1 行ずつ

（1〜20 行目は宣言とコメントです。）このあと `*_FE` からも呼ばれる、probit 回帰の関数です。

\codelabel{causal/fe_probit.m}

```{.matlab .numberLines startFrom="21"}
    n = numel(y);
    P = size(Aobs,2);
    if nargin < 3 || isempty(offset), offset = zeros(n,1); end
    if nargin < 4 || isempty(sigma),  sigma = 1; end
    if nargin < 5 || isempty(lambda), lambda = 1e-2; end
    if nargin < 6 || isempty(theta0), theta0 = zeros(P,1); end
    if nargin < 7 || isempty(maxit),  maxit = 100; end
    if nargin < 8 || isempty(tol),    tol = 1e-8; end
    y = y(:);
    offset = offset(:);
    theta = theta0(:);
    f_old = penloglik(theta,Aobs,y,offset,sigma,lambda);
```


- **21〜22 行目**：観測の数 $n$ と、パラメータの数 $P$ です。
- **23〜28 行目**：既定値です。オフセット 0、$\sigma=1$、$\lambda=0.01$、初期値 $\theta=0$、最大 100 回、収束の判定 $10^{-8}$。
- **29〜31 行目**：縦ベクトルにそろえます。
- **32 行目**：出発点での目的関数 $\ell_\lambda$（59 行目の `penloglik`）です。**大きいほどよい**関数です。

\codelabel{causal/fe_probit.m}

```{.matlab .numberLines startFrom="33"}
    for it=1:maxit
        eta = (offset+Aobs*theta)/sigma;
        R1 = sqrt(2/pi)./erfcx(-eta/sqrt(2));  % phi(eta)/Phi(eta)
        R0 = sqrt(2/pi)./erfcx(eta/sqrt(2));   % phi(eta)/(1-Phi(eta))
        s = y.*R1-(1-y).*R0;
        w = R1.*R0;
        g = Aobs'*s/sigma-lambda*theta;
        H = Aobs'*spdiags(w,0,n,n)*Aobs/sigma^2+lambda*speye(P);
        step = H\g;
```


- **34 行目**：$\eta=(\text{offset}+A\theta)/\sigma$ です。
- **35 行目**：$R_1=\phi(\eta)/\Phi(\eta)$ です。`erfcx(x)` $=e^{x^2}\mathrm{erfc}(x)$（拡大した相補誤差関数）を使うと、$\Phi(\eta)=\tfrac12 e^{-\eta^2/2}\,\mathrm{erfcx}(-\eta/\sqrt2)$、$\phi(\eta)=e^{-\eta^2/2}/\sqrt{2\pi}$ なので、比は $\sqrt{2/\pi}/\mathrm{erfcx}(-\eta/\sqrt2)$ になります。$e^{-\eta^2/2}$ が分子と分母で消えるので、$\eta=-40$ のように $\Phi(\eta)$ が 0 に丸められる場合でも、$0/0$ にならずに計算できます。
- **36 行目**：$R_0=\phi(\eta)/\bigl(1-\Phi(\eta)\bigr)$ を同じように計算します。
- **37 行目**：$s=\partial(\text{対数尤度})/\partial\eta$ です。$y=1$ のセルは $R_1$、$y=0$ のセルは $-R_0$ です。
- **38 行目**：$w=R_1R_0=\phi^2/\bigl(\Phi(1-\Phi)\bigr)$。1 観測あたりの**フィッシャー情報量**（対数尤度の曲がり具合の期待値）です。
- **39 行目**：勾配 $g=A^\top s/\sigma-\lambda\theta$ です（$\partial\eta/\partial\theta=A/\sigma$ の連鎖律と、罰則の微分）。
- **40 行目**：$H=A^\top\mathrm{diag}(w)A/\sigma^2+\lambda I$。フィッシャー情報量 ＋ リッジです。`spdiags` は対角行列を疎行列で作ります。
- **41 行目**：$H^{-1}g$ を一歩分の動きにします。**フィッシャー・スコアリング**（ヘッセ行列を期待値で置きかえたニュートン法）です。

\codelabel{causal/fe_probit.m}

```{.matlab .numberLines startFrom="42"}
        t = 1;
        f_new = penloglik(theta+t*step,Aobs,y,offset,sigma,lambda);
        while f_new < f_old && t > 1e-6
            t = t/2;
            f_new = penloglik(theta+t*step,Aobs,y,offset,sigma,lambda);
        end
        if f_new < f_old
            break;
        end
        theta = theta+t*step;
        if abs(f_new-f_old) < tol*(1+abs(f_old))
            break;
        end
        f_old = f_new;
    end
```


- **42〜47 行目**：直線探索です。まず歩幅 $t=1$ を試し、目的関数が**下がってしまう**（悪くなる）あいだは $t$ を半分にします（$10^{-6}$ まで）。
- **48〜50 行目**：いちばん小さい歩幅でも良くならなければ、もう改善できない（収束した）とみなして止めます。
- **51 行目**：動かします。
- **52〜54 行目**：目的関数の相対変化が $10^{-8}$ 未満なら止めます。
- **55 行目**：次の回のために値を更新します。

\codelabel{causal/fe_probit.m}

```{.matlab .numberLines startFrom="59"}
function f = penloglik(th,A,y,offset,sigma,lambda)
    e = (offset+A*th)/sigma;
    f = sum(y.*logPhi(e)+(1-y).*logPhi(-e))-lambda/2*(th'*th);
end

function v = logPhi(x)
    v = zeros(size(x));
    k = x < 0;
    v(k) = log(0.5)+log(erfcx(-x(k)/sqrt(2)))-x(k).^2/2;
    v(~k) = log(0.5*erfc(-x(~k)/sqrt(2)));
end
```


- **59〜62 行目**：目的関数 $\ell_\lambda$ です。$1-\Phi(e)=\Phi(-e)$ なので、$\log(1-\Phi(e))$ を `logPhi(-e)` で計算します。
- **64〜69 行目**：$\log\Phi(x)$ を安全に計算します。$x<0$ では $\log\Phi(x)=\log\tfrac12+\log\mathrm{erfcx}(-x/\sqrt2)-x^2/2$ と書きかえて、$\Phi(x)$ が 0 に丸められて $\log 0$ になるのを防ぎます。$x\ge0$ ではそのまま計算します。

\needspace{10\baselineskip}

## 6.4 なぜリッジ $\lambda$ が要るか

たとえば、プラセボ群のユーザーで、制御期間（前半の週）に一度も活動しなかった人がいるとします。そのユーザーの制御セルは全部 $Y=0$ なので、$a_i$ を小さくするほど尤度は上がり続け、最尤推定値は $a_i=-\infty$ になってしまいます（**完全分離**）。罰則 $\tfrac{\lambda}{2}a_i^2$ を引いておくと、有限の値で止まります。$\lambda$ が小さいほど、$a_i$ は大きくマイナスに振れ、そのユーザーの予測確率は 0 に近くなります。この差が表の log loss に出ます（§20.5）。`DiD_probit` は $\lambda=0.01$、`*_FE` は $\lambda=1$ です（`CAUSAL_CODE_GUIDE` §6 で指摘済み）。

\needspace{16\baselineskip}

# 7. MCNNM（`MCNNM.m`）

## 7.1 何をする手法か

Athey ら（2021）の行列補完です。0/1 を数として扱い（線形の型）、

$$
\min_{L,a,b}\ \frac12\sum_{(i,t)\in\mathcal O}\bigl(Y_{it}-L_{it}-a_i-b_t\bigr)^2+\lambda\lVert L\rVert_*
$$

を解きます。$\lVert L\rVert_*$ は**核ノルム**（特異値の和）で、ランクの代わりに使う凸な罰則です。これを大きく罰すると $L$ は低ランクになります。固定効果 $a_i,b_t$ には罰則をかけません。$\lambda$ は、観測の 20% を取り分けた二乗誤差で選びます。予測は [0, 1] にクリップします（`pred`）。

\needspace{10\baselineskip}

## 7.2 1 行ずつ

（1〜21 行目は宣言とコメントです。）

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="22"}
    if nargin < 2
        opts = struct();
    end
    if ~isfield(opts,'rate'),      opts.rate = 0.8; end
    if ~isfield(opts,'seed'),      opts.seed = 2022; end
    if ~isfield(opts,'nlam'),      opts.nlam = 10; end
    if ~isfield(opts,'lam_ratio'), opts.lam_ratio = 1e-3; end
    if ~isfield(opts,'maxiters'),  opts.maxiters = 300; end
    if ~isfield(opts,'tol'),       opts.tol = 1e-6; end
    [p,q] = size(Y);
    obs = ~isnan(Y);
```


- **22〜30 行目**：既定値です。学習用の割合 0.8、乱数の種 2022、$\lambda$ の候補 10 個、最小の $\lambda$ は最大の $10^{-3}$ 倍、内側の反復は最大 300 回、収束の判定 $10^{-6}$。
- **31〜32 行目**：大きさと、制御セル `obs`（論理行列）です。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="34"}
    % training / test split of the observed entries
    rng(opts.seed);
    omega = find(obs);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    obs_tr = false(p,q);
    obs_tr(loc_train) = true;
    obs_te = false(p,q);
    obs_te(loc_test) = true;
```


- **35〜42 行目**：§1.6 の 80/20 分割です。`obs_tr` が学習用、`obs_te` が検証用の論理行列です。35 行目の `rng` は、MATLAB 全体の乱数の状態を書きかえます（§21）。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="44"}
    % lambda grid
    [a,b] = twfe_means(Y,obs_tr,zeros(p,1),zeros(1,q),50);
    R = zeros(p,q);
    F = a*ones(1,q)+ones(p,1)*b;
    R(obs_tr) = Y(obs_tr)-F(obs_tr);
    lam_max = max(svd(R));
    lams = lam_max*logspace(0,log10(opts.lam_ratio),opts.nlam);
```


- **45 行目**：学習用セルで、$L=0$ として固定効果だけをあてはめます（`twfe_means` を 50 往復）。
- **46〜48 行目**：その残差 $R$（学習用セルだけ。ほかは 0）を作ります。
- **49 行目**：$\lambda_{\max}=$ $R$ の最大特異値です。$\lambda\ge\lambda_{\max}$ だと、最初の一歩で特異値が全部 0 に切られ $L=0$ になるので、候補の上端にします。
- **50 行目**：$\lambda_{\max}$ から $\lambda_{\max}\times10^{-3}$ まで、対数で等間隔に 10 個並べます（`logspace`）。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="52"}
    % select lambda on the test entries (warm starts along the path)
    L = zeros(p,q);
    best = inf;
    kbest = 1;
    L_best = L;
    a_best = a;
    b_best = b;
    for k=1:opts.nlam
        [L,a,b] = mcnnm_fit(Y,obs_tr,lams(k),L,a,b,opts.maxiters,opts.tol);
        F = L+a*ones(1,q)+ones(p,1)*b;
        mse = mean((Y(obs_te)-F(obs_te)).^2);
        if mse < best
            best = mse;
            kbest = k;
            L_best = L;
            a_best = a;
            b_best = b;
        end
    end
    lambda_opt = lams(kbest);
```


- **53〜58 行目**：記録用の変数の初期化です。
- **59〜70 行目**：$\lambda$ を大きい方から順に、前の解を初期値にしてあてはめ（**ウォームスタート**）、検証用セルの二乗誤差 `mse` がいちばん小さいものを記録します。
- **71 行目**：選んだ $\lambda$ です。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="73"}
    % refit on all observed entries
    [L,a,b] = mcnnm_fit(Y,obs,lambda_opt,L_best,a_best,b_best,opts.maxiters,opts.tol);
    fit = L+a*ones(1,q)+ones(p,1)*b;
    pred = min(max(fit,0),1);
```


- **74 行目**：選んだ $\lambda$ で、制御セル全部を使ってあてはめ直します。
- **75 行目**：`fit` $=L+a_i+b_t$（クリップ前）。
- **76 行目**：[0, 1] にクリップして `pred` にします（`DiD_impute` の 28 行目と同じ）。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="79"}
function [L,a,b] = mcnnm_fit(Y,obs,lambda,L,a,b,maxiters,tol)
    [p,q] = size(Y);
    for it=1:maxiters
        [a,b] = twfe_means(Y-L,obs,a,b,3);
        F = a*ones(1,q)+ones(p,1)*b;
        T = L;
        T(obs) = Y(obs)-F(obs);
        [U,S,V] = svd(T,'econ');
        s = max(diag(S)-lambda,0);
        k = s > 0;
        L_new = U(:,k)*diag(s(k))*V(:,k)';
        rel = norm(L_new-L,'fro')^2/max(norm(L,'fro')^2,eps);
        L = L_new;
        if rel < tol
            break;
        end
    end
end
```


`mcnnm_fit` は、$\lambda$ を決めたときの本体です。

- **82 行目**：$L$ を固定して、$Y-L$ に固定効果をあてはめます（`twfe_means` を 3 往復。前回の $a,b$ から続けます）。
- **83 行目**：$F_{it}=a_i+b_t$ の行列です。
- **84〜85 行目**：$T=L$ とし、**観測セルだけ** $Y-F$ に置きかえます。観測していないセルは、今の $L$ で埋めたままです（**soft-impute** と呼ばれる考え方）。
- **86〜89 行目**：$T$ を特異値分解し、特異値をそれぞれ $\lambda$ だけ小さくして、負になったものは 0 にします（**ソフトしきい値**）。残った成分で $L$ を作り直します。$\tfrac12\lVert T-L\rVert_F^2+\lambda\lVert L\rVert_*$ の最小解がちょうどこれです（核ノルムの近接写像）。観測していないセルは $T=L$ なので誤差 0 として扱われ、1 回ごとに元の目的関数が下がります。
- **90〜94 行目**：$L$ の相対変化が $10^{-6}$ 未満なら止めます。

\codelabel{causal/MCNNM.m}

```{.matlab .numberLines startFrom="98"}
function [a,b] = twfe_means(R,obs,a,b,sweeps)
% two-way fixed effects of R on the observed entries (backfitting)
    [p,q] = size(R);
    R(~obs) = 0;
    no_r = max(sum(obs,2),1);
    no_c = max(sum(obs,1),1);
    for s=1:sweeps
        a = sum((R-ones(p,1)*b).*obs,2)./no_r;
        b = sum((R-a*ones(1,q)).*obs,1)./no_c;
    end
end
```


`twfe_means` は、固定効果を交互に平均で求める関数です（**バックフィッティング**）。

- **101 行目**：観測していないセルを 0 にします（すぐ下で `.*obs` を掛けて除くので、値は何でもよい）。
- **102〜103 行目**：行・列ごとの観測数です（0 で割らないよう最小 1）。
- **104〜107 行目**：$a_i=$「行 $i$ の観測セルでの $R-b_t$ の平均」、$b_t=$「列 $t$ の観測セルでの $R-a_i$ の平均」を交互にくり返します。これは二元固定効果の最小二乗の正規方程式（§3.3）を、ガウス・ザイデル法で解いていることになり、最小二乗解に近づきます。$b_1=0$ の固定はしていませんが、使うのは $a_i+b_t$ の和だけなので問題ありません。

\needspace{10\baselineskip}

## 7.3 DiD との関係

$\lambda\ge\lambda_{\max}$ なら $L=0$ で、MCNNM は（`twfe_means` の往復が十分なら）DiD と同じになります。$\lambda$ を小さくすると、DiD に低ランクの交互作用 $L$ が足されます。表では MCNNM の bias 0.0420 が DiD の 0.0434 に近いので、選ばれた $\lambda$ では $L$ が小さかった可能性があります（選んだ $\lambda$ は `causal_methods` に返されず、保存もされていないので確かめられません）。log loss が大きい（0.93）のは、DiD と同じく予測を 0 にクリップするためと考えられます（§20.3）。

\needspace{16\baselineskip}

# 8. MMGN

## 8.1 何をする手法か

潜在指標を $M=UV^\top$（$U$ は $p\times r$、$V$ は $q\times r$）とおき、ランク $r$ の中で負の対数尤度 $\ell(M)$（§1.5）を小さくします。名前は、**MM**（majorization-minimization：目的関数を上から押さえる 2 次式を作って、それを小さくする）と **GN**（Gauss-Newton：$UV^\top$ を 1 次式で近似して最小二乗を解く）から来ています。コードの作者はコメントによると Xiaoqian Liu（2023 年 12 月）です。ファイルの呼び出しは `MMGN.m` → `MMGN_probit_auto.m`（ランクの選択）→ `MMGN_probit.m`（ランクを決めたときの本体）です。

\needspace{10\baselineskip}

## 8.2 `MMGN.m`（入口）

\codelabel{MMGN.m}

```{.matlab .numberLines startFrom="1"}
function [pred_MMGN,Mhat_MMGN,rank_MMGN] = MMGN(Y,ind_omega,sigma,max_rank)
    opts = [];
    opts.rSeq = 1:max_rank;
    X = Y;
    X(X==0) = -1;
    X(isnan(X)) = 0;
    [U,V,rank_MMGN] = MMGN_probit_auto(X,ind_omega,sigma,zeros(size(X)),opts);
    Mhat_MMGN = U*V';
    pred_MMGN = normcdf(U*V');
end
```


- **1 行目**：入力は `Ycf`（0/1/NaN）、`ind_omega`、`sigma`、`max_rank` です。出力は予測確率・潜在指標・選んだランクです。
- **2〜3 行目**：ランクの候補を $1,\dots,10$ にします。ほかのオプションは既定値です（§8.3）。
- **4〜6 行目**：0 を $-1$ に、NaN を 0 にします（$+1/-1/0$ の符号化。0 は「観測なし」）。**この順番が大事**で、先に NaN を 0 にすると、そのセルが次の行で $-1$ にされてしまいます。
- **7 行目**：本体を呼びます。4 つ目の引数は「真の行列」で、シミュレーションで誤差を記録するためのものです。ここでは 0 の行列を渡しているので、記録される誤差に意味はありません（結果には影響しません）。
- **8 行目**：潜在指標 $\hat M=UV^\top$ です。
- **9 行目**：予測確率です。`normcdf(U*V')` は $\Phi(\hat M)$ で、$\sigma$ を渡していません。$\sigma=1$ の今は問題ありません（§21）。

\needspace{10\baselineskip}

## 8.3 `MMGN_probit_auto.m`（ランクの選択）

（1〜50 行目は宣言とコメントです。入力・出力の説明と、作者名です。）

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="51"}
    if ~exist('opts','var')
        opts = [];
    end
    opts = setDefaults(opts); %下で定義
    % for MMGN
    maxiters = opts.maxiters;
    tol = opts.tol;
    solver = opts.solver;
    stopping = opts.stopping;
    alpha0 = opts.alpha0;
    % for selecting r
    rSeq = opts.rSeq;
    numR = length(rSeq);
    seed  = opts.seed;
    rate = opts.rate;
```


- **51〜54 行目**：オプションが無ければ空にして、`setDefaults`（142〜185 行目）で既定値を入れます。既定値は、ランクの候補 1〜5（`MMGN.m` が 1〜10 で上書き）、最大 100 回、`tol` $=10^{-4}$、連立方程式の解き方 `'PCG'`、止め方 `'objective'`（目的関数の相対変化）、乱数の種 2022、学習用の割合 0.8、最初の歩幅 1 です。
- **56〜65 行目**：オプションを変数に移します。

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="69"}
    f      = @(x) normcdf(x,0,sigma);
    %fprime = @(x) normpdf(x,0,sigma);
    [m, n] = size(Y);
```


- **69 行目**：$f(x)=\Phi(x/\sigma)$。
- **71 行目**：大きさです（このファイルでは行数 `m`、列数 `n`）。

（74〜81 行目は、ランクごとの結果を残す入れ物の準備です。）

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="84"}
    rng(seed);
    omega = find(ind_omega); %観測したindex
    loc_train = randsample(omega, ceil(rate*length(omega)));
    loc_test =  setdiff(omega, loc_train);
    ind_train = zeros(m*n, 1);
    ind_train(loc_train)=1; %trainデータのみ1のベクトル
    ind_test = zeros(m*n, 1);
    ind_test(loc_test)=1; %testデータのみ1のベクトル
```


- **84〜91 行目**：§1.6 の 80/20 分割です。`ind_train`, `ind_test` は、学習用・検証用のセルが 1 の縦ベクトルです。

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="94"}
    [UU,S,VV] = svd(Y);
    D = (1+Y)/2;
    d = D(ind_test>0);

    rhat = 1;
    mll = -inf; %maximum likelihood
    U00 = UU(:, 1)*sqrt(S(1, 1));
    V00 = VV(:, 1)*sqrt(S(1, 1));
```


- **94 行目**：$\pm1/0$ の行列 $Y$ を特異値分解します（初期値用）。**検証用のセルも入った $Y$** です（§21）。
- **95〜96 行目**：$D=(1+Y)/2$ で $+1\to1$、$-1\to0$ に戻し、検証用セルの値 `d` を取り出します。
- **98〜101 行目**：選んだランクと最大の対数尤度の初期値、それにランク 1 の予備の初期値です。

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="103"}
    for k = 1:numR
        % set the estimated r in this loop
        r = rSeq(k);
        % initialization according to r
        U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
        V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));

        [U, V, relerr] = MMGN_probit(Y, ind_train, sigma, r, U0, V0, M, 'maxiters',maxiters, 'tol',tol,...
                                              'solver',solver,'stopping',stopping ,'alpha0', alpha0);
        %↑条件を満たしたU,Vに

        Mhat = U*V';
        outs.Mcell{k,1} = Mhat;
        outs.CVrelerr(k, 1) = relerr(end); % this is the rel error on the whole matrix

        % compute the log-likelihood on the testing set
        outs.CVloglik(k, 1) = -obj_1bit(d, Mhat(ind_test>0), f);

        % for the overall
        if outs.CVloglik(k, 1)>mll
            rhat = r;
            mll = outs.CVloglik(k, 1);
            U00 = U;
            V00 = V;
        end
    end
```


- **105〜108 行目**：ランク $r$ の初期値です。上位 $r$ 個の特異値 $S$ の平方根を $U$ と $V$ に半分ずつ掛けると、$U_0V_0^\top$ が $Y$ の最良のランク $r$ 近似になります。
- **110〜111 行目**：学習用セル（`ind_train`）だけで、ランク $r$ の MMGN を解きます（§8.4）。
- **114〜116 行目**：結果を残します（`relerr` は 0 行列との比なので意味はありません）。
- **119 行目**：検証用セルでの対数尤度です（`obj_1bit` の符号を反対にしたもの）。
- **122〜127 行目**：いちばん大きければ、そのランクと $U,V$ を覚えます。

\codelabel{comparison_methods/MMGN/MMGN_probit_auto.m}

```{.matlab .numberLines startFrom="131"}
    [U, V, relerr, relchange, obj] = MMGN_probit(Y, ind_omega, sigma, rhat, U00, V00, M, 'maxiters',maxiters, 'tol',tol,...
                                                    'solver',solver,'stopping',stopping, 'alpha0', alpha0);

    % save the outputs
    err = relerr(end);
    outs.errSeq = relerr;
    outs.relchange = relchange;
    outs.obj = obj;
```


- **131〜132 行目**：選んだランクで、観測セル全部（`ind_omega`）を使ってあてはめ直します。初期値は 2. で覚えた $U,V$ です。
- **135〜138 行目**：記録を出力に入れます。

\needspace{10\baselineskip}

## 8.4 `MMGN_probit.m`（本体）

### 考え方：MM と GN

1 セルの損失を $g(m)=-\log f(ym)$（$f=\Phi(\cdot/\sigma)$）とします。probit では $g$ の 2 階微分が $L=1/\sigma^2$ 以下なので、今の値 $m_0$ のまわりで

$$
g(m)\le g(m_0)+g'(m_0)(m-m_0)+\frac{L}{2}(m-m_0)^2
$$

と、上から 2 次式で押さえられます（MM）。右辺を全観測セルで足したものを最小にする $M$ は、$M_0+X$ です。ここで

$$
x_{it}=-\frac{g'(m_0)}{L}=\frac{1}{L}\,\frac{y_{it}\,f'(m_{0,it})}{f(y_{it}m_{0,it})}
$$

で、これが「次に $M$ をどれだけ動かしたいか」の目標です。ただし $M$ は $UV^\top$ の形でなければいけないので、$(U+dU)(V+dV)^\top\approx UV^\top+dU\,V^\top+U\,dV^\top$ と 1 次近似して、

$$
\min_{dU,dV}\ \sum_{(i,t)\in\mathcal O}\Bigl(x_{it}-\bigl(dU\,V^\top+U\,dV^\top\bigr)_{it}\Bigr)^2
$$

という最小二乗を解きます（GN）。最後に、歩幅 $\alpha$ を直線探索で決めて $U+\alpha\,dU$、$V+\alpha\,dV$ に動かします。

### 1 行ずつ

（1〜47 行目は宣言とコメントです。）

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="48"}
params = inputParser;
params.addParameter('tol', 1e-4, @isscalar);
params.addParameter('maxiters', 1e2, @(x) isscalar(x) & x > 0);
params.addParameter('solver', 'PCG', @(x) ischar(x)||isstring(x));
params.addParameter('stopping', 'objective', @(x) ischar(x)||isstring(x));
params.addParameter('alpha0', 1, @isscalar); %  the initial stepsize of GN
params.parse(varargin{:});

%% Copy from params object.
tol = params.Results.tol;
maxiters = params.Results.maxiters;
solver = params.Results.solver;
stopping = params.Results.stopping;
alpha0 = params.Results.alpha0;
```


- **48〜54 行目**：`inputParser` で、名前と値の組で渡されたオプションを読みます（既定値：`tol` $10^{-4}$、最大 100 回、`'PCG'`、`'objective'`、最初の歩幅 1）。
- **57〜61 行目**：変数に移します。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="63"}
[m, n] = size(Y);
y = Y(ind_omega>0); % vector of binary observations
d = (1+y)/2;  % vector of observations in the Delta matrix in the objective function
% this can avoid replicate extractions from Delta whenever computing the
% objective value in the process of the algorithm since d is fixed
P = speye(m*n);
P(ind_omega==0, :)=[];

if strcmp(solver,'LSQR')
    omega = find(ind_omega);
    omega = int32(sort(omega)); % in case it is not sorted and not converted to integer
    nv = length(omega);
end

f      = @(x) normcdf(x,0,sigma);
fprime = @(x) normpdf(x,0,sigma);
```


- **64 行目**：観測セルの $\pm1$ を縦ベクトルにします（列優先）。
- **65 行目**：0/1 に直したもの $d$ です（目的関数で使い回します）。
- **68〜69 行目**：$P$ は、$pq\times pq$ の単位行列から観測していないセルの行を消した**選択行列**です。$P$ を掛けると観測セルだけを取り出し、$P^\top$ を掛けると全セルの位置に戻せます。
- **71〜75 行目**：`'LSQR'` を選んだときの準備です。今回は `'PCG'` なので使いません。
- **77〜78 行目**：$f$ と $f'$ です。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="80"}
%% Initialization
Mhat_last = U0*V0';
mhat_last = Mhat_last(ind_omega>0); % extracting entries from mhat here is useful for constructing x in the LS problem
obj_last = obj_1bit(d, mhat_last, f);

% parameters for backtracking
beta = 0.5;
gamma = 0.9;
L = 1/sigma^2; % this is specific to the probit model

%% allocate memeroy for outputs
obj = nan(maxiters, 1);
relerr = nan(maxiters, 1);
relchange = nan(maxiters, 1);
dec = nan(maxiters, 1);  %decrease in the objective value
alphas = nan(maxiters, 1); % stepsize
nBacktracks = nan(maxiters, 1);  % number of backtracking iteration
```


- **81〜83 行目**：初期値での $M$、その観測セルの値、目的関数です。
- **86〜87 行目**：直線探索の定数です。$\beta=0.5$ は「十分に下がったか」の判定の係数、$\gamma=0.9$ は歩幅を縮める割合です。
- **88 行目**：$L=1/\sigma^2$（2 階微分の上限）です。
- **91〜96 行目**：記録用の入れ物です。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="99"}
for iter = 1:maxiters
    %=======line 3:
    %=======construct X
    x = (1/L)*y.*fprime(mhat_last)./f(y.*mhat_last);
```


- **102 行目**：MM の目標 $x$ を観測セルで計算します（上の式）。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="104"}
    %======line 4:
    if strcmp(solver,'LSQR')
        %====== construct J in the LS problem
        [rowind, colind, vals] = build_sparse(U0, V0, omega);
        Phi = sparse(rowind,colind,vals,nv,R*(m+n));
        %====== solve the LS problem
        [eta, flag] = lsqr(Phi, x, 1e-4);
    else
        %====== construct b in PCG
        X = reshape(P'*x, [m, n]);
        A1 = X*V0;
        A2 = U0'*X;
        b = [A1(:) ; A2(:)];
        %====== solve the LS problem by PCG
        [eta, flag] = pcg(@afun,b, 1e-2);
    end
```


- **113 行目**：$x$ を $p\times q$ の行列 $X$ に戻します（観測していないセルは 0）。
- **114〜116 行目**：最小二乗の正規方程式 $J^\top J\eta=J^\top x$ の右辺 $J^\top x$ です。$\sum_{\mathcal O}x\,(dU\,V^\top+U\,dV^\top)$ を $dU$ で微分すると $XV$、$dV^\top$ で微分すると $U^\top X$ なので、この 2 つを縦に並べます。
- **118 行目**：`pcg`（前処理つき共役勾配法。大きな連立方程式を、行列を作らずに反復で解く方法）で $J^\top J\eta=b$ を解きます。$J^\top J$ を掛ける計算は `afun`（186 行目）が行います。許す誤差は $10^{-2}$ で、反復の上限は MATLAB の既定（$\min(\text{未知数の数},20)$）です。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="121"}
    %===== get du and dv
    du = eta(1:m*R);
    dv = eta(m*R+1:end);

    %======line 6:
    %====== recover dU and dV
    dU = reshape(du, [m, R]);
    dV = reshape(dv, [R, n])';
```


- **122〜128 行目**：解 $\eta$ を $dU$（$p\times r$）と $dV$（$q\times r$）に分けます。2 つ目のかたまりは `afun` の中で $r\times q$（$=dV^\top$）として扱っているので、転置して $dV$ にします。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="130"}
    %====line 7:
    %====update U and V with stepsize alpha chosen by backtracking
    alpha = alpha0;
    U1 = U0 + alpha*dU;
    V1 = V0 + alpha*dV;

    %=== compute dU*V+U*dV in the backtracking condition, see eqn (B.5)
    G = dU*V0' + U0*dV';
    g = G(ind_omega>0);
    %===
    dec(iter) = -L*sum(x.*g);   % see eqn(B.9) and the defination of x

    %=== start backtracking
    nBacktrack = 0;
    Mhat = U1*V1';
    mhat = Mhat(ind_omega>0);
    obj_new = obj_1bit(d, mhat, f);
    while (obj_new > obj_last + beta*alpha*dec(iter)) && (nBacktrack <=100)
        alpha = gamma*alpha;
        U1 = U0 + alpha*dU;
        V1 = V0 + alpha*dV;
        Mhat = U1*V1';
        mhat = Mhat(ind_omega>0);
        obj_new = obj_1bit(d, mhat, f);
        nBacktrack = nBacktrack + 1;
    end
```


- **132〜134 行目**：まず歩幅 $\alpha=1$ で動かしてみます。
- **137〜138 行目**：1 次近似での $M$ の変化 $G=dU\,V^\top+U\,dV^\top$ と、その観測セルの値です。
- **140 行目**：`dec` は、$G$ の向きに進んだときの目的関数の変化率（方向微分）です。勾配は $-Lx$ なので $-L\sum x\,g$ で、負なら下り坂です。
- **143〜146 行目**：動かした先の目的関数を計算します。
- **147〜155 行目**：「目的関数が $\beta\alpha\cdot$`dec` 以上下がる」（**アルミホ条件**）まで、$\alpha$ を 0.9 倍していきます（最大 101 回）。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="157"}
    %=== save some output
    obj(iter) = obj_new; % the objective value/ loss
    alphas(iter) = alpha;  % stepsize
    nBacktracks(iter) = nBacktrack;  % number of backtracking iteration

    % squared relative error
    relerr(iter) = norm(Mhat-M,'fro')^2/norm(M,'fro')^2;

    % relative change according to stopping criteron
    if strcmp(stopping,'objective')
        relchange(iter) = abs( (obj_last-obj_new) / (obj_last+eps) );
        %  relchange(iter) = abs( (obj_last-obj_new) / (m*n) );
    else
        relchange(iter) = norm(Mhat-Mhat_last,'fro')^2/norm(Mhat_last,'fro')^2;
    end

    %=== early stooping
    if relchange(iter) < tol
        break;
    end

    %=== update for the next iteration
    U0 = U1;
    V0 = V1;
    mhat_last = Mhat(ind_omega>0);
    obj_last = obj(iter);

end
```


- **158〜163 行目**：記録します。
- **166〜171 行目**：目的関数の相対変化を計算します（`'objective'` の場合）。
- **174〜176 行目**：$10^{-4}$ 未満なら止めます。
- **179〜182 行目**：動かした値を受け入れて、次の回へ進みます。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="186"}
    function yy = afun(x)

        X1 = reshape(x(1:(m*R)), [m, R]);
        X2 = reshape(x((m*R+1):end), [R, n]);

        AA = X1*V0'+U0*X2;
        a3 = ind_omega.*AA(:);
        A3 = reshape(a3, [m, n]);
        y1 = reshape(A3*V0, [], 1);
        y2 = reshape(U0'*A3, [], 1);

        yy = [y1; y2];
    end
```


- **186〜198 行目**：`afun` は $J^\top J v$ を計算します。$v$ を $dU$（`X1`）と $dV^\top$（`X2`）に分け、$J v=X_1V_0^\top+U_0X_2$ を作り（191 行目）、観測していないセルを 0 にして（192〜193 行目）、$J^\top$ を掛けます（194〜195 行目、114〜115 行目と同じ形）。

\codelabel{comparison_methods/MMGN/MMGN_probit.m}

```{.matlab .numberLines startFrom="200"}
% outputs
U = U1; % output
V = V1;
obj = obj(1:iter);
relerr = relerr(1:iter);
relchange = relchange(1:iter);
alphas = alphas(1:iter);
nBacktracks = nBacktracks(1:iter);
dec = dec(1:iter);
```


- **201〜202 行目**：最後に動かした $U_1,V_1$ を出力します（止まった回のものも含む）。

\needspace{16\baselineskip}

# 9. TraceNorm

## 9.1 何をする手法か

Davenport ら（2014）の 1-bit 行列補完です。

$$
\min_M\ \ell(M)\quad\text{ただし}\quad\lVert M\rVert_*\le\alpha\sqrt{pq\,r}
$$

を解きます。ランク $r$ 以下で $\lvert M_{it}\rvert\le\alpha$ の行列は、必ず $\lVert M\rVert_*\le\sqrt r\lVert M\rVert_F\le\alpha\sqrt{pq\,r}$ を満たすので、この制約は「ランク $\le r$」を**凸な集合に広げたもの**です。目的関数も制約も凸なので、局所解の心配がありません。元の論文には $\lvert M_{it}\rvert\le\alpha$ の制約もありますが、このコードは核ノルムの制約だけを使います（`TraceNorm_auto.m` の 82 行目のコメント）。解いたあと、特異値分解でランク $r$ に切り詰めます。解き方は、射影勾配法のライブラリ `spgSolver`（1BMC Toolbox）です。

\needspace{10\baselineskip}

## 9.2 `TraceNorm.m`（入口）

\codelabel{TraceNorm.m}

```{.matlab .numberLines startFrom="1"}
function [pred_Trace,Mhat_Trace,rank_Trace] = TraceNorm(Y,ind_omega,sigma,max_rank)
    options = struct();
    options.iterations = 1e4;
    options.stepMax    = 1e9;
    options.stepMin    = 1e-4;
    options.optTol     = 1e-3;
    options.fTol       = 1e-6; %目的関数の相対変化がこれ未満で3回続いたら止める
    options.verbosity  = 0; %元は1だった。ただの表示形式
    rSeq = 1:max_rank;
    rate = 0.8;
    alpha = 5;
    seed = 2022;
    X = Y;
    X(X==0) = -1;
    X(isnan(X)) = 0;
    [Mhat_Trace,rank_Trace] = TraceNorm_auto(X,ind_omega,@(x)normcdf(x,0,sigma),@(x)normpdf(x,0,sigma),rSeq,rate,seed,alpha*ones(size(X)),options);
    pred_Trace = normcdf(Mhat_Trace,0,sigma);
end
```


- **2〜8 行目**：`spgSolver` のオプションです。反復の上限 $10^4$、歩幅の上限 $10^9$・下限 $10^{-4}$、`optTol` $10^{-3}$（停止には使われていない。§9.5）、`fTol` $10^{-6}$（目的関数の相対変化が $10^{-6}$ 以下の回が 3 回続いたら止める。このリポジトリで足した規則）、表示なし。
- **9〜12 行目**：ランクの候補 1〜10、学習用 0.8、$\alpha=5$、乱数の種 2022。
- **13〜15 行目**：$\pm1/0$ の符号化（§8.2 と同じ）。
- **16 行目**：本体を呼びます。$f$ と $f'$ は $\sigma$ つきです。8 つ目の引数は「真の行列」ですが、ここでは全要素 5 の行列を渡していて、`TraceNorm_auto` はその最大値を $\alpha$ として使います（33 行目）。
- **17 行目**：予測確率 $\Phi(\hat M/\sigma)$ です。

\needspace{10\baselineskip}

## 9.3 `TraceNorm_auto.m`（ランクの選択）

（1〜32 行目は宣言とコメントです。）

\codelabel{comparison_methods/TraceNorm/TraceNorm_auto.m}

```{.matlab .numberLines startFrom="33"}
alpha   = max(abs(M(:)));  % oracle value of alpha for the TraceNorm method
numR = length(rSeq);
```


- **33 行目**：$\alpha=\max\lvert M_{it}\rvert=5$ です（`TraceNorm.m` が渡した行列から）。

\codelabel{comparison_methods/TraceNorm/TraceNorm_auto.m}

```{.matlab .numberLines startFrom="45"}
[d1, d2] = size(Y);
y = Y(:);

 %% Generate the training data set
rng(seed);
omega = find(ind_omega);
loc_train = randsample(omega, ceil(rate*length(omega)));
loc_test =  setdiff(omega, loc_train);
ind_train = zeros(d1*d2, 1);
ind_train(loc_train)=1;
ind_test = zeros(d1*d2, 1);
ind_test(loc_test)=1;
```


- **46 行目**：全セルの $\pm1/0$ を縦ベクトルにします。
- **49〜56 行目**：§1.6 の 80/20 分割です。

\codelabel{comparison_methods/TraceNorm/TraceNorm_auto.m}

```{.matlab .numberLines startFrom="59"}
[UU,S,VV] = svd(Y, 'econ'); %Yは1, -1, 0
D = (1+Y)/2;
d = D(ind_test>0); %dは1, 0, nan

rhat = 1;
mll = -inf;
U00 = UU(:, 1)*sqrt(S(1, 1));
V00 = VV(:, 1)*sqrt(S(1, 1));
XX0 = U00*V00';
```


- **59 行目**：初期値用の特異値分解です。MMGN と同じく、検証用セルも入った $Y$ です（§21）。
- **60〜67 行目**：検証用の 0/1 と、予備の初期値です。

\codelabel{comparison_methods/TraceNorm/TraceNorm_auto.m}

```{.matlab .numberLines startFrom="69"}
for k = 1:numR
    % set the estimated r in this loop
    r = rSeq(k);
    % initialization according to r
    U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
    V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));
    X0 = U0*V0';

    % some settings for the spg solver
    funObj  = @(x) logObjectiveGeneral(x, y, loc_train , f, fprime); %trainデータはrankの推定のみに用いる

    radius  = alpha * sqrt(d1*d2*r); %半径

    % Use nuclear-norm constraint only to estimate M
    funProj = @(x,projTol,projData) projNucnorm(x,d1,d2,radius,projTol,projData);

    [Mhat,~] = spgSolver(funObj, funProj, X0(:), options);

    % trunct SVD to guarantee rank r
    Mhat = reshape(Mhat,d1,d2);
    [U,S2,V] = svd(Mhat, 'econ');
    Mhat = U(:,1:r)*S2(1:r,1:r)*V(:,1:r)';

    outs.Mcell{k,1} = Mhat;
    outs.CVrelerr(k, 1) = (norm(Mhat-M,'fro')/norm(M,'fro'))^2; % this is the rel error on the whole matrix

    % compute the predictione error on the testing set
    outs.CVloglik(k, 1) = -obj_1bit(d, Mhat(ind_test>0), f);

    % for the overall
    if outs.CVloglik(k, 1)>mll
        rhat = r;
        mll = outs.CVloglik(k, 1);
        XX0 = Mhat;
    end
end
```


- **73〜75 行目**：ランク $r$ の初期値 $X_0$（$Y$ の最良のランク $r$ 近似）です。
- **78 行目**：目的関数とその勾配を返す関数（§9.4 の `logObjectiveGeneral`）を、学習用セル `loc_train` だけで作ります。
- **80 行目**：核ノルムの半径 $\alpha\sqrt{pq\,r}$ です。
- **83 行目**：核ノルムの球への射影（§9.4 の `projNucnorm`）です。
- **85 行目**：`spgSolver` で解きます（§9.5）。行列は縦ベクトルにして渡します。
- **88〜90 行目**：行列に戻し、特異値分解で**ランク $r$ に切り詰めます**。
- **92〜96 行目**：結果を残し、検証用セルの対数尤度を計算します。
- **99〜103 行目**：いちばん大きければ、そのランクと $\hat M$（次の初期値）を覚えます。

\codelabel{comparison_methods/TraceNorm/TraceNorm_auto.m}

```{.matlab .numberLines startFrom="106"}
funObj  = @(x) logObjectiveGeneral(x, y, omega, f, fprime); %1BMC-1,2で定義

radius  = alpha * sqrt(d1*d2*rhat);

% Use nuclear-norm constraint only to estimate M
funProj = @(x,projTol,projData) projNucnorm(x,d1,d2,radius,projTol,projData);


[Mhat,~] = spgSolver(funObj, funProj, XX0(:), options); %XX0Yの全情報が入っている
Mhat = reshape(Mhat,d1,d2);
[U,S,V] = svd(Mhat);
Mhat_1Bit = U(:,1:rhat)*S(1:rhat,1:rhat)*V(:,1:rhat)'; % truncated SVD
```


- **106〜111 行目**：観測セル全部（`omega`）で目的関数を作り直し、選んだランクの半径にします。
- **114 行目**：覚えた $\hat M$ から解き直します。
- **115〜117 行目**：ランク $\hat r$ に切り詰めたものが出力です。

\needspace{10\baselineskip}

## 9.4 目的関数と射影

\codelabel{comparison_methods/TraceNorm/1BMC-1.2/logObjectiveGeneral.m}

```{.matlab .numberLines startFrom="34"}
if nargout > 0
   F = -sum(log(y(idx).*f(x(idx)) - (y(idx)-1)/2));
   varargout{1} = F;
end

if nargout > 1
   G = zeros(size(x));
   v = (f(x(idx))+(y(idx)-1)/2);
   w = -fprime(x(idx));
   G(idx) = w./v;
   varargout{2} = G;
end
```


- **35 行目**：$-\sum\log\bigl(y f(x)-(y-1)/2\bigr)$ です。$y=+1$ なら $f(x)$、$y=-1$ なら $-f(x)+1=1-f(x)$ になるので、負の対数尤度そのものです。
- **40〜43 行目**：勾配です。$v=f(x)+(y-1)/2$ は $y=+1$ で $f$、$y=-1$ で $f-1$。$w=-f'$。$G=w/v$ は、$y=+1$ で $-f'/f$、$y=-1$ で $f'/(1-f)$ です。`idx` のセル以外は 0 です。

\codelabel{comparison_methods/TraceNorm/1BMC-1.2/projNucnorm.m}

```{.matlab .numberLines startFrom="33"}
if nargin < 6, projTol = 1e-8; end
if nargin < 7, projData = []; end

[U,S,V] = svd(reshape(B,m,n),'econ');

s1 = diag(S); %列ベクトル化
s2 = oneProjectorMex(s1,radius); %trace normの条件を満たすようにする

p = U*diag(s2)*V'; %diagは列ベクトルから行列にもできる
p = p(:); %pのベクトル表示

% Set output
varargout{1} = p;

if (nargout > 1)
   projData    = []; % Dummy solution
   varargout{2} = projData;
end
```


- **36 行目**：行列に戻して特異値分解します。
- **38〜39 行目**：特異値のベクトル $s$ を、$\{s\ge0,\ \sum s\le\text{radius}\}$ に射影します（`oneProjectorMex`、C で書かれた関数）。和が半径以下ならそのまま、超えていれば全部から同じ $\tau$ を引いて（負は 0）、和をちょうど半径にします。
- **41〜42 行目**：行列を組み直して縦ベクトルにします。

行列を核ノルムの球に射影するには、特異値だけを $\ell_1$ の球に射影すればよい、という性質を使っています。

\needspace{10\baselineskip}

## 9.5 `spgSolver`（外部ライブラリ。要点だけ）

`spgSolver.m` は 1BMC Toolbox（GPL）の 573 行の関数で、**スペクトル射影勾配法**（勾配の向きに進んでから制約の集合に射影し、歩幅を直前の変化から決める方法）を実装しています。1 行ずつではなく、要の部分だけを見ます。

\codelabel{comparison_methods/TraceNorm/1BMC-1.2/spgSolver.m}

```{.matlab .numberLines startFrom="219"}
       [nx,projData] = project(x - max(gStep,1)*g, projTol, projData);
       dx        = nx - x;
       gtd       = real(g'*dx); % Compute inner product
       dxNorm    = norm(dx,2);
```


- **219〜222 行目**：進む向きを作ります。勾配の向きに歩幅 `gStep` だけ進んだ点を射影し（`project` は `projNucnorm`）、今の点との差を `dx` にします。

\codelabel{comparison_methods/TraceNorm/1BMC-1.2/spgSolver.m}

```{.matlab .numberLines startFrom="281"}
       [f,x,nLine,lnErr] = spgLine(x,dx,gtd,fOld,max(lastFv),@objective);
```


- **281 行目**：`dx` の向きに直線探索をします（`spgLine`、475〜516 行目）。直近 3 回の目的関数の最大値と比べて十分に下がれば受け入れる「単調でない」探索で、だめなら歩幅を半分（または 2 次補間）にして、最大 20 回試します。

\codelabel{comparison_methods/TraceNorm/1BMC-1.2/spgSolver.m}

```{.matlab .numberLines startFrom="310"}
       [f,g] = objective(x);
       s    = x - xOld;
       y    = g - gOld;
       sts  = s'*s;
       sty  = s'*y;
       if   sty <= 0, gStep = stepMax;
       else           gStep = min( stepMax, max(stepMin, sts/sty) );
       end

       % Update step length with BB multiplication factor.
       gStep = gStep * bbMult;
       % 目的関数の相対変化が fTol 未満の反復が 3 回続いたら止める
       if fTol > 0
           if abs(fOld - f) <= fTol * max(1, abs(fOld))
               nSmall = nSmall + 1;
           else
               nSmall = 0;
           end
           if nSmall >= 3 && stat == 0
               stat = EXIT_OPTIMAL1;
           end
       end
```


- **310〜317 行目**：次の歩幅を **Barzilai-Borwein の公式** $s^\top s/s^\top y$（$s$ は点の変化、$y$ は勾配の変化）で決め、[`stepMin`, `stepMax`] に収めます。
- **321〜331 行目**：このリポジトリで足した停止の規則です。目的関数の相対変化が `fTol` 以下の回が 3 回続いたら止めます。

ほかの止まり方は、反復が上限（$10^4$）に達したとき（186〜188 行目）、勾配がほぼ 0 になったとき（196〜207 行目）、どの方向にも進めなくなったとき（`bbMult` $\ge10^6$）です。**`optTol` は 83 行目で読み込まれ、127 行目で表示されるだけで、停止の判定には使われていません**（§21）。1 回の反復ごとに射影で特異値分解を 1 回します（$277\times31$ なので軽い）。

\needspace{16\baselineskip}

# 10. MaxNorm

## 10.1 何をする手法か

Cai と Zhou（2013）の max ノルムを使う 1-bit 行列補完です。行列の **max ノルム**は、$M=UV^\top$ と分けたときの「$U$ の行ベクトルの長さの最大 × $V$ の行ベクトルの長さの最大」の、分け方についての最小値です。コードでは、$U$ と $V$ を $r+1$ 列の行列にし、**各行の長さの 2 乗を $B=\alpha\sqrt r$ 以下**に制限します。コーシー・シュワルツの不等式から、$\lvert M_{it}\rvert\le B$ にもなります。解き方は、$U,V$ についての**射影勾配法**（勾配で動かしてから、はみ出た行を縮める）で、歩幅は $\tau/\sqrt{\text{epoch}}$ と回を追って小さくし、$\tau$ は 20 個の候補から目的関数で選びます。最後にランク $r$ に切り詰めます。

\needspace{10\baselineskip}

## 10.2 `MaxNorm.m`（入口）

\codelabel{MaxNorm.m}

```{.matlab .numberLines startFrom="1"}
function [pred_MaxNorm,Mhat_MaxNorm,rank_MaxNorm] = MaxNorm(Y,ind_omega,sigma,max_rank)
    opts = [];
    opts.rSeq = 1:max_rank;
    opts.alpha = 5;
    X = Y;
    X(X==0) = -1;
    X(isnan(X)) = 0;
    [Mhat_MaxNorm,rank_MaxNorm] = MaxNorm_auto_modified(X,ind_omega,@(x)normcdf(x,0,sigma),@(x)normpdf(x,0,sigma),[],opts);
    pred_MaxNorm = normcdf(Mhat_MaxNorm,0,sigma);
end
```


- **2〜4 行目**：ランクの候補 1〜10、$\alpha=5$。ほかは既定値（最大 1000 回、`tol` $10^{-4}$、乱数の種 2022、学習用 0.8、$\tau$ の候補は自動）です。
- **5〜7 行目**：$\pm1/0$ の符号化です。
- **8 行目**：本体を呼びます。「真の行列」は `[]`（無し）です。
- **9 行目**：予測確率です。

\needspace{10\baselineskip}

## 10.3 `MaxNorm_auto_modified.m`（ランクの選択）

（1〜20 行目は宣言とコメントです。）

\codelabel{comparison_methods/Maxnorm/MaxNorm_auto_modified.m}

```{.matlab .numberLines startFrom="21"}
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    opts = setDefaults(opts);

    maxiters = opts.maxiters; %反復回数の上限
    tol      = opts.tol; %収束判定のしきい値: 1e-4
    stopping = opts.stopping;
    rSeq     = opts.rSeq; %試すランクの候補: 1:5(1~5)
    numR     = numel(rSeq); %numel は、配列の要素の総数を返す関数: 5
    seed     = opts.seed; %シード値: 2022
    rate     = opts.rate; %学習用データの割合
    alpha    = opts.alpha; %Mの要素の大きさの上限
    tauSeq   = opts.tauSeq;

    if isempty(alpha) || ~isscalar(alpha) || alpha <= 0
        error('For real data, set opts.alpha to a positive scalar.');
    end
```


- **21〜24 行目**：オプションに既定値を入れます（146〜155 行目の `setDefaults`）。
- **26〜34 行目**：変数に移します。
- **36〜38 行目**：$\alpha$ は必ず正の数で渡す決まりです。

\codelabel{comparison_methods/Maxnorm/MaxNorm_auto_modified.m}

```{.matlab .numberLines startFrom="40"}
    use_truth = ~isempty(M);

    outs = struct(); %空の構造体を作る
    outs.Mcell      = cell(numR,1); %5×1のセル配列(第2引数書かないと正方行列になる)
    outs.CVrelerr   = nan(numR,1); %nanが5個並んだベクトル(第2引数書かないと正方行列になる)
    outs.CVloglik   = nan(numR,1);
    outs.selected_r = nan(numR,1);

    [d1,d2] = size(Y);
    %Yは1, -1, 0(unobserved)
    y = Y(:); %Yを1行のベクトルに

    rng(seed); % seed = 2022（初期値）
    omega = find(ind_omega); %観測したindex
    ntrain = ceil(rate * numel(omega)); %trainデータの数
    loc_train = randsample(omega, ntrain); %omegaの中からrandomにとってtrainデータ作成
    loc_test  = setdiff(omega, loc_train); %testデータ作成

    ind_train = zeros(d1*d2,1);
    ind_train(loc_train) = 1; %trainデータのみ1のベクトル
    ind_test = zeros(d1*d2,1);
    ind_test(loc_test) = 1; %testデータのみ1のベクトル
```


- **40 行目**：真の行列が無いので `use_truth` = `false` です。
- **42〜46 行目**：結果の入れ物です。
- **50 行目**：全セルの $\pm1/0$ を縦ベクトルにします。
- **52〜61 行目**：§1.6 の 80/20 分割です。

\codelabel{comparison_methods/Maxnorm/MaxNorm_auto_modified.m}

```{.matlab .numberLines startFrom="63"}
    D = (1 + Y) / 2;
    dtest = D(ind_test > 0);

    rhat = rSeq(1); %rank候補
    bestCV = -inf;
    bestInitU = [];
    bestInitV = [];
```


- **63〜64 行目**：検証用の 0/1 です。
- **66〜69 行目**：選んだランク・最大値・初期値の入れ物の初期化です。

\codelabel{comparison_methods/Maxnorm/MaxNorm_auto_modified.m}

```{.matlab .numberLines startFrom="71"}
    for k = 1:numR
        r = rSeq(k); %rank候補

        missing_entry = setdiff(1:d1*d2, loc_train); %観測されていない要素
        y_train = y;
        y_train(missing_entry) = 0;
        Y_train = reshape(y_train, d1, d2); %行列に

        [UU,S,VV] = svd(Y_train, 'econ');
        rr = min(r+1, size(S,1));
        U0 = UU(:,1:rr) * sqrt(S(1:rr,1:rr));
        V0 = VV(:,1:rr) * sqrt(S(1:rr,1:rr)); %U_0 * V_0 ≒ Y_train

        [Mhat_tmp, ~, ~, tau_used, info] = Max_norm_modified( ...
            Y_train, ind_train, f, fprime, r, alpha, U0, V0, M, ...
            'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
        %rank=r+1の推定行列がわかる(U0, V0から作成されている)

        [U,S2,V] = svd(Mhat_tmp, 'econ');
        rr2 = min(r, size(S2,1));
        Mhat_r = U(:,1:rr2) * S2(1:rr2,1:rr2) * V(:,1:rr2)'; %先ほどはrank=r+1だった
        outs.Mcell{k} = Mhat_r;
        outs.selected_r(k) = r;
        outs.CVloglik(k) = -obj_1bit(dtest, Mhat_r(ind_test > 0), f); %MMGN内で定義されている。尤度の評価はtrainではなくてtestデータで行う

        if use_truth
            outs.CVrelerr(k) = (norm(Mhat_r - M, 'fro') / norm(M, 'fro'))^2; %真のMがある場合、相対誤差を記録
        end

        if outs.CVloglik(k) > bestCV
            bestCV = outs.CVloglik(k);
            rhat = r;
            rr3 = min(rhat+1, size(S2,1));
            bestInitU = U(:,1:rr3) * sqrt(S2(1:rr3,1:rr3));
            bestInitV = V(:,1:rr3) * sqrt(S2(1:rr3,1:rr3));
            outs.best_tau_cv = tau_used;
            outs.best_info_cv = info;
        end
    end
```


- **74〜77 行目**：学習用セル以外を 0 にした行列 `Y_train` を作ります。
- **79〜82 行目**：その特異値分解から、$r+1$ 列の初期値を作ります。MMGN・TraceNorm と違い、**学習用セルだけ**から作っています。
- **84〜86 行目**：学習用セルで解きます（§10.4）。
- **89〜91 行目**：ランク $r$ に切り詰めます（解くときは $r+1$ 列）。
- **92〜98 行目**：結果を残し、検証用セルの対数尤度を計算します。
- **100〜108 行目**：いちばん大きければ、そのランクを覚え、あてはめ直し用の $r+1$ 列の初期値を、切り詰めた結果から作ります（$r+1$ 番目の特異値はほぼ 0 なので、余分な 1 列はほぼ 0 から始まります）。

\codelabel{comparison_methods/Maxnorm/MaxNorm_auto_modified.m}

```{.matlab .numberLines startFrom="111"}
    % Refit using all observed entries
    missing_entry = setdiff(1:d1*d2, omega); %観測されていない要素
    y_all = y;
    y_all(missing_entry) = 0;
    Y_all = reshape(y_all, d1, d2);

    if isempty(bestInitU) || isempty(bestInitV) %すべてのrで検証用の対数尤度が -Inf や NaN になる場合
        [UU,S,VV] = svd(Y_all, 'econ');
        rr = min(rhat+1, size(S,1));
        bestInitU = UU(:,1:rr) * sqrt(S(1:rr,1:rr));
        bestInitV = VV(:,1:rr) * sqrt(S(1:rr,1:rr));
    end

    [Mhat_tmp, relerr_seq, niterations, tau_used, info] = Max_norm_modified( ...
        Y_all, ind_omega, f, fprime, rhat, alpha, bestInitU, bestInitV, M, ...
        'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
    %ここでは全てのデータを用いて計算する。rankはtrainデータとtestデータで計算

    [U,S,V] = svd(Mhat_tmp, 'econ');
    rr = min(rhat, size(S,1));
    Mhat_Max = U(:,1:rr) * S(1:rr,1:rr) * V(:,1:rr)';
```


- **112〜115 行目**：観測セル以外を 0 にした行列です。
- **117〜122 行目**：どのランクでも対数尤度が計算できなかった（$-\infty$ や NaN）ときの予備の初期値です。
- **124〜126 行目**：観測セル全部で解き直します。
- **129〜131 行目**：ランク $\hat r$ に切り詰めたものが出力です。（133〜143 行目は記録の出力です。）

\needspace{10\baselineskip}

## 10.4 `Max_norm_modified.m`（本体）

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="6"}
    params = inputParser;
    params.addParameter('tol', 1e-4, @isscalar);
    params.addParameter('maxiters', 1e3, @(x) isscalar(x) && x > 0);
    params.addParameter('stopping', 'objective', @(x) ischar(x) || isstring(x));
    params.addParameter('tauSeq', [], @(x) isempty(x) || isvector(x));
    params.parse(varargin{:});

    tol = params.Results.tol;
    maxiters = params.Results.maxiters;
    stopping = params.Results.stopping;
    tauSeq = params.Results.tauSeq;
```


- **6〜16 行目**：オプションを読みます（`tol`、最大回数、止め方、$\tau$ の候補）。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="18"}
    [d1,d2] = size(Y);
    d = [d1,d2];

    y = Y(ind_omega > 0);
    d_obs = (1 + y) / 2; %+1 → 1、-1 → 0 に変換

    omega = find(ind_omega);
    s = length(omega);
    B = alpha * sqrt(r) + eps; %U,Vの各行の2乗ノルムの上限はBになる(|M_{ij}| < alpha*sqrt(r))

    if isempty(tauSeq)
        tauSeq = linspace(0.05, min(5, max(d1,d2)), 20); %ステップ幅
    end
    T = numel(tauSeq); %ステップ数=20

    use_truth = ~isempty(M);
    if use_truth
        M0_Fro = max(sum(M(:).^2), eps); %Mが存在するとき、Mのフロベニウスノルムを計算
    end
```


- **21〜22 行目**：観測セルの $\pm1$ と、0/1 に直したものです。
- **24〜25 行目**：観測セルの番号と、その数 $s$ です。
- **26 行目**：行の長さの 2 乗の上限 $B=\alpha\sqrt r$（0 にならないよう `eps` を足す）。
- **28〜31 行目**：$\tau$ の候補は、0.05 から 5 までを 20 等分した値です（`linspace`）。
- **33〜36 行目**：真の行列は無いので使いません。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="38"}
    relerr = nan(1,T); %τごとの結果を入れる配列
    niterations = zeros(1,T); %τごとの結果を入れる配列

    I = abs(Y);
    Yplus = (Y + I) / 2; %+1のみの行列
    Yminus = I - Yplus; %-1のみの行列

    % initialize safe fallback
    M_hat = U0 * V0';
    best_tau = tauSeq(1);
    best_obj = inf;
    best_relchg = inf;
```


- **41〜43 行目**：`Yplus` は $y=+1$ のセルだけ 1、`Yminus` は $y=-1$ のセルだけ 1 の行列です（観測していないセルはどちらも 0）。
- **46〜49 行目**：どの $\tau$ もうまくいかなかったときの予備の値です。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="51"}
    for count = 1:T %ステップ幅わからないので、速度を犠牲にして確実性（頑健さ）を取る
        tau = tauSeq(count);

        M_est = U0 * V0';
        obj_last = obj_1bit(d_obs, M_est(ind_omega > 0), f); %目的関数(負の対数尤度)
        U_last = U0;
        V_last = V0;
        last_relchg = inf;
```


- **51〜58 行目**：$\tau$ ごとに、**同じ初期値 $U_0,V_0$ から**やり直します。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="62"}
        for epoch = 1:maxiters
            denom1 = max(f(M_est), 1e-12);
            denom2 = max(f(-M_est), 1e-12);

            G1 = (fprime(M_est) ./ denom1) .* Yplus / s;
            G2 = (fprime(M_est) ./ denom2) .* Yminus / s;
            G  = G2 - G1;

            U1 = U_last - tau * G  * V_last / sqrt(epoch);
            V1 = V_last - tau * G' * U_last / sqrt(epoch);

            %max normの制限満たすようにU,Vは射影を考える
            U = proj(U1, B);
            V = proj(V1, B);
            M_new = U * V';
```


- **63〜64 行目**：$f(M)$ と $f(-M)=1-f(M)$ です。0 で割らないよう $10^{-12}$ を下限にします。
- **66〜68 行目**：負の対数尤度の**平均**（$s$ で割る）の、$M$ についての勾配 $G$ です。$y=+1$ のセルは $-f'/f$、$y=-1$ のセルは $f'/(1-f)$ です。
- **70〜71 行目**：$U$ についての勾配は $GV$、$V$ についての勾配は $G^\top U$ です。歩幅 $\tau/\sqrt{\text{epoch}}$ で動かします。
- **74〜75 行目**：はみ出た行を縮めます（§10.5 の `proj`）。
- **76 行目**：新しい $M=UV^\top$ です。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="78"}
            if any(~isfinite(M_new(:)))
                break;
            end

            obj_new = obj_1bit(d_obs, M_new(ind_omega > 0), f); %目的関数(負の対数尤度)
            if ~isfinite(obj_new)
                break;
            end

            %変化が小さかったら、停留点に達したということで停止するので、まず変化を
            %checkという変数で保存
            if strcmp(stopping,'objective')
                check = abs((obj_last - obj_new) / (abs(obj_last) + eps));
            else
                check = norm(M_est - M_new, 'fro')^2 / max(norm(M_est,'fro')^2, eps);
            end
            last_relchg = check; %relative change

            if epoch > 10 && check < tol
                M_est = M_new;
                obj_last = obj_new;
                break;
            end

            M_est = M_new;
            U_last = U;
            V_last = V;
            obj_last = obj_new;
        end
```


- **78〜85 行目**：値が有限でなくなったら、その $\tau$ はそこで打ち切ります。
- **89〜94 行目**：目的関数の相対変化を計算します。
- **96〜100 行目**：10 回より後で、相対変化が `tol` 未満なら止めます。
- **102〜105 行目**：受け入れて次の回へ進みます。

\codelabel{comparison_methods/Maxnorm/Max_norm_modified.m}

```{.matlab .numberLines startFrom="108"}
        niterations(count) = epoch; %number of iterations

        if use_truth
            relerr(count) = sum((M(:) - M_est(:)).^2) / M0_Fro;
        end

        % choose tau by observed objective, not truth
        final_obj = obj_1bit(d_obs, M_est(ind_omega > 0), f);
        if isfinite(final_obj) && final_obj < best_obj
            best_obj = final_obj;
            best_relchg = last_relchg;
            M_hat = M_est;
            best_tau = tau;
        end
```


- **108 行目**：回数を記録します。
- **115〜121 行目**：学習に使ったセルでの目的関数がいちばん小さい $\tau$ の結果を残します。

\needspace{10\baselineskip}

## 10.5 `proj.m`

\codelabel{comparison_methods/Maxnorm/proj.m}

```{.matlab .numberLines startFrom="1"}
function PU=proj(U,B)

dim = size(U);
n_U = sum(U.^2,2);   % vector of l2-norms of rows of P
f_U = find(n_U>B);
if length(f_U) > 0
   U(f_U,:)=sqrt(B)*U(f_U,:)./(sqrt((n_U(f_U)))*ones(1,dim(2)));
end
PU = U;
```


- **4 行目**：各行の長さの 2 乗です。
- **5 行目**：$B$ を超える行の番号です。
- **6〜8 行目**：その行を $\sqrt B/\lVert U_i\rVert$ 倍して、長さの 2 乗をちょうど $B$ にします。ほかの行はそのままです。

\needspace{10\baselineskip}

## 10.6 計算時間

ランク 10 個と、あてはめ直しの 1 回、それぞれで $\tau$ を 20 個試し、各 $\tau$ で最大 1000 回くり返します。合わせると最大で約 22 万回の勾配の計算になるので、表で MaxNorm がいちばん遅い（98 秒）のはこのためです。

\needspace{16\baselineskip}

# 11. 固定効果つきの手法の共通部品

## 11.1 `*_FE` のモデル

`MMGN_FE`, `TraceNorm_FE`, `MaxNorm_FE` は、潜在指標を

$$
M_{it}=L_{it}+a_i+b_t\ (+\text{共変量の項}),\qquad \Pr(Y_{it}=1)=\Phi(M_{it}/\sigma)
$$

とします。コードでは $M=L+\mathrm{reshape}(A\theta)$ で、$A$ は**全セル**（$pq$ 行）の `fe_design`（§4）です。$L$ の制限の仕方が、MMGN・TraceNorm・MaxNorm と同じで、固定効果 $\theta$ には制約をかけず、小さなリッジ $\tfrac{\lambda}{2}\lVert\theta\rVert^2$（既定 $\lambda=1$）だけを付けます。ランクの候補は 0 から始まり、**ランク 0 は probit の DiD**（§6）です。

**識別の問題。** $a\mathbf 1^\top+\mathbf 1b^\top$ はランク 2 以下の行列なので、放っておくと $L$ が固定効果の分まで吸い込んでしまい、$L$ と $(a,b)$ の分け方が決まりません。そこで、$L$ の行平均と列平均を固定効果の方へ移し、$L$ を**二重中心化**（行平均も列平均も 0）します（§11.3、§11.4）。$M$ の値は変わりません。

\needspace{10\baselineskip}

## 11.2 `fe_start.m`（初期値）

（1〜23 行目は宣言とコメントです。）

\codelabel{causal/fe_start.m}

```{.matlab .numberLines startFrom="24"}
    if nargin < 5
        lambda = [];
    end
    [p,q] = size(Y);
    obs = ind > 0;
    y01 = (1+Y(obs))/2;
    theta0 = fe_probit(y01,A(obs,:),[],sigma,lambda);
    % 潜在スコア：y*sigma*phi(t)/Phi(y*t)（t = eta/sigma）。
    % phi/Phi は erfcx で計算する（fe_probit と同じ。分布のすそで 0/0 にならない）
    t = (A(obs,:)*theta0)/sigma;
    yo = Y(obs);
    Rres = zeros(p,q);
    Rres(obs) = yo*sigma.*sqrt(2/pi)./erfcx(-yo.*t/sqrt(2));
end
```


- **24〜26 行目**：$\lambda$ を渡されなければ `[]`（`fe_probit` の既定 0.01）です。`*_FE` は $\lambda=1$ を渡します。
- **27〜30 行目**：渡されたセル（`*_FE` では学習用セル）で、$L=0$ として probit の固定効果をあてはめ（`fe_probit`、§6.3）、$\theta_0$ にします。
- **33 行目**：$t=\eta/\sigma$（$\eta=A\theta_0$）です。
- **34〜36 行目**：**潜在残差** $\mathrm E[Z-\eta\mid Y]$ を、そのセルの値にします（ほかは 0）。$Z\sim N(\eta,\sigma^2)$ を「$Z>0$ なら $Y=+1$」で切った正規分布の平均の公式から、$y\,\sigma\,\phi(t)/\Phi(yt)$ です。計算は `fe_probit` と同じく `erfcx` を使います。

`*_FE` は、この `Rres` の上位の特異ベクトルを $L$ の初期値にします。「固定効果だけでは説明できなかった部分」から $L$ を始める、ということです。

\needspace{10\baselineskip}

## 11.3 `fe_center.m`（因子 $U,V$ のとき）

（1〜12 行目は宣言とコメントです。）

\codelabel{causal/fe_center.m}

```{.matlab .numberLines startFrom="13"}
    if size(U,2) == 0
        return;
    end
    mu = mean(U,1);
    mv = mean(V,1);
    rmean = U*mv';
    cmean = V*mu';
    g = mu*mv';
    U = U-ones(p,1)*mu;
    V = V-ones(q,1)*mv;
    theta(1:p) = theta(1:p)+rmean-g+cmean(1);
    theta(p+(1:q-1)) = theta(p+(1:q-1))+cmean(2:q)-cmean(1);
```


- **13〜15 行目**：ランク 0（列が無い）なら何もしません。
- **16〜17 行目**：$U$ と $V$ の列平均 $\bar u$（$1\times r$）、$\bar v$ です。
- **18 行目**：$UV^\top$ の**行平均** $U\bar v^\top$（$p\times1$）です。
- **19 行目**：$UV^\top$ の**列平均** $V\bar u^\top$（$q\times1$）です。
- **20 行目**：$UV^\top$ の全体の平均 $\bar u\bar v^\top$ です。
- **21〜22 行目**：$U$ と $V$ から列平均を引きます。すると $U_cV_c^\top=UV^\top-(\text{行平均})\mathbf 1^\top-\mathbf 1(\text{列平均})^\top+(\text{全体の平均})$ となり、二重中心化された行列になります。
- **23〜24 行目**：引いた分を固定効果に足します。$a_i$ に「行平均 - 全体の平均 ＋ 1 列目の列平均」、$b_t$（$t\ge2$）に「$t$ 列目の列平均 - 1 列目の列平均」を足すと、$a_i+b_t$ がちょうど「行平均 ＋ 列平均 - 全体の平均」だけ増え（$b_1=0$ なので 1 列目の分は $a_i$ に入れる）、$M$ は変わりません。

\needspace{10\baselineskip}

## 11.4 `fe_center_L.m`（行列 $L$ のとき）

\codelabel{causal/fe_center_L.m}

```{.matlab .numberLines startFrom="8"}
    [p,q] = size(L);
    rmean = mean(L,2);
    cmean = mean(L,1)';
    g = mean(L(:));
    L = L-rmean*ones(1,q)-ones(p,1)*cmean'+g;
    theta(1:p) = theta(1:p)+rmean-g+cmean(1);
    theta(p+(1:q-1)) = theta(p+(1:q-1))+cmean(2:q)-cmean(1);
```


- **9〜11 行目**：$L$ の行平均・列平均・全体の平均です。
- **12 行目**：$L$ を二重中心化します（$HLH$、$H=I-\tfrac1n\mathbf 1\mathbf 1^\top$）。
- **13〜14 行目**：`fe_center` の 23〜24 行目と同じです。

$H$ は射影なので、$\lVert HLH\rVert_*\le\lVert L\rVert_*$ です。中心化で核ノルムは増えないので、`TraceNorm_FE` の制約を壊しません。

\needspace{16\baselineskip}

# 12. `MMGN_FE`

## 12.1 何をする手法か

MMGN（§8）の $M=UV^\top$ を $M=UV^\top+A\theta$ に広げたものです。$\theta$ は $M$ に 1 次式で入るので、GN の最小二乗に $(dU,dV,d\theta)$ をまとめて入れて解きます（$\theta$ の部分は近似なし）。ランクの候補は 0〜10 です。

\needspace{10\baselineskip}

## 12.2 `MMGN_FE.m`（ランクの選択）

（1〜29 行目は宣言とコメントです。）

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="30"}
    if nargin < 5
        X = [];
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),     opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'maxiters'), opts.maxiters = 100; end
    if ~isfield(opts,'tol'),      opts.tol = 1e-4; end
    if ~isfield(opts,'seed'),     opts.seed = 2022; end
    if ~isfield(opts,'rate'),     opts.rate = 0.8; end
    if ~isfield(opts,'alpha0'),   opts.alpha0 = 1; end
    if ~isfield(opts,'lambda'),   opts.lambda = 1; end
    if ~isfield(opts,'verbose'),  opts.verbose = true; end
```


- **30〜43 行目**：既定値です。ランクの候補 0〜`max_rank`、最大 100 回、`tol` $10^{-4}$、乱数の種 2022、学習用 0.8、最初の歩幅 1、$\lambda=1$、途中経過を表示。

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="44"}
    [m,n] = size(Y);
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    f = @(x) normcdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
```


- **45〜47 行目**：$\pm1/0$ の符号化です。
- **48 行目**：$f(x)=\Phi(x/\sigma)$。
- **49〜50 行目**：**全セル**の計画行列 $A$（$pq\times(p+q-1)$）です。

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="52"}
    % training / test split (as in MMGN_probit_auto)
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n,1);
    ind_test(loc_test) = 1;
    d_test = (1+Ypm(ind_test>0))/2;
```


- **53〜61 行目**：§1.6 の 80/20 分割と、検証用の 0/1 です。

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="63"}
    % initialization（MMGN_ordered_auto と同じ考え方：学習用セルの潜在スコアを
    % 入れた行列の、上位 rmax 個の特異ベクトル。潜在スコアは fe_start を参照）
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）
```


- **65 行目**：学習用セルで `fe_start`（§11.2）を呼び、$\theta_0$ と潜在残差 `Rres` を得ます。
- **66〜67 行目**：`Rres` の上位 `rmax`（$=10$）個の特異値と特異ベクトルを `svds` で求めます（全部の特異値分解より速い）。

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="69"}
    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        U0 = UU(:,1:r)*sqrt(S(1:r,1:r));
        V0 = VV(:,1:r)*sqrt(S(1:r,1:r));
        [U,V,th,objr] = MMGN_FE_probit(Ypm,ind_train,sigma,r,U0,V0,theta0,A, ...
                                       opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
        Mh = U*V'+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if opts.verbose
            fprintf('r = %d : 反復 %d 回, CV loglik/件 = %.4f\n', r, numel(objr), ll/numel(d_test));
        end
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Ub = U;
            Vb = V;
            thb = th;
        end
    end
```


- **72〜74 行目**：ランク $r$ の初期値です（特異値の平方根を半分ずつ掛ける。$r=0$ なら空の行列）。
- **75〜76 行目**：学習用セルで、ランク $r$ の `MMGN_FE_probit`（§12.3）を解きます。
- **77〜78 行目**：$\hat M=UV^\top+A\theta$ と、検証用セルの対数尤度です。
- **79〜81 行目**：途中経過を表示します。
- **82〜88 行目**：いちばん大きければ覚えます。`|| k == 1` で、最初の候補（ランク 0）は必ず一度覚えるので、どのランクも $-\infty$ だったときにも何かが残ります。

\codelabel{causal/MMGN_FE.m}

```{.matlab .numberLines startFrom="91"}
    % refit with the selected rank on all observed entries
    [U,V,theta,objf] = MMGN_FE_probit(Ypm,ind_omega,sigma,rnk,Ub,Vb,thb,A, ...
                                      opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
    if opts.verbose
        fprintf('選んだランク rhat = %d（最後のあてはめは %d 回）\n', rnk, numel(objf));
    end
    L = U*V';
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
```


- **92〜93 行目**：選んだランクで、観測セル全部であてはめ直します。
- **97〜99 行目**：$L$、$\hat M$、予測確率です。

\needspace{10\baselineskip}

## 12.3 `MMGN_FE_probit.m`（本体）

（1〜34 行目は宣言とコメントです。）

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="35"}
    if nargin < 9 || isempty(maxiters), maxiters = 100; end
    if nargin < 10 || isempty(tol),     tol = 1e-4; end
    if nargin < 11 || isempty(alpha0),  alpha0 = 1; end
    if nargin < 12 || isempty(lambda),  lambda = 0; end
    [m,n] = size(Y);
    obs = ind_omega(:) > 0;
    omask = reshape(double(obs),m,n);
    y = Y(obs);
    d = (1+y)/2;
    Aobs = A(obs,:);
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    L = 1/sigma^2;
    c = lambda/L;
    Fobj = @(mo,th) obj_1bit(d,mo,f)+lambda/2*(th'*th);
    beta = 0.5;
    gamma = 0.9;
    dth = full(sum(Aobs.^2,1))';
    dth(dth==0) = 1;
```


- **35〜38 行目**：既定値です（ここでの $\lambda$ の既定は 0 ですが、`MMGN_FE` は 1 を渡します）。
- **40〜41 行目**：観測セルの論理ベクトル `obs` と、その $p\times q$ の 0/1 行列 `omask` です。
- **42〜44 行目**：観測セルの $\pm1$、0/1、計画行列の行 `Aobs` です。
- **47〜48 行目**：$L=1/\sigma^2$ と $c=\lambda/L$ です。
- **49 行目**：目的関数 $=$ 負の対数尤度 $+\tfrac{\lambda}{2}\lVert\theta\rVert^2$。
- **50〜51 行目**：直線探索の定数（MMGN と同じ）。
- **52〜53 行目**：`Aobs` の列ごとの 2 乗和（$A^\top A$ の対角）です。PCG の前処理に使います（0 は 1 に）。

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="55"}
    if R == 0
        U0 = zeros(m,0);
        V0 = zeros(n,0);
    end
    theta = theta0(:);
    [U0,V0,theta] = fe_center(U0,V0,theta,m,n);
    Mhat = U0*V0'+reshape(A*theta,m,n);
    mhat_last = Mhat(obs);
    obj_last = Fobj(mhat_last,theta);
    obj = nan(maxiters,1);
    U1 = U0;
    V1 = V0;
```


- **55〜58 行目**：ランク 0 なら、$U,V$ を 0 列の行列にします。`zeros(m,0)*zeros(n,0)'` は $p\times q$ の 0 行列になるので、以後の式をそのまま使えます。
- **59〜60 行目**：初期値を中心化します（§11.3）。
- **61〜63 行目**：初期値での $M$ と目的関数です。
- **65〜66 行目**：1 回目で止まったときのための値です。

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="67"}
    for iter=1:maxiters
        % MM: working response on the observed cells
        x = (1/L)*y.*fprime(mhat_last)./f(y.*mhat_last);
        X = zeros(m,n);
        X(obs) = x;
        % GN: joint linear least squares in (dU, dV, dtheta)
        b = [reshape(X*V0,[],1); reshape(U0'*X,[],1); Aobs'*x-c*theta];
        dg = [reshape(omask*(V0.^2),[],1); reshape((U0.^2)'*omask,[],1); dth+c];
        dg(dg<=0) = 1;
        afun = @(v) gn_operator(v,U0,V0,A,omask,m,n,R,c);
        [eta,~] = pcg(afun,b,1e-2,50,@(v) v./dg);
        dU = reshape(eta(1:m*R),[m,R]);
        dV = reshape(eta(m*R+1:m*R+n*R),[R,n])';
        dt = eta(m*R+n*R+1:end);
```


- **69 行目**：MM の目標 $x$（MMGN の 102 行目と同じ）。
- **70〜71 行目**：$x$ を $p\times q$ の行列にします。
- **73 行目**：正規方程式の右辺です。$[XV_0;\ U_0^\top X;\ A_{\mathrm{obs}}^\top x-c\theta]$ の 3 つのかたまりです。
- **74〜75 行目**：$J^\top J+cI_\theta$ の対角です（前処理用）。
- **76〜77 行目**：`pcg` で解きます。許す誤差 $10^{-2}$、最大 50 回、前処理は「対角で割る」（ヤコビ前処理）です。
- **78〜80 行目**：解を $dU$、$dV$、$d\theta$ に分けます。

最小二乗の形は次のとおりです（$L$ で割ってある）。$\theta$ のリッジが $c\,d\theta$ と $-c\theta$ の形で入ります。

$$
\min_{dU,dV,d\theta}\ \frac12\sum_{\mathcal O}\Bigl(x-\bigl(dU\,V^\top+U\,dV^\top+A\,d\theta\bigr)\Bigr)^2+\frac{c}{2}\lVert\theta+d\theta\rVert^2
$$

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="82"}
        % backtracking (as in MMGN_probit)
        G = dU*V0'+U0*dV'+reshape(A*dt,m,n);
        dec = -L*sum(x.*G(obs))+lambda*(theta'*dt);
        alpha = alpha0;
        U1 = U0+alpha*dU;
        V1 = V0+alpha*dV;
        th1 = theta+alpha*dt;
        Mhat = U1*V1'+reshape(A*th1,m,n);
        obj_new = Fobj(Mhat(obs),th1);
        nBacktrack = 0;
        while (obj_new > obj_last+beta*alpha*dec) && (nBacktrack <= 100)
            alpha = gamma*alpha;
            U1 = U0+alpha*dU;
            V1 = V0+alpha*dV;
            th1 = theta+alpha*dt;
            Mhat = U1*V1'+reshape(A*th1,m,n);
            obj_new = Fobj(Mhat(obs),th1);
            nBacktrack = nBacktrack+1;
        end
        if obj_new > obj_last
            break;
        end
```


- **83〜84 行目**：1 次近似での $M$ の変化 $G$（$A\,d\theta$ も入る）と、方向微分 `dec`（リッジの分 $\lambda\theta^\top d\theta$ も入る）です。
- **85〜100 行目**：MMGN と同じアルミホ条件の直線探索です。
- **101〜103 行目**：それでも目的関数が下がらなければ、**動かさずに**止めます（MMGN_probit にはない安全策）。

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="104"}
        [U1,V1,th1] = fe_center(U1,V1,th1,m,n);
        if lambda > 0
            obj_new = Fobj(Mhat(obs),th1);   % M is unchanged by centering
        end
        obj(iter) = obj_new;
        relchange = abs((obj_last-obj_new)/(obj_last+eps));
        U0 = U1;
        V0 = V1;
        theta = th1;
        mhat_last = Mhat(obs);
        obj_last = obj_new;
        if relchange < tol
            break;
        end
```


- **104 行目**：中心化します。$M$ は変わりません。
- **105〜107 行目**：$\lambda>0$ なら、$\theta$ が変わったのでリッジの分を計算し直します。
- **109〜117 行目**：相対変化を計算し、受け入れ、$10^{-4}$ 未満なら止めます。

\codelabel{causal/MMGN_FE_probit.m}

```{.matlab .numberLines startFrom="124"}
function yy = gn_operator(v,U0,V0,A,omask,m,n,R,c)
% (J'J) v for the joint Gauss-Newton least squares problem
    X1 = reshape(v(1:m*R),[m,R]);
    X2 = reshape(v(m*R+1:m*R+n*R),[R,n]);
    t3 = v(m*R+n*R+1:end);
    AA = (X1*V0'+U0*X2+reshape(A*t3,m,n)).*omask;
    yy = [reshape(AA*V0,[],1); reshape(U0'*AA,[],1); A'*AA(:)+c*t3];
end
```


- **124〜131 行目**：$(J^\top J+cI_\theta)v$ を計算します。MMGN の `afun` に、$A\,t_3$（$\theta$ の部分）と $A^\top$ を掛ける部分、$c\,t_3$ を足したものです。

\needspace{16\baselineskip}

# 13. `TraceNorm_FE`

## 13.1 何をする手法か

$$
\min_{L,\theta}\ \ell\bigl(L+A\theta\bigr)+\frac{\lambda}{2}\lVert\theta\rVert^2\quad\text{ただし}\quad\lVert L\rVert_*\le\alpha\sqrt{pq\,r}
$$

を解きます。目的関数は $(L,\theta)$ について凸です（負の対数尤度は $M$ について凸で、$M$ は $(L,\theta)$ の 1 次式）。$L$ と $\theta$ を交互に解く**ブロック座標降下法**（最大 5 往復）を使います。$L$ を解くときは `spgSolver`（§9.5）に $A\theta$ を「足しておく値」として渡し、$\theta$ を解くときは `fe_probit`（§6.3）に $L$ を「足しておく値」として渡します。最後にランク $r$ に切り詰めます。

\needspace{10\baselineskip}

## 13.2 1 行ずつ

（1〜32 行目は宣言とコメントです。）

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="33"}
    if nargin < 5
        X = [];
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),  opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'alpha'), opts.alpha = 5; end
    if ~isfield(opts,'rate'),  opts.rate = 0.8; end
    if ~isfield(opts,'seed'),  opts.seed = 2022; end
    if ~isfield(opts,'outer'), opts.outer = 5; end
    if ~isfield(opts,'tol'),   opts.tol = 1e-4; end
    if ~isfield(opts,'lambda'), opts.lambda = 1; end
    if ~isfield(opts,'verbose'), opts.verbose = true; end
    if ~isfield(opts,'spg')
        % ルートの TraceNorm.m と同じ設定
        % （fTol：目的関数の相対変化が 1e-6 未満の反復が 3 回続いたら止める）
        opts.spg = struct('iterations',1e4,'stepMax',1e9,'stepMin',1e-4, ...
                          'optTol',1e-3,'fTol',1e-6,'verbosity',0);
    end
```


- **39〜46 行目**：既定値です。ランクの候補 0〜10、$\alpha=5$、学習用 0.8、乱数の種 2022、最大 5 往復、`tol` $10^{-4}$、$\lambda=1$、表示あり。
- **47〜52 行目**：`spgSolver` のオプションを、`TraceNorm.m` と同じにします（§9.2）。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="53"}
    [m,n] = size(Y);
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    y = Ypm(:);
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
```


- **54〜57 行目**：$\pm1/0$ の符号化と、その縦ベクトルです。
- **58〜61 行目**：$f$、$f'$、全セルの計画行列です。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="63"}
    % training / test split (as in TraceNorm_auto)
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n,1);
    ind_test(loc_test) = 1;
    d_test = (1+Ypm(ind_test>0))/2;
```


- **64〜72 行目**：§1.6 の 80/20 分割です。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="74"}
    % initialization（順序版と同じく、学習用セルの潜在スコアの行列の上位の特異ベクトル。fe_start を参照）
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）
```


- **75〜77 行目**：`MMGN_FE` と同じく、`fe_start` と `svds` で初期値の材料を作ります。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="79"}
    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        L0 = UU(:,1:r)*S(1:r,1:r)*VV(:,1:r)';
        [Lh,th] = tracenorm_fe_fit(y,loc_train,A,f,fprime,sigma, ...
                                   opts.alpha*sqrt(m*n*r),L0,theta0,opts);
        Lh = truncate_rank(Lh,r);
        Mh = Lh+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if opts.verbose
            fprintf('r=%d  CV loglik/件 = %.4f\n', r, ll/numel(d_test));
        end
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Lb = Lh;
            thb = th;
        end
    end
```


- **83 行目**：$L$ の初期値です。ここでは因子に分けず、ランク $r$ の行列 $U_rS_rV_r^\top$ のまま作ります（$r=0$ なら 0 行列）。
- **84〜85 行目**：学習用セルで解きます。半径は $\alpha\sqrt{pq\,r}$ です（$r=0$ なら 0）。
- **86〜88 行目**：ランク $r$ に切り詰め、検証用セルの対数尤度を計算します。
- **89〜97 行目**：表示して、いちばん大きければ覚えます。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="100"}
    % refit with the selected rank on all observed entries
    [L,theta] = tracenorm_fe_fit(y,omega,A,f,fprime,sigma, ...
                                 opts.alpha*sqrt(m*n*rnk),Lb,thb,opts);
    L = truncate_rank(L,rnk);
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
```


- **101〜103 行目**：選んだランクで、観測セル全部であてはめ直し、切り詰めます。
- **104〜105 行目**：$\hat M$ と予測確率です。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="108"}
function [L,theta] = tracenorm_fe_fit(y,idx,A,f,fprime,sigma,radius,L,theta,opts)
    [m,n] = size(L);
    Aobs = A(idx,:);
    y01 = (1+y(idx))/2;
    obj_last = inf;
    for o=1:opts.outer
        if radius > 0
            off = A*theta;
            funObj  = @(x) logObjectiveGeneral(x+off, y, idx, f, fprime);
            funProj = @(x,projTol,projData) projNucnorm(x,m,n,radius,projTol,projData);
            [Lv,~] = spgSolver(funObj, funProj, L(:), opts.spg);
            L = reshape(Lv,m,n);
            [L,theta] = fe_center_L(L,theta);
        else
            L = zeros(m,n);
        end
        theta = fe_probit(y01,Aobs,L(idx),sigma,opts.lambda,theta);
        obj = obj_1bit(y01,L(idx)+Aobs*theta,f);
        if radius == 0 || abs(obj_last-obj) < opts.tol*abs(obj)
            break;
        end
        obj_last = obj;
    end
end
```


`tracenorm_fe_fit` はブロック座標降下法の本体です。

- **110〜112 行目**：使うセルの計画行列と 0/1 の値、前回の目的関数の初期値です。
- **114〜120 行目**（$L$ の更新）：$\theta$ を固定し、$A\theta$ を「足しておく値」`off` にして、`logObjectiveGeneral(x+off, ...)` を $L$ について最小化します。勾配は $M$ についての勾配と同じです（`off` は定数なので）。解いたら `fe_center_L` で中心化します。
- **121〜123 行目**：半径 0（ランク 0）なら $L=0$ です。
- **124 行目**（$\theta$ の更新）：$L$ を「足しておく値」にして、`fe_probit` で $\theta$ を解きます（前回の $\theta$ から始める）。
- **125〜129 行目**：負の対数尤度の相対変化が $10^{-4}$ 未満、またはランク 0 なら止めます。

\codelabel{causal/TraceNorm_FE.m}

```{.matlab .numberLines startFrom="133"}
function L = truncate_rank(L,r)
    if r == 0
        L = zeros(size(L));
        return;
    end
    [U,S,V] = svd(L,'econ');
    L = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
end
```


- **133〜140 行目**：ランク $r$ に切り詰めます（$r=0$ なら 0 行列）。

ランク 0 では、`tracenorm_fe_fit` は「$L=0$ で `fe_probit` を 1 回」になるので、**$\lambda=1$ の DiDprobit と同じ問題**を解きます。初期値は違いますが、リッジがあるので最大になる点は 1 つで、答えは（収束の誤差の範囲で）同じです。

\needspace{16\baselineskip}

# 14. `MaxNorm_FE`

## 14.1 何をする手法か

$M=UV^\top+A\theta$ で、$U,V$（$r+1$ 列）の各行の長さの 2 乗を $B=\alpha\sqrt r$ 以下に制限します。$\theta$ は制限しません（リッジのみ）。1 回ごとに、（1）$U,V$ を `Max_norm_modified` と同じ射影勾配で動かし、（2）$\theta$ を MM の一歩で動かします。$\tau$ は 20 個の候補から選び、ランクは 0〜10 から検証用の対数尤度で選びます。

\needspace{10\baselineskip}

## 14.2 `MaxNorm_FE.m`（ランクの選択）

（1〜26 行目は宣言とコメントです。）

\codelabel{causal/MaxNorm_FE.m}

```{.matlab .numberLines startFrom="27"}
    if nargin < 5
        X = [];
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),     opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'alpha'),    opts.alpha = 5; end
    if ~isfield(opts,'maxiters'), opts.maxiters = 1000; end
    if ~isfield(opts,'tol'),      opts.tol = 1e-4; end
    if ~isfield(opts,'seed'),     opts.seed = 2022; end
    if ~isfield(opts,'rate'),     opts.rate = 0.8; end
    if ~isfield(opts,'tauSeq'),   opts.tauSeq = []; end
    if ~isfield(opts,'lambda'),   opts.lambda = 1; end
    if ~isfield(opts,'verbose'),  opts.verbose = true; end
    [m,n] = size(Y);
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
```


- **33〜41 行目**：既定値です。ランクの候補 0〜10、$\alpha=5$、最大 1000 回、`tol` $10^{-4}$、乱数の種 2022、学習用 0.8、$\tau$ は自動、$\lambda=1$、表示あり。
- **42〜49 行目**：$\pm1/0$ の符号化、$f$、$f'$、全セルの計画行列です。

\codelabel{causal/MaxNorm_FE.m}

```{.matlab .numberLines startFrom="51"}
    % training / test split (as in MaxNorm_auto_modified)
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n,1);
    ind_test(loc_test) = 1;
    d_test = (1+Ypm(ind_test>0))/2;

    % initialization（順序版と同じく、学習用セルの潜在スコアの行列の上位の特異ベクトル。fe_start を参照）
    % 因子は r+1 列で解くので、上位 max(rSeq)+1 個をとる
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq)+1,m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）
```


- **52〜60 行目**：§1.6 の 80/20 分割です。
- **64〜66 行目**：`fe_start` と `svds` で初期値の材料を作ります。因子は $r+1$ 列で解くので、上位 11 個までとります。

\codelabel{causal/MaxNorm_FE.m}

```{.matlab .numberLines startFrom="68"}
    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        if r == 0
            Lh = zeros(m,n);
            th = theta0;
        else
            rr = min(r+1,size(S,1));
            U0 = UU(:,1:rr)*sqrt(S(1:rr,1:rr));
            V0 = VV(:,1:rr)*sqrt(S(1:rr,1:rr));
            [Lh,th] = Max_norm_FE(Ypm,ind_train,f,fprime,sigma,r,opts.alpha,U0,V0,theta0,A, ...
                                  opts.maxiters,opts.tol,opts.tauSeq,opts.lambda,opts.verbose);
            [Lh,th] = fe_center_L(truncate_rank(Lh,r),th);
        end
        Mh = Lh+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Lb = Lh;
            thb = th;
        end
    end
```


- **72〜74 行目**：ランク 0 なら $L=0$、$\theta=\theta_0$（`fe_start` の probit の固定効果）のままです。
- **76〜80 行目**：ランク $r\ge1$ なら、$r+1$ 列の初期値で `Max_norm_FE`（§14.3）を解きます。
- **81 行目**：ランク $r$ に切り詰めてから、中心化します。
- **83〜90 行目**：検証用セルの対数尤度で、いちばん大きいものを覚えます。

\codelabel{causal/MaxNorm_FE.m}

```{.matlab .numberLines startFrom="93"}
    % refit with the selected rank on all observed entries
    if rnk == 0
        obs = ind_omega(:) > 0;
        theta = fe_probit((1+Ypm(obs))/2,A(obs,:),[],sigma,opts.lambda,thb);
        L = zeros(m,n);
    else
        [U,S2,V] = svd(Lb,'econ');
        rr = min(rnk+1,size(S2,1));
        U0 = U(:,1:rr)*sqrt(S2(1:rr,1:rr));
        V0 = V(:,1:rr)*sqrt(S2(1:rr,1:rr));
        [L,theta] = Max_norm_FE(Ypm,ind_omega,f,fprime,sigma,rnk,opts.alpha,U0,V0,thb,A, ...
                                opts.maxiters,opts.tol,opts.tauSeq,opts.lambda,opts.verbose);
        [L,theta] = fe_center_L(truncate_rank(L,rnk),theta);
    end
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
```


- **94〜97 行目**：ランク 0 が選ばれたら、観測セル全部で `fe_probit`（$\lambda=1$）を解き直します。
- **98〜106 行目**：ランク $r\ge1$ なら、覚えた $L$ の特異値分解から $r+1$ 列の初期値を作り、観測セル全部で解き直し、切り詰めて中心化します。
- **107〜108 行目**：$\hat M$ と予測確率です。

（111〜114 行目の `truncate_rank` は、特異値分解でランク $r$ に切り詰める関数です。）

\needspace{10\baselineskip}

## 14.3 `Max_norm_FE.m`（本体）

（1〜34 行目は宣言とコメントです。）

\codelabel{causal/Max_norm_FE.m}

```{.matlab .numberLines startFrom="35"}
    if nargin < 12 || isempty(maxiters), maxiters = 1000; end
    if nargin < 13 || isempty(tol),      tol = 1e-4; end
    if nargin < 14, tauSeq = []; end
    if nargin < 15 || isempty(lambda), lambda = 0; end
    if nargin < 16 || isempty(verbose), verbose = true; end
    [d1,d2] = size(Y);
    obs = ind_omega(:) > 0;
    y = Y(obs);
    d_obs = (1+y)/2;
    s = nnz(obs);
    B = alpha*sqrt(r)+eps;
    if isempty(tauSeq)
        tauSeq = linspace(0.05, min(5, max(d1,d2)), 20);
    end
    Aobs = A(obs,:);
    Lip = 1/sigma^2;
    solve = fe_lsq_solver(Aobs,max(lambda/Lip,1e-8));
    Fobj = @(mo,t) obj_1bit(d_obs,mo,f)+lambda/2*(t'*t);

    I = abs(Y);
    Yplus = (Y+I)/2;
    Yminus = I-Yplus;
```


- **35〜39 行目**：既定値です。
- **41〜44 行目**：観測セル、その $\pm1$、0/1、数 $s$ です。
- **45〜48 行目**：$B$ と $\tau$ の候補（`Max_norm_modified` と同じ）。
- **49〜51 行目**：`Aobs`、$\mathrm{Lip}=1/\sigma^2$、そして $(A_{\mathrm{obs}}^\top A_{\mathrm{obs}}+\tfrac{\lambda}{\mathrm{Lip}}I)^{-1}b$ を解く関数（`fe_lsq_solver`、§5）です。
- **52 行目**：目的関数 $=$ 負の対数尤度 $+\tfrac{\lambda}{2}\lVert\theta\rVert^2$。
- **54〜56 行目**：`Yplus`, `Yminus` です（§10.4）。

\codelabel{causal/Max_norm_FE.m}

```{.matlab .numberLines startFrom="58"}
    L = U0*V0';
    theta = theta0(:);
    best_tau = tauSeq(1);
    best_obj = inf;
    for count=1:numel(tauSeq)
        tau = tauSeq(count);
        U_last = U0;
        V_last = V0;
        th = theta0(:);
        M_est = U_last*V_last'+reshape(A*th,d1,d2);
        obj_last = Fobj(M_est(obs),th);
```


- **58〜61 行目**：出力の予備の値です。
- **62〜68 行目**：$\tau$ ごとに、同じ初期値 $U_0,V_0,\theta_0$ からやり直します。

\codelabel{causal/Max_norm_FE.m}

```{.matlab .numberLines startFrom="69"}
        for epoch=1:maxiters
            denom1 = max(f(M_est),1e-12);
            denom2 = max(f(-M_est),1e-12);
            G1 = (fprime(M_est)./denom1).*Yplus/s;
            G2 = (fprime(M_est)./denom2).*Yminus/s;
            G  = G2-G1;

            U1 = U_last-tau*G*V_last/sqrt(epoch);
            V1 = V_last-tau*G'*U_last/sqrt(epoch);
            U = proj(U1,B);
            V = proj(V1,B);
            th_new = th-(1/Lip)*solve(Aobs'*(s*G(obs))+lambda*th);
            M_new = U*V'+reshape(A*th_new,d1,d2);
            if any(~isfinite(M_new(:)))
                break;
            end
            obj_new = Fobj(M_new(obs),th_new);
            if ~isfinite(obj_new)
                break;
            end
            check = abs((obj_last-obj_new)/(abs(obj_last)+eps));
            M_est = M_new;
            U_last = U;
            V_last = V;
            th = th_new;
            obj_last = obj_new;
            if epoch > 10 && check < tol
                break;
            end
        end
```


- **70〜79 行目**：`Max_norm_modified` の 63〜75 行目と同じです（勾配 $G$、$U,V$ の一歩、行の射影）。
- **80 行目**：$\theta$ の MM の一歩です（下の式）。`s*G(obs)` は、平均ではなく**合計**の負の対数尤度の勾配です。
- **81〜88 行目**：新しい $M$ と目的関数。有限でなければ打ち切ります。
- **89〜97 行目**：相対変化を計算し、受け入れ、10 回より後で `tol` 未満なら止めます。

**$\theta$ の一歩の導き方。** 負の対数尤度は、各セルの値 $m$ について曲がり具合が $\mathrm{Lip}$ 以下なので、$\theta$ を $d\theta$ だけ動かしたときに

$$
\ell(\theta+d\theta)+\frac{\lambda}{2}\lVert\theta+d\theta\rVert^2\le
\ell(\theta)+\nabla^\top A\,d\theta+\frac{\mathrm{Lip}}{2}\lVert A\,d\theta\rVert^2+\frac{\lambda}{2}\lVert\theta+d\theta\rVert^2
$$

と上から押さえられます（$\nabla$ は $m$ についての勾配）。右辺を最小にする $d\theta$ は

$$
d\theta=-\frac{1}{\mathrm{Lip}}\Bigl(A^\top A+\frac{\lambda}{\mathrm{Lip}}I\Bigr)^{-1}\bigl(A^\top\nabla+\lambda\theta\bigr)
$$

で、これが 80 行目です。右辺が下がるので、目的関数も必ず下がります（$U,V$ を固定したとき）。

\codelabel{causal/Max_norm_FE.m}

```{.matlab .numberLines startFrom="99"}
        if verbose
            fprintf(' rank=%2d tau=%.3f  iters=%4d  obj=%.4f\n', r, tau, epoch, obj_last);
        end
        final_obj = Fobj(M_est(obs),th);
        if isfinite(final_obj) && final_obj < best_obj
            best_obj = final_obj;
            L = U_last*V_last';
            theta = th;
            best_tau = tau;
        end
    end
    info = struct('best_obj',best_obj);
end
```


- **99〜101 行目**：$\tau$ ごとに 1 行表示します（表示される `rank=10 tau=...` の行です）。
- **102〜108 行目**：目的関数がいちばん小さい $\tau$ の結果を残します。

\needspace{16\baselineskip}

# 15. EB1

## 15.1 何をする手法か（モデル）

行（ユーザー）$i$ ごとに、$q$ 次元の潜在ベクトル $m_i=(m_{i1},\dots,m_{iq})$ を考えます。

$$
m_i\sim N_q(0,\Sigma)\ \ (\text{行ごとに独立}),\qquad z_{it}=m_{it}+\varepsilon_{it},\ \ \varepsilon_{it}\sim N(0,1),\qquad Y_{it}=1(z_{it}>0)
$$

すると $\Pr(Y_{it}=1\mid m)=\Phi(m_{it})$ です。$\Sigma$（$q\times q=31\times31$）は「週どうしがどう一緒に動くか」を表し、データから推定します（**経験ベイズ**）。あるユーザーの観測した週の値が、$\Sigma$ を通して、同じユーザーの欠けた週の予測に使われます。予測は

$$
\hat p_{it}=\mathrm E\bigl[\Phi(m_{it})\mid\text{観測した }Y;\ \hat\Sigma\bigr]
$$

です。低ランクを仮定しない代わりに、全ユーザーで共通の $\Sigma$ を使って、ユーザーどうしの情報を借ります。

\needspace{10\baselineskip}

## 15.2 アルゴリズム：モンテカルロ EM とギブスサンプラー

$\Sigma$ は周辺尤度を最大にするように **EM アルゴリズム**で求めます。E ステップで必要な $\mathrm E[m_im_i^\top\mid Y]$ が式で書けないので、**ギブスサンプラー**（条件つき分布から交互に乱数を引く方法）で近似します（**モンテカルロ EM**）。

1. $z\mid m,Y$：セルごとに独立です。$Y=1$ なら $N(m_{it},1)$ を $(0,\infty)$ に切ったもの、$Y=0$ なら $(-\infty,0)$ に切ったもの、観測なし（NaN）なら切らない $N(m_{it},1)$ です。
2. $m_i\mid z_i$：正規分布 $N(\text{covM}\,z_i,\ \text{covM})$、$\text{covM}=(\Sigma+I)^{-1}\Sigma$ です。事前分布の精度（分散の逆行列）$\Sigma^{-1}$ と、$z_i$ から来る精度 $I$ を足すと、事後の分散が $(\Sigma^{-1}+I)^{-1}=(\Sigma+I)^{-1}\Sigma$ になります。
3. M ステップ：$\Sigma\leftarrow\frac1p\sum_i\mathrm E[m_im_i^\top]$（引いた $M$ の平均で近似）。

\needspace{10\baselineskip}

## 15.3 `EB1.m` を 1 行ずつ

（1〜14 行目は宣言とコメントです。）

\codelabel{EB1.m}

```{.matlab .numberLines startFrom="15"}
    if nargin < 4 %変数が4未満の時
        EPS_SIGMA = 0;
    end
    burnin = 0; %MCMCで最初に捨てる反復
    p = size(Y,1);
    q = size(Y,2);
    pred_EB = zeros(p,q);
    SIGMA = eye(q);

    Z = zeros(p,q);
    M = zeros(p,q);
```


- **15〜17 行目**：止める基準 `EPS_SIGMA` の既定値は 0 です。相対変化が 0 未満になることはないので、**途中では止まらず、必ず `max_iter`（= `iter_EB` = 20）回まわります**。
- **18 行目**：`burnin` = 0。EM の各回で捨てる乱数はありません。連鎖（$Z,M$）は EM の回をまたいで続くので、前の回の続きから始まります。
- **19〜21 行目**：大きさと予測の入れ物です。
- **22 行目**：$\Sigma$ の初期値は単位行列です。
- **24〜25 行目**：連鎖の初期値 $Z=M=0$ です。

\codelabel{EB1.m}

```{.matlab .numberLines startFrom="27"}
    for cnt=1:max_iter
        SIGMA_prev = SIGMA;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
        covM = (covM+covM')/2;
        pred_EB = zeros(p,q);
        SIGMA = zeros(q,q);
```


- **28 行目**：前の回の $\Sigma$ を覚えます。
- **29 行目**：$\text{covM}=(\Sigma+I)^{-1}\Sigma$ です。`A\B` は $AX=B$ の解で、逆行列を作らずに計算します。
- **30 行目**：丸め誤差で崩れた対称性を直します（`mvnrnd` は対称な分散行列が必要）。
- **31〜32 行目**：この回の集計の入れ物を 0 にします。

\codelabel{EB1.m}

```{.matlab .numberLines startFrom="34"}
        for mc=1:burnin+nmc
            Z(Y==1) = trandnorm(M(Y==1), 1, 0, inf);%ベクトルに変換して処理
            Z(Y==0) = trandnorm(M(Y==0), 1, -inf, 0);%ベクトルに変換して処理
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);%ベクトルに変換して処理, nnzは0でないものの数
            M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
            if mc > burnin
                pred_EB = pred_EB+normcdf(M)/nmc; %3.2の近似式(各iterでN回足される)最後のiter以外捨てる
                SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される
            end
        end
```


- **35 行目**：$Y=1$ のセルの $z$ を、平均 $m$・標準偏差 1 の正規分布を $(0,\infty)$ に切ったものから引きます（`trandnorm`、§15.4）。`M(Y==1)` は該当セルを列優先で並べたベクトルで、結果を同じ並びで `Z(Y==1)` に戻します。
- **36 行目**：$Y=0$ のセルは $(-\infty,0)$ に切ります。
- **37 行目**：観測なし（処置セル・プラセボセル）のセルは、切らない $N(m,1)$ です。
- **38 行目**：$m_i\mid z_i$ を全行まとめて引きます。`mvnrnd` に $p\times q$ の平均の行列を渡すと、行 $i$ を $N(z_i\,\text{covM},\ \text{covM})$ から引きます（行ベクトルで書いた $\text{covM}\,z_i$）。
- **39〜42 行目**：集計します。予測は $\Phi(m_{it})$ の平均、$\Sigma$ は $M^\top M/p$ の平均です（`nmc` = 100 回分）。

\codelabel{EB1.m}

```{.matlab .numberLines startFrom="44"}
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro'); %フロベニウスノルム

        fprintf('iteration = %d\n', cnt);

        if rel_SIGMA < EPS_SIGMA
            disp('SIGMA update saturated');
            break;
        end
    end
```


- **44 行目**：$\Sigma$ の相対変化（フロベニウスノルム）です。
- **46 行目**：`iteration = 1` のような表示です。
- **48〜51 行目**：`EPS_SIGMA` = 0 なので、ここで止まることはありません。

\codelabel{EB1.m}

```{.matlab .numberLines startFrom="53"}
    pred_EB(pred_EB<0) = 0;%最後の推定について[0,1]で区切る
    pred_EB(pred_EB>1) = 1;
```


- **53〜54 行目**：[0, 1] にクリップします。$\Phi$ の平均なのではじめから [0, 1] に入っていて、実際には何も変わりません。

予測 `pred_EB` は、**最後の EM の回の 100 回分の平均**です。

\needspace{10\baselineskip}

## 15.4 `trandnorm.m`（切断正規分布の乱数）

\codelabel{trandnorm.m}

```{.matlab .numberLines startFrom="2"}
    if ~(a < b)
        error('trandnorm:BadInterval', 'Require a < b.');
    end

    % Standardize bounds
    alpha = (a - mu) ./ sigma;
    beta  = (b - mu) ./ sigma;

    % Standard Normal CDF via erfc (toolbox-free)
    Phi  = @(z) 0.5 .* erfc(-z ./ sqrt(2));
    % Inverse CDF via erfcinv
    PhiI = @(p) -sqrt(2) .* erfcinv(2 .* p);

    % CDF at bounds, with semi-infinite support
    Pa = (isinf(alpha) & alpha < 0) .* 0 + (~isinf(alpha)) .* Phi(alpha);
    Pb = (isinf(beta)  & beta  > 0) .* 1 + (~isinf(beta))  .* Phi(beta);

    Pa = double(Pa); Pb = double(Pb);
    if ~(Pa < Pb)
        error('trandnorm:Degenerate', 'CDF interval collapsed (check a,b, mu,sigma).');
    end

    % Uniforms on the CDF interval and map back with inverse CDF
    U = rand(length(mu),1);
    P = Pa + U .* (Pb - Pa);

    % Clamp to (0,1) for numerical safety (extreme tails)
    tiny = realmin;  % ~2.2e-308
    P = max(min(P, 1 - tiny), tiny);

    Z = PhiI(P);            % standard normal, truncated
    X = mu + sigma .* Z;    % scale & shift
```


- **2〜4 行目**：区間 $(a,b)$ が正しいか確かめます。
- **7〜8 行目**：区間を標準化します（$\alpha=(a-\mu)/\sigma$ など）。
- **11 行目**：$\Phi(z)=\tfrac12\mathrm{erfc}(-z/\sqrt2)$（ツールボックスを使わない書き方）。
- **13 行目**：その逆関数 $\Phi^{-1}(u)=-\sqrt2\,\mathrm{erfcinv}(2u)$。
- **16〜17 行目**：区間の両端での $\Phi$ の値です。$-\infty$ なら 0、$+\infty$ なら 1 にします。
- **19〜22 行目**：区間がつぶれていないか確かめます。`if` にベクトルを渡すと「全要素が真のときだけ真」なので、エラーになるのは**全部**つぶれたときだけです。
- **25〜26 行目**：$[\Phi(\alpha),\Phi(\beta)]$ の一様乱数 $P$ を作ります。
- **29〜30 行目**：$P$ を $(0,1)$ の内側に収めます。
- **32〜33 行目**：$\Phi^{-1}(P)$ は、区間 $(\alpha,\beta)$ に切った標準正規分布に従います（**逆関数法**）。それを $\mu+\sigma Z$ に戻します。

\needspace{10\baselineskip}

## 15.5 `causal_methods` での EB1

`EB1(Ycf,100,20)` を呼び、事前平均 `MU` は 0、`Mhat = norminv(pred)` です（§1.4）。信用区間は、推定した $\Sigma$ を使って `EB_ATT_draws` で別に作ります（§18）。

\needspace{16\baselineskip}

# 16. EB2

## 16.1 何が変わるか

事前分布を $m_i\sim N_q(\mu,\Sigma)$ にして、週ごとの平均 $\mu$（$q\times1$）も推定します。変わるのは次の 2 か所です。

- $m_i\mid z_i$ の平均が $\text{covM}\,(\Sigma^{-1}\mu+z_i)$ になります（事前の平均の分が足される）。
- M ステップで、$\mu=\frac1p\sum_i\mathrm E[m_i]$、$\Sigma=\frac1p\sum_i\mathrm E[m_im_i^\top]-\mu\mu^\top$ とします。

\needspace{10\baselineskip}

## 16.2 1 行ずつ

（1〜16 行目は宣言とコメントです。）

\codelabel{EB2.m}

```{.matlab .numberLines startFrom="17"}
    if nargin < 4
        EPS_mu = 0;
    end
    if nargin < 5
        EPS_SIGMA = 0;
    end
    burnin = 0;
    p = size(Y,1);
    q = size(Y,2);
    pred_EB = zeros(p,q);
    mu = zeros(q,1);
    SIGMA = eye(q);

    Z = zeros(p,q);
    M = ones(p,1)*mu';%mvnrnd(zeros(1,q),SIGMA_prev,p);
```


- **17〜22 行目**：止める基準の既定値は 0 で、EB1 と同じく必ず 20 回まわります。
- **23〜28 行目**：初期値 $\mu=0$、$\Sigma=I$。
- **30〜31 行目**：連鎖の初期値 $Z=0$、$M=$ 各行が $\mu^\top$（はじめは 0）。

\codelabel{EB2.m}

```{.matlab .numberLines startFrom="33"}
    for cnt=1:max_iter
        mu_prev = mean(mu,2);
        SIGMA_prev = mean(SIGMA,3);
        tmp = SIGMA_prev\mu_prev;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;
        covM = (covM+covM')/2;
        pred_EB = zeros(p,q);
        mom1 = zeros(q,1);
        mom2 = zeros(q,q);
```


- **34〜35 行目**：`mean(mu,2)` と `mean(SIGMA,3)` は、ベクトル・行列そのものを返すだけです（何も平均しません）。
- **36 行目**：$\Sigma^{-1}\mu$ です（`\` で解く）。
- **37〜41 行目**：$\text{covM}$ と集計の入れ物です（EB1 と同じ）。

\codelabel{EB2.m}

```{.matlab .numberLines startFrom="42"}
        for mc=1:burnin+nmc
            Z(Y==1) = trandnorm(M(Y==1), 1, 0, inf); %Y＝1のときのZを生成
            Z(Y==0) = trandnorm(M(Y==0), 1, -inf, 0); %Y＝0のときのZを生成
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1); %観測されていない位置に対するZを生成
            M = mvnrnd((ones(p,1)*tmp'+Z)*covM,covM); %Mのsampleを生成
            if mc > burnin
                pred_EB = pred_EB+normcdf(M)/nmc; %Y=1となる確率(最後のiter以外削除される)
                mom1 = mom1+sum(M)'/p/nmc; %第1次元(行)についてp個を足す、つまり各列ごとに全行を合計する。1*qの行ベクトルになる
                mom2 = mom2+M'*M/p/nmc;
            end
        end
```


- **43〜45 行目**：EB1 の 35〜37 行目と同じです。
- **46 行目**：行 $i$ を $N\bigl((\mu^\top\Sigma^{-1}+z_i)\,\text{covM},\ \text{covM}\bigr)$ から引きます。
- **48 行目**：予測の集計（EB1 と同じ）。
- **49 行目**：$\mathrm E[m_i]$ の行平均（列ごとの和を $p$ で割る）を集計します。
- **50 行目**：$\mathrm E[M^\top M]/p$ を集計します。

\codelabel{EB2.m}

```{.matlab .numberLines startFrom="53"}
        mu = mom1;
        SIGMA = mom2-mom1*mom1'; %分散の式を式変形

        rel_mu = norm(mu-mu_prev)/norm(mu_prev);
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro');

        fprintf('iteration = %d\n', cnt);

        if rel_mu < EPS_mu
            disp('mu update saturated');
            break;
        end
        if rel_SIGMA < EPS_SIGMA
            disp('SIGMA update saturated');
            break;
        end
    end
```


- **53〜54 行目**：$\mu$ と $\Sigma=\mathrm E[mm^\top]-\mu\mu^\top$（分散の公式）です。
- **56〜57 行目**：相対変化です。1 回目は前の $\mu$ が 0 なので 0 で割ることになりますが、止まらないだけで害はありません。
- **61〜68 行目**：基準が 0 なので止まりません。

（70〜71 行目は EB1 と同じクリップです。）

\needspace{10\baselineskip}

## 16.3 EB1 と EB2 の違いが表に出るところ

EB1 のモデルでは、事前には $m_{it}+\varepsilon_{it}\sim N(0,\Sigma_{tt}+1)$ なので、**どのセルも事前の $\Pr(Y_{it}=1)$ がちょうど 0.5** です。1 の割合が約 0.16 のこのデータでは、EB1 は「ほかの週の観測による事後の修正」だけで低い確率を作らなければならず、予測が 0.5 の方へ引っぱられて高くなりがちです。表の EB1 は bias が $-0.042$（予測が実際より高い）、ECE が 0.16 で、これと合っています。README の「EB1 はベースレートが 0.5 から遠いデータに不向き」は、このことです。EB2 は $\mu_t$ で週ごとの水準を学ぶので（事前の $\Pr=\Phi\bigl(\mu_t/\sqrt{1+\Sigma_{tt}}\bigr)$）、この問題がありません。表でも EB2 の log loss（0.465）は全手法で最小、ECE（0.045）も小さいです。

\needspace{16\baselineskip}

# 17. EB3（今回の表には出ない）

## 17.1 何が変わるか

事前平均を共変量の回帰にします。ユニットの共変量（$p\times d$）なら $m_i\sim N_q(B^\top x_i,\Sigma)$（$x_i=(1,X_{i1},\dots,X_{id})$、係数は週ごとに違う）、時点で変わる共変量（$p\times q\times d$）なら $m_i\sim N_q(\mu+X_i\gamma,\Sigma)$ です。今回は `X = []` なので呼ばれません。`X = []` で呼ぶと EB2 と同じになります。

\needspace{10\baselineskip}

## 17.2 1 行ずつ

（1〜29 行目は宣言とコメントです。）

\codelabel{causal/EB3.m}

```{.matlab .numberLines startFrom="30"}
    if nargin < 5
        EPS_B = 0;
    end
    if nargin < 6
        EPS_SIGMA = 0;
    end
    burnin = 0;
    p = size(Y,1);
    q = size(Y,2);
    timevar = ~isempty(X) && ndims(X) == 3;
    if timevar
        d = size(X,3);
        B = zeros(q+d,1);
    else
        Xt = [ones(p,1) X];
        XtX = Xt'*Xt;
        B = zeros(size(Xt,2),q);
    end
    MU = zeros(p,q);
    SIGMA = eye(q);
    pred_EB = zeros(p,q);

    % 連鎖の初期値は EM の前に 1 回だけ置き、EM の回をまたいで続ける
    % （EB2.m の Z = zeros, M = ones(p,1)*mu' と同じ。最初は MU = 0）
    Z = zeros(p,q);
    M = MU;
```


- **30〜38 行目**：既定値と大きさです（EB2 と同じ）。
- **39〜47 行目**：共変量の形で分かれます。時点で変わるなら係数 $B=(\mu,\gamma)$（$q+d$ 個）、ユニットの共変量なら $\tilde X=[\mathbf 1, X]$ と $\tilde X^\top\tilde X$ を作り、$B$ は $(d+1)\times q$ です。
- **48〜50 行目**：事前平均の行列 `MU`（はじめは 0）、$\Sigma=I$、予測の入れ物です。
- **54〜55 行目**：連鎖の初期値です（EB2 と同じ）。

\codelabel{causal/EB3.m}

```{.matlab .numberLines startFrom="57"}
    for cnt=1:max_iter
        B_prev = B;
        SIGMA_prev = SIGMA;
        tmp = MU/SIGMA_prev;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;
        covM = (covM+covM')/2;
        pred_EB = zeros(p,q);
        momM = zeros(p,q);
        mom2 = zeros(q,q);
        for mc=1:burnin+nmc
            Z(Y==1) = trandnorm(M(Y==1), 1, 0, inf);
            Z(Y==0) = trandnorm(M(Y==0), 1, -inf, 0);
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);
            M = mvnrnd((tmp+Z)*covM,covM);
            if mc > burnin
                pred_EB = pred_EB+normcdf(M)/nmc;
                momM = momM+M/nmc;
                mom2 = mom2+M'*M/p/nmc;
            end
        end
```


- **60 行目**：$\mathrm{MU}\,\Sigma^{-1}$（行ごとに $\mu_i^\top\Sigma^{-1}$）。EB2 の `tmp` を行ごとに変えたものです。
- **67〜70 行目**：EB2 と同じギブスサンプラーです。
- **72〜74 行目**：予測、$\mathrm E[M]$（セルごと）、$\mathrm E[M^\top M]/p$ を集計します。

\codelabel{causal/EB3.m}

```{.matlab .numberLines startFrom="77"}
        if timevar
            Q = inv(SIGMA_prev);
            Q = (Q+Q')/2;
            H = zeros(q+d,q+d);
            g = zeros(q+d,1);
            H(1:q,1:q) = p*Q;
            g(1:q) = Q*sum(momM,1)';
            for j=1:d
                XjQ = X(:,:,j)*Q;
                H(1:q,q+j) = sum(XjQ,1)';
                H(q+j,1:q) = H(1:q,q+j)';
                g(q+j) = sum(sum(XjQ.*momM));
                for k=1:d
                    H(q+j,q+k) = sum(sum(XjQ.*X(:,:,k)));
                end
            end
            B = (H+1e-8*eye(q+d))\g;
            MU = ones(p,1)*B(1:q)';
            for j=1:d
                MU = MU+B(q+j)*X(:,:,j);
            end
        else
            B = XtX\(Xt'*momM);
            MU = Xt*B;
        end
```


- **77〜97 行目**（時点で変わる共変量）：$\Sigma$ を固定して、$\sum_i(m_i-\mu-X_i\gamma)^\top\Sigma^{-1}(m_i-\mu-X_i\gamma)$ を最小にする $(\mu,\gamma)$ を求めます（**一般化最小二乗**）。`H` と `g` はその正規方程式の係数と右辺で、93 行目で解きます（$10^{-8}I$ は安全策）。94〜97 行目で `MU` を作り直します。
- **98〜101 行目**（ユニットの共変量）：$B=(\tilde X^\top\tilde X)^{-1}\tilde X^\top\mathrm E[M]$ の最小二乗です。全週で同じ $\Sigma$ と同じ説明変数なので、一般化最小二乗と普通の最小二乗の答えが一致します。`X = []` なら $\tilde X=\mathbf 1$ で、$B$ は $\mathrm E[M]$ の行平均、つまり EB2 の $\mu^\top$ です。

\codelabel{causal/EB3.m}

```{.matlab .numberLines startFrom="102"}
        SIGMA = mom2-(MU'*momM+momM'*MU-MU'*MU)/p;
        SIGMA = (SIGMA+SIGMA')/2;
        rel_B = norm(B-B_prev,'fro')/norm(B_prev,'fro');
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro');

        fprintf('iteration = %d\n', cnt);

        if rel_B < EPS_B
            disp('B update saturated');
            break;
        end
        if rel_SIGMA < EPS_SIGMA
            disp('SIGMA update saturated');
            break;
        end
    end
```


- **102 行目**：$\Sigma=\frac1p\sum_i\mathrm E[(m_i-\mu_i)(m_i-\mu_i)^\top]$ を展開した式です。
- **103 行目**：対称にそろえます。
- **104〜116 行目**：相対変化と表示。基準が 0 なので止まりません。

\needspace{16\baselineskip}

# 18. `EB_ATT_draws`（EB の信用区間）

## 18.1 何をするか

推定した $\mu,\Sigma$ を固定して、EB と同じギブスサンプラーをもう一度走らせ、引いた $m$ ごとに「処置セルの $Y(0)$」を 1 組作って ATT を計算します。その 200 個の ATT の 2.5% 点と 97.5% 点が、95% 信用区間です（`causal_methods` の 204 行目）。

\needspace{10\baselineskip}

## 18.2 1 行ずつ

（1〜25 行目は宣言とコメントです。）

\codelabel{causal/EB_ATT_draws.m}

```{.matlab .numberLines startFrom="26"}
    if nargin < 7
        burnin = 50;
    end
    p = size(Ycf,1);
    q = size(Ycf,2);
    SIGMA = (SIGMA+SIGMA')/2;
    tmp = MU/SIGMA;
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    ytr = Yobs(treated);
    ntr = nnz(treated);
    % 連鎖は事前平均 MU から始める（EB2.m の M = ones(p,1)*mu' と同じ。EB1 では MU = 0）
    Z = zeros(p,q);
    M = MU;
    ATT_draws = zeros(ndraw,1);
    ATTp_draws = zeros(ndraw,1);
    pred0 = zeros(p,q);
    for it=1:burnin+ndraw
        Z(Ycf==1) = trandnorm(M(Ycf==1), 1, 0, inf);
        Z(Ycf==0) = trandnorm(M(Ycf==0), 1, -inf, 0);
        Z(isnan(Ycf)) = M(isnan(Ycf))+randn(nnz(isnan(Ycf)), 1);
        M = mvnrnd((tmp+Z)*covM,covM);
        if it > burnin
            k = it-burnin;
            mtr = M(treated);
            Y0draw = double(mtr+randn(ntr,1)>0);
            ATT_draws(k) = mean(ytr-Y0draw);
            ATTp_draws(k) = mean(ytr-normcdf(mtr));
            pred0 = pred0+normcdf(M)/ndraw;
        end
    end
```


- **26〜28 行目**：捨てる回数の既定値は 50 です（`causal_methods` も 50 を渡す）。
- **31〜34 行目**：$\Sigma$ を対称にし、$\mathrm{MU}\,\Sigma^{-1}$ と $\text{covM}$ を作ります（EB と同じ）。
- **35〜36 行目**：処置セルの観測値と数です。
- **38〜39 行目**：連鎖を $Z=0$、$M=\mathrm{MU}$ から始めます。
- **44〜47 行目**：EB と同じギブスサンプラーです。`Ycf` では処置セルが NaN なので、そこは観測なしとして引かれます。
- **48〜49 行目**：最初の 50 回は捨てます。
- **50〜51 行目**：処置セルの $m$ に、新しい雑音 $\varepsilon\sim N(0,1)$ を足して 0 と比べ、$Y(0)$ の 0/1 を 1 組作ります（事後予測分布からの 1 つの値）。
- **52 行目**：その組での ATT $=\frac1n\sum_{\mathcal T}(Y_{it}-Y_{it}(0))$ です。
- **53 行目**：$Y(0)$ の代わりに確率 $\Phi(m)$ を使った版です（`causal_methods` では使いません）。
- **54 行目**：予測確率の平均も集計します（これも `causal_methods` では使いません）。

\needspace{10\baselineskip}

## 18.3 区間の幅の中身

この区間は「**このサンプルの ATT**」についての区間なので、$Y(0)$ そのものの 0/1 のばらつき（ベルヌーイの雑音）も含みます。プラセボセルが $n\approx700$、確率が約 0.155 なら、それだけで標準偏差は $\sqrt{0.155\times0.845/700}\approx0.014$、95% の幅は約 $3.92\times0.014\approx0.054$ です（$n$ は §1.1 の目安）。表の幅（EB1 0.086、EB2 0.068）がこれより広い分は、$m$ の推定の不確かさから来ます（幅ではなく分散が足し合わされます）。なお、点推定（`causal_methods` の 196 行目、EM の最後の回の `pred` から）と区間（この別の連鎖から）は別々に計算されています（`CAUSAL_CODE_GUIDE` §6）。

\needspace{16\baselineskip}

# 19. 表の列はどう計算されるか

## 19.1 `causal_metrics.m`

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

\needspace{10\baselineskip}

## 19.2 `causal_summary.m`

```{.matlab .numberLines startFrom="22"}
            e = s.ATT_err(ip,:);
            v = [nmean(e), sqrt(nmean(e.^2)), nmean(s.KL_unobs(ip,:)), ...
```

- **22 行目**：繰り返しごとの ATT の誤差を取り出します。今回は繰り返し 1 回なので、値は 1 つです。
- **23 行目**：`bias` = 誤差の平均、`RMSE` = 誤差の 2 乗平均の平方根です。値が 1 つだけなら、bias = $e$、RMSE = $\lvert e\rvert$ です。**表で bias と RMSE が同じ（MaxNorm と EB1 は符号だけ違う）のはこのため**です。残りの列は、§19.1 の指標の平均（ここでは 1 回分の値そのもの）です。


\needspace{16\baselineskip}

# 20. 表を読む

| 手法 | bias | RMSE | logloss | acc | ECE | time |
|:--|--:|--:|--:|--:|--:|--:|
| Naive | 0.0223 | 0.0223 | 0.4695 | 0.8224 | 0.0223 | 0.00 |
| DiD | 0.0434 | 0.0434 | 1.0766 | 0.8052 | 0.0859 | 0.02 |

\needspace{10\baselineskip}

## 20.1 Naive の行は、表だけで全部説明できる

記号を $\bar y=\bar y_{\mathcal T}$（プラセボセルでの活動率）、$\hat c$（制御セルでの活動率 ＝ Naive の予測）とします。

1. **bias**：§2.3 より $\widehat{\mathrm{ATT}}=\bar y-\hat c$、真値は 0 なので、bias $=\bar y-\hat c=0.0223$。
2. **acc**：$\hat c<0.5$ なので、Naive は全セルで「0（活動なし）」と予測します。当たるのは実際に 0 のセルなので、acc $=1-\bar y=0.8224$。よって **$\bar y=0.1776$**。
3. **ECE**：全セルの予測が同じ $\hat c$ なので、全セルが 1 つのビンに入ります。§19.1 の式でビンが 1 つだけなら、ECE $=\lvert\hat c-\bar y\rvert$。**これは bias の絶対値と同じ**です（summary.txt では、どちらも 0.02235）。
4. 1. と 2. から **$\hat c=0.1776-0.0223=0.1553$**。
5. **logloss**：予測が全セル $\hat c$ なので、
   $$
   -\bigl[\bar y\log\hat c+(1-\bar y)\log(1-\hat c)\bigr]
   =0.1776\times1.863+0.8224\times0.169\approx0.4696
   $$
   となり、表の 0.4695 と丸めの誤差の範囲で一致します（acc が 4 桁に丸められているため）。

**読み取れること。** プラセボセル（16〜31 週）の活動率は 17.8%、制御セル全体は 15.5% で、本当の効果は 0 なのに、Naive は「処置で活動率が 2.2 ポイント上がった」と答えています。§2.5 のとおり、比べている週が違うことによる偏りです（ただし、§20.4 の注意も見てください）。

\needspace{10\baselineskip}

## 20.2 一般に、プラセボ検査では |bias| ≤ ECE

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

\needspace{10\baselineskip}

## 20.3 DiD の行

**bias 0.0434。** 196 行目の式のとおり、プラセボセルでの $Y_{it}-(\hat a_i+\hat b_t)$ の平均です。DiD の補完値は、実際の活動率より平均で 0.043 低かった、ということです。DiD は週の効果 $\hat b_t$ を引くので、Naive の「週が違う」ことによる偏りは取り除けるはずです。それでも偏りが残る（しかも Naive より大きい）理由は、コードからは決まりません。考えられるのは次の 2 つです。

- **平行トレンドが成り立っていない。** たとえば、MovieLens に途中から加わったユーザーは、前半の週の活動が 0 で、後半から急に活動します。早くからいて途中でやめたユーザーは、その逆です。どちらも「水準 $a_i$ ＋ 共通の週の効果 $b_t$」の形には乗りません。
- **1 回だけの割当による偶然のばらつき**（§20.4）。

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

**acc 0.8052。** 全部 0 と予測する Naive（0.8224）より低い値です。1 の割合が 0.18 しかないデータでは、「全部 0」がすでに 0.82 当たるので、0.5 で切る正解率は手法の違いを見るのに向きません（§22 の Q6）。

**ECE 0.0859。** 予測が 0 から 1 まで散らばるので、ビンが複数になり、Naive と違って bias とは一致しません（§20.2）。

**time 0.02 秒。** 制御セル約 7,900 個 × 307 列の疎な最小二乗を 1 回解くだけなので、一瞬です。

\needspace{10\baselineskip}

## 20.4 表を読むときの注意

（1）**繰り返しは 1 回だけです。** プラセボ割当（どのユーザーを、何週から）は乱数で 1 回だけ決めています。`rng('default')` なので毎回同じ割当になりますが、「1 つの割当での結果」であることに変わりはありません。手法の間の 0.01〜0.04 程度の差が、割当をやり直しても同じ順に出るかは、この表からは分かりません。判断するには、割当を何通りか（たとえば `rng(mc)` で 10 通り）変えて平均する必要があります。

（2）**`k_placebo` = 5 は使われていません。** `placebo_assign` は、本当の処置があるデータでは「処置が始まる直前の $k$ 週」を偽の処置にしますが、このデータには本当の処置が無いので、§1.1 の分岐でランダムな割当に切りかわり、$k$ は使われません。表の見出しの「k_placebo = 5」は、ただのラベルです。`panel.csv` に本当の処置があるデータを入れたときは、$k$ が使われます。


\needspace{22\baselineskip}

\needspace{10\baselineskip}

## 20.5 ほかの手法の行

| 手法 | bias | logloss | acc | ECE | rank | time |
|:--|--:|--:|--:|--:|--:|--:|
| Naive | 0.0223 | 0.4695 | 0.8224 | 0.0223 | – | 0.00 |
| DiD | 0.0434 | 1.0766 | 0.8052 | 0.0859 | – | 0.02 |
| DiDprobit | 0.0420 | 0.7247 | 0.8121 | 0.0904 | – | 0.05 |
| MCNNM | 0.0420 | 0.9334 | 0.8121 | 0.0975 | – | 0.09 |
| MMGN | 0.0366 | 0.6154 | 0.8034 | 0.0873 | 1 | 1.31 |
| TraceNorm | 0.0276 | 0.4930 | 0.8034 | 0.0698 | 1 | 1.08 |
| MaxNorm | -0.1180 | 0.5236 | 0.7672 | 0.1251 | 3 | 98.49 |
| `MMGN_FE` | 0.0387 | 0.5254 | 0.8086 | 0.0842 | 0 | 3.19 |
| `TraceNorm_FE` | 0.0386 | 0.5262 | 0.8086 | 0.0785 | 0 | 6.01 |
| `MaxNorm_FE` | 0.0659 | 0.5651 | 0.8086 | 0.1150 | 10 | 62.68 |
| EB1 | -0.0418 | 0.6179 | 0.7724 | 0.1599 | – | 2.89 |
| EB2 | 0.0276 | 0.4650 | 0.8190 | 0.0453 | – | 2.78 |

（`rank` は `summary.txt` の「選ばれたランク」です。）

**（1）`MMGN_FE` と `TraceNorm_FE` はほぼ同じ行です。** どちらもランク 0 を選んだので、中身は「$\lambda=1$ の probit DiD」で、同じ問題を解いています（§13.2 の最後）。bias（0.0387 と 0.0386）、log loss（0.5254 と 0.5262）、acc（同じ）がほぼ一致します。ECE が少し違う（0.0842 と 0.0785）のは、`MMGN_FE` の止め方が粗い（目的関数の相対変化 $10^{-4}$）ため予測がわずかにずれ、ビンの境目をまたぐセルが変わるためと考えられます。

**（2）DiDprobit との違いはリッジ $\lambda$ です。** 同じ probit DiD でも、DiDprobit（$\lambda=0.01$）の log loss は 0.72、`*_FE` のランク 0（$\lambda=1$）は 0.53 です。§6.4 の完全分離で考えると、説明がつきます。制御期間の $k$ 週に一度も活動しなかったユーザーの $a_i$ は、週の効果を無視して単純化すると、$\lambda\lvert a_i\rvert=k\,\phi(a_i)/\bigl(1-\Phi(a_i)\bigr)$ で止まります。$k=15$ なら、

| | $a_i$ の止まる値 | 予測確率 $\Phi(a_i)$ | そのセルが実際は 1 のときの log loss |
|:--|--:|--:|--:|
| $\lambda=0.01$（DiDprobit） | $-3.23$ | 0.0006 | 7.4 |
| $\lambda=1$（`*_FE` のランク 0） | $-1.64$ | 0.050 | 3.0 |

です（あくまで目安の計算です）。このようなユーザーがプラセボ期間に活動を始めると、$\lambda$ が小さいほど大きな損失が入ります。DiD（クリップで確率 0、損失 27.6）→ DiDprobit（7.4 程度）→ `*_FE`（3.0 程度）の順に log loss が下がっていくのは、この仕組みと合っています。

**（3）MMGN と TraceNorm はどちらもランク 1 です。** 固定効果の無いランク 1 の $L=uv^\top$ は、「ユーザーの活動の強さ $u_i$ × 週の型 $v_t$」の掛け算の形で、固定効果に近い役割を果たせます。同じランク 1 でも、MMGN はランク 1 の最尤、TraceNorm は核ノルムの球の中の解を切り詰めたものなので、推定は違います（log loss 0.62 と 0.49）。

**（4）MaxNorm は予測が高すぎます。** bias が $-0.118$ で、$\lvert\text{bias}\rvert$/ECE が 0.94（§20.2）なので、ほとんどのビンで予測が実際より高い、と読めます。計算時間 98 秒の理由は §10.6 です。

**（5）`MaxNorm_FE` はランク 10（候補の上限）を選びました。** 候補の端が選ばれているので、もっと大きいランクの方が良い可能性もあります。

**（6）EB1 と EB2。** EB1 の予測が高すぎる（bias $-0.042$、ECE 0.16）理由は §16.3 です。EB2 は log loss が全手法で最小です。`cover` はどちらも 1 ですが、1 回だけの結果なので「区間が 0 を含んだ」というだけで、割合（被覆率）ではありません。区間の幅（0.086 と 0.068）の中身は §18.3 です。

**（7）計算時間。** 一瞬で終わるのは、反復のない Naive・DiD と、反復の少ない DiDprobit・MCNNM です。MMGN・TraceNorm・EB は数秒、`*_FE` は 3〜6 秒（`MaxNorm_FE` は 63 秒）、MaxNorm は 98 秒です。

\needspace{16\baselineskip}

# 21. 読んでいて気づいた点

`.m` ファイルは書き換えていません。直すかどうかの判断のための材料です。

**（1）EB の乱数は、スクリプトの `rng(mc)` ではなく 2022 の系列から始まります。** MCNNM（35 行目）、`MMGN_probit_auto`（84 行目）、`TraceNorm_auto`（49 行目）、`MaxNorm_auto_modified`（52 行目）、`MMGN_FE`（53 行目）、`TraceNorm_FE`（64 行目）、`MaxNorm_FE`（52 行目）は、データを分けるために `rng(2022)` を呼びます。`rng` は MATLAB 全体の乱数の状態を書きかえるので、`causal_methods` でこれらの後に走る EB1・EB2・`EB_ATT_draws` の乱数は、「最後に `rng(2022)` を呼んだ手法（既定の並びでは `MaxNorm_FE`）の分割の後」の状態から始まります。スクリプトの `rng(mc)` は処置の割当には効きますが、EB の乱数には届きません。そのため、繰り返し（`mc`）ごとの EB のモンテカルロ誤差は、同じ 2022 の乱数列の少しずれた位置から作られ、独立とは言えません。今回のプラセボ検査は 1 回だけなので影響はありません。`causal_varying_*` などで繰り返しを平均するときも、影響は小さいと考えられます。直すなら、`causal_methods` で各手法を呼ぶ前に `s = rng;`、呼んだ後に `rng(s);` と、乱数の状態を保存して戻す方法があります。

**（2）MMGN と TraceNorm のランク選択では、初期値に検証用のセルが入っています。** `MMGN_probit_auto` の 94 行目と `TraceNorm_auto` の 59 行目は、検証用のセルも入った $Y$ の特異値分解から初期値を作ります。検証用のセルの値が出発点に少し入るので、検証の対数尤度がわずかに甘くなる可能性があります。`MaxNorm_auto_modified`（79 行目）と `*_FE`（`fe_start` に学習用セルだけを渡す）は、学習用セルだけから作っています。

**（3）`MMGN.m` の 9 行目は $\sigma$ を使っていません。** `normcdf(U*V')` は $\Phi(\hat M)$ で、中の推定は $\Phi(\cdot/\sigma)$ を使っています。$\sigma=1$ の今は同じですが、$\sigma\ne1$ で使うと予測確率がずれます（TraceNorm・MaxNorm は `normcdf(...,0,sigma)` で正しい）。

**（4）`spgSolver` の `optTol` は停止に使われていません。** `TraceNorm.m` の `optTol` $=10^{-3}$ は、83 行目で読み込まれ 127 行目で表示されるだけです。実際に止めているのは、`fTol`（3 回続けて相対変化 $10^{-6}$ 以下）、反復の上限 $10^4$、勾配がほぼ 0、進めない、のどれかです（§9.5）。

**（5）`trandnorm` は、分布の上側のすそで精度が落ちます。** $\Phi$ の値が 1 に近いと、倍精度では 1 に丸められます（$1-\Phi(x)<1.1\times10^{-16}$、つまり $x>8.3$ くらい）。$Y=1$ のセルで $m<-8.3$ くらいになると、区間の両端の $\Phi$ がどちらも 1 になり、$\Phi^{-1}(1)=+\infty$ が返ります。$Y=0$ の側は $\Phi$ が 0 に近い方なので、$m\approx37$ まで正しく計算できます。EB の $m$ がそこまで大きく振れることは、まず無いので、実用上は問題になりません。気になるなら、$Y=1$ のときは「$-m$ を平均とする $(-\infty,0)$ の切断正規分布」を引いて符号を反対にする、という対称性を使う直し方があります。

**（6）DiDprobit と `*_FE` のランク 0 は、$\lambda$ が違うので数字が一致しません。** `CAUSAL_CODE_GUIDE` §6 で指摘した点ですが、今回の表で実際に差（log loss 0.72 と 0.53）が見えています（§20.5 の（2））。どちらに合わせるかは、「ランク 0 ＝ DiDprobit」を厳密にしたいかどうかで決まります。

\needspace{16\baselineskip}

# 22. Q&A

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

DiDprobit は、$\Pr(Y_{it}=1)=\Phi\bigl((a_i+b_t)/\sigma\bigr)$ と、潜在的な値（正規分布の累積分布関数 $\Phi$ に入れる前の値）の尺度で $a_i+b_t$ を仮定します。確率は必ず 0 と 1 の間に入り、ちょうど 0 や 1 にはならないので、log loss が極端に大きくなりにくいです（§20.3）。平行トレンドを「確率」で仮定するか、「潜在的な値」で仮定するかの違いです（詳しくは §6）。

**Q6. なぜ Naive の正解率がいちばん高いのですか？**

1 の割合が約 0.18 と低いので、「全部 0」と予測するだけで 0.82 当たります。Naive の $\hat c=0.155<0.5$ はまさにそれです。ほかの手法は、一部のセルで 0.5 以上を予測し、そこで外れることがあるので、正解率が少し下がります。1 の割合が 0.5 から遠いデータでは、正解率よりも log loss や ECE の方が、予測の良さをよく表します。


**Q7. なぜ比較手法は 0/1 を $\pm1$ に直すのですか？**

$1-\Phi(x)=\Phi(-x)$ なので、$\pm1$ の $y$ を使うと、負の対数尤度が $-\sum\log\Phi(y\,m/\sigma)$ と 1 つの式で書け、勾配の式も短くなります（MMGN の 102 行目など）。また、0 を「観測なし」に使えるので、データと観測の印を 1 つの行列に入れられます。初期値の特異値分解でも、観測なしが 0（$+1$ と $-1$ の真ん中）になるので都合がよいです。

\needspace{16\baselineskip}

**Q8. MMGN・TraceNorm・MaxNorm は何が違うのですか？**

| | MMGN | TraceNorm | MaxNorm |
|:--|:--|:--|:--|
| $L$ の制限 | ランク $r$（$UV^\top$） | 核ノルム $\le\alpha\sqrt{pqr}$ | 行の長さの 2 乗 $\le\alpha\sqrt r$ |
| 凸な問題か | いいえ | はい | 制約は凸、$UV^\top$ での解き方は凸でない |
| 解き方 | MM ＋ GN ＋ 直線探索 | 射影勾配（`spgSolver`） | 射影勾配（歩幅 $\tau/\sqrt{\text{epoch}}$） |
| 最後の切り詰め | なし（もともとランク $r$） | ランク $r$ に | ランク $r$ に（解くときは $r+1$ 列） |
| 今回のランク・時間 | 1、1.3 秒 | 1、1.1 秒 | 3、98 秒 |

凸かどうかの詳しい話は `CONVEX_THETA_NOTE` にあります。

**Q9. `*_FE` のランク 0 は DiDprobit と同じですか？**

モデルは同じですが、リッジ $\lambda$ が違うので（0.01 と 1）、数字は一致しません（§20.5）。また、`MMGN_FE` のランク 0 は GN を相対変化 $10^{-4}$ で止めるので、`fe_probit`（$10^{-8}$）よりわずかに粗い解です。`TraceNorm_FE` と `MaxNorm_FE` のランク 0 は、`fe_probit` そのものです。

**Q10. EB はなぜランクを選ばないのですか？**

EB は、$L$ を低ランクに制限する代わりに、行の潜在ベクトルの共分散 $\Sigma$（$q\times q$）を丸ごと推定します。データに低ランクの構造があれば、それは「$\Sigma$ の大きな固有値が少数」という形で $\Sigma$ に現れるので、ランクを前もって決める必要がありません。その代わり $q\times q$ の行列を扱うので、$q$ が大きいと重くなります（今回は $q=31$ なので軽い）。

**Q11. `pred` と `Mhat` はどう違いますか？**

`pred` は予測確率で、ATT（線形の型以外）と表の指標に使います。`Mhat` は潜在指標で、シミュレーションで真の潜在指標と比べる `MSE_unobs` だけに使います（今回は真値が無いので使われない）。線形の型の `Mhat` は空、EB の `Mhat` は `norminv(pred)` です。

\needspace{16\baselineskip}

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

\needspace{10\baselineskip}

**付録 A の続き（DiD 以外の手法で出てくるもの）**

| 関数・書き方 | 意味 |
|:--|:--|
| `svd(X,'econ')` | 特異値分解（小さい方の次元までの、むだのない形） |
| `svds(R,k)` | 上位 $k$ 個の特異値と特異ベクトルだけを求める |
| `pcg(afun,b,tol,maxit,M)` | 前処理つき共役勾配法。`afun` は行列を掛けた結果を返す関数 |
| `inputParser` | 名前と値の組で渡すオプションを読む仕組み |
| `evalc('...')` | 実行して、画面への表示を文字列に取り込む（表示を消すのに使う） |
| `erfc`, `erfcx`, `erfcinv` | 相補誤差関数、それを $e^{x^2}$ 倍したもの、逆関数 |
| `normcdf(x,0,s)` | 平均 0・標準偏差 $s$ の正規分布の分布関数 $\Phi(x/s)$ |
| `normpdf`, `norminv` | 正規分布の密度と、分布関数の逆関数 |
| `mvnrnd(MU,C)` | 行 $i$ を $N(\text{MU}_{i\cdot},C)$ から引く多変量正規乱数 |
| `randsample(v,k)` | `v` から $k$ 個を重複なしで無作為に選ぶ |
| `rng(seed)` | MATLAB 全体の乱数の状態を設定する |
| `setdiff(a,b)` | `a` にあって `b` に無い要素 |
| `linspace`, `logspace` | 等間隔の数列、対数で等間隔の数列 |
| `spdiags(w,0,n,n)` | `w` を対角に置いた $n\times n$ の疎行列 |
| `quantile(x,[a b])` | 分位点 |
| `nargin`, `nargout` | 渡された入力・求められた出力の数 |
| `isfield(s,'f')` | 構造体 `s` にフィールド `f` があるか |
| `nnz(x)` | 0 でない要素の数 |
| `A\B` | $AX=B$ を解く（逆行列は作らない） |
