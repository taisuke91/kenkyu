---
title: "causal/ フォルダのコード解説"
subtitle: "二値パネルの因果推論（行列補完）：各ファイルの役割・処理の中身・依存関係"
date: "2026-12-03"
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
> - **何をするコードか。** 0/1 の結果が並んだパネル（行 = ユニット、列 = 期間）で、処置を受けたセルについて「もし処置を受けなかったら」の結果 $Y_{it}(0)$ を**行列補完で埋め**、処置群の平均処置効果（ATT）を推定します。参考 PDF『二値・順序アウトカムの因果パネル行列補完』§1〜§8 の定式化を、ほぼそのままコードにしたものです（違いは §5、順序版の §9 はまだありません）。
> - **ファイルは .m が 37 本と README です。** 内訳は、スクリプト 8、中核 5、新しい推定法 7、固定効果の部品 6、比較手法 3、データ作成 6、図と表の保存 2 です（§4.0 の一覧表）。**スクリプト 8 本はリポジトリのルート**に、残りの関数 29 本と README は `causal/` に置いています。スクリプトは自分の置き場所を基準にパスを通すので、`cd` せずにどこからでも実行できます（§3.3）。ルートの既存ファイル（`EB1.m`, `MMGN.m` など）は **1 つも書き換えず**、`addpath` で読み込んで使います。
> - **処理の流れは 1 本道です**（§2）。データを作る → `causal_methods`（全手法で $Y(0)$ を補完して ATT を計算）→ `causal_metrics`（真値と比べる）→ `causal_store`（結果の配列にためる）→ `causal_summary`（表の印字）→ `export_causal_results`（図と表のファイル。順序版の `export_sim_results` と同じ並び。§4.7）。
> - **新しく作った手法は 3 種類です**（§4.3）。（1）`MMGN_FE` / `TraceNorm_FE` / `MaxNorm_FE`：潜在指標を「低ランク $L$ ＋ 固定効果 $\alpha_i+\beta_t$ ＋ 共変量」にして、全部を同時に推定します。ランク 0 は probit の DiD になります。（2）`EB3`：EB の事前平均を共変量の回帰にしたもの。（3）`EB_ATT_draws`：EB の事後分布から ATT の 95% 信用区間を出します。
> - **外への依存**（§3）は、ルートの `EB1`, `EB2`, `MMGN`, `TraceNorm`, `MaxNorm`, `trandnorm`, `KL_bernoulli`, `hellinger_bernoulli`、`comparison_methods/` の `obj_1bit`, `spgSolver`, `projNucnorm`, `logObjectiveGeneral`, `proj`、そして Statistics and Machine Learning Toolbox（`normcdf`, `mvnrnd`, `randsample` など）です。
> - **読んでいて気づいた点**（§6）。`DiD_probit` と `*_FE` では、リッジの強さ $\lambda$ の既定値が違います（0.01 と 1）。そのため「ランク 0 = DiDprobit」は、数値としては完全には一致しません。このほか、結果を読むときに知っておくとよい点を 2 つ書きました。なお、`causal/` は昔のルートのファイルを参考に作られていたので、**今のルートのファイルの設定にそろえる修正を 3 か所に入れました**（§6.5。`TraceNorm_FE` の早期停止 `fTol` など）。さらに、**コマンドウィンドウの表示・初期値・保存する図と表を、順序版（ordered）の書き方にそろえました**（§6.6）。

このノートは `.m` ファイルを読んで書いたもので、**MATLAB は実行していません**。数値は、コードの既定値、README に書かれた値、データファイルを Python で数えた値（§4.6 の MovieLens「ユーザー×週」パネルの大きさ）だけです。

**読み方。** §1 で考え方と記号をそろえ、§2 で処理の流れ、§3 で依存関係を見ます。§4 はファイルごとの解説で、辞書のように必要なところだけ読めます。§5 は参考 PDF との対応表、§6 は気づいた点、付録 A は用語集です。

# 1. 考え方：因果推論の枠組みとコードの対応

## 1.1 欠けている反実仮想を埋める問題

参考 PDF『因果推論の枠組み入門』§2〜§3 のとおり、各セル $(i,t)$ には 2 つの結果 $Y_{it}(1)$（処置あり）と $Y_{it}(0)$（処置なし）があります。ところが観測できるのは、実際に起きた方の片方だけです。処置セル（$W_{it}=1$）では、$Y_{it}(0)$ は**必ず欠測**します。

これを行列補完の言葉で言いかえます。$Y(0)$ の行列のうち、制御セル $\mathcal O=\{(i,t):W_{it}=0\}$ は観測でき、処置セル $\mathcal T=\{(i,t):W_{it}=1\}$ は欠測しています。なので、**処置セルを NaN にした行列を補完すれば $Y(0)$ が埋まる**、というのがこのコードの出発点です。`causal_methods` の冒頭がちょうどこの処理です。

```matlab
Ycf = Yobs;
Ycf(W==1) = NaN;                    % 処置セルの Y(0) は見えないので欠測にする
treated = (W==1) & ~isnan(Yobs);    % ATT に使うセル（処置あり、かつ観測あり）
```

![パネル行列の見取り図（小さな人工データ）。(a) 真の $Y(0)$、(b) 観測 `Yobs`（赤枠の処置セルには $Y(1)$ が入っている）、(c) 手法に渡す `Ycf`。見やすいように、処置ユニットを下にまとめて並べています。](docs_build/causal_code_note/fig_panel.png){width=100%}

図 1 (c) のように、staggered adoption（段階的導入：一度処置を受けたユニットはその後ずっと処置）では、欠測は**右下の階段状のブロック**に集まります。ランダムに欠ける普通の行列補完よりも難しい「構造的欠測」です（参考 PDF §1、§6）。

## 1.2 ATT と「補完して引く」推定量

処置群の平均処置効果は $\mathrm{ATT}=\mathrm E[Y(1)-Y(0)\mid W=1]$ です。第 1 項は処置セルの観測そのものなので、難しいのは第 2 項だけです。各手法は処置セルの $\Pr(Y_{it}(0)=1)$ を予測し、次の式で ATT を推定します。

$$
\widehat{\mathrm{ATT}}=\frac{1}{\lvert\mathcal T\rvert}\sum_{(i,t)\in\mathcal T}\Bigl(Y_{it}-\hat p^{(0)}_{it}\Bigr),
\qquad \hat p^{(0)}_{it}=\widehat{\Pr}\bigl(Y_{it}(0)=1\bigr)
$$

コードでは `out.ATT = mean(ytr-fit(treated));`（`ytr = Yobs(treated)`）の 1 行です。

**真値はどれか。** 評価で使う真値 `D.ATT` は**標本 ATT** $\frac{1}{\lvert\mathcal T\rvert}\sum_{\mathcal T}\bigl(Y_{it}(1)-Y_{it}(0)\bigr)$、つまり実際に起きた 0/1 の差の平均です。`gen_causal_panel` は確率の差の平均 `D.ATT_pop` も出しますが、評価には使っていません。

**効果の大きさは誤差に影響しません。** 上の 2 つの式を引き算すると $Y(1)$ が消えます。

$$
\widehat{\mathrm{ATT}}-\mathrm{ATT}
=\frac{1}{\lvert\mathcal T\rvert}\sum_{\mathcal T}\bigl(Y_{it}(1)-\hat p^{(0)}_{it}\bigr)
-\frac{1}{\lvert\mathcal T\rvert}\sum_{\mathcal T}\bigl(Y_{it}(1)-Y_{it}(0)\bigr)
=\frac{1}{\lvert\mathcal T\rvert}\sum_{\mathcal T}\bigl(Y_{it}(0)-\hat p^{(0)}_{it}\bigr)
$$

手法は処置セルの値を見ない（NaN にしてある）ので、$\hat p^{(0)}$ は効果の大きさによりません。さらに、`gen_causal_panel` も `semisyn_assign` も、効果の大きさにかかわらず同じ回数だけ乱数を引きます。そのため乱数の種が同じなら、効果をいくら変えても誤差は**まったく同じ値**になります。半人工データのスクリプトが効果 $\delta$ ではなく交絡の強さを変えているのは、このためです。

## 1.3 潜在指標のモデル

参考 PDF §7 と同じく、制御のときの確率を、潜在指標 $M^{(0)}_{it}$ を通して書きます（$\sigma$ はノイズの大きさで、どのスクリプトでも 1 です）。

$$
\Pr\bigl(Y_{it}(0)=1\bigr)=\Phi\!\left(\frac{M^{(0)}_{it}}{\sigma}\right),\qquad
M^{(0)}_{it}=\underbrace{L_{it}}_{\text{低ランクの交互作用}}
+\underbrace{\alpha_i+\beta_t}_{\text{二元固定効果}}
+\underbrace{(\text{共変量の項})}_{X_{it}^\top\gamma\ \text{または}\ X_i^\top g_t}
$$

手法の違いは、このモデルの**どの部分を使うか**と**どう推定するか**に尽きます。DiD は $L=0$（平行トレンド）、元の MMGN などは $L$ だけ、新しい `*_FE` は全部を使います（§4.2 の表）。

## 1.4 記号とコードの対応

| 参考 PDF の記号 | コードの名前 | 意味・注意 |
|:--|:--|:----------|
| $N$ ユニット、$T$ 期間 | `p`, `q` | 行数と列数 |
| $W_{it}$ | `W` | 処置（0/1） |
| $Y_{it}$ | `Yobs` | 観測。観測なしは NaN |
| $\mathcal O$ | `~isnan(Ycf)`, `ind_omega` | 制御セルで観測あり（`ind_omega` は列優先のベクトル） |
| $\mathcal T$ | `treated` | 処置セルで観測あり |
| $Y_{it}(0)$ | `D.Y0` | 真値（人工・半人工・プラセボのときだけ） |
| $F(M^{(0)}_{it})$ | `D.P0`, `pred` | 真の確率と、手法の予測 |
| $M^{(0)}_{it}$ | `D.M0`, `Mhat` | 真の潜在指標と、その推定 |
| $L$ | `L`（$=UV^\top$） | 交互作用（`*_FE` の 5 番目の出力） |
| $\alpha_i,\beta_t,\gamma$ | `theta` | 並び方は `fe_design`（§4.4） |
| $F=\Phi(\cdot/\sigma)$ | `normcdf(x,0,sigma)` | probit |
| ATT | `D.ATT` | 標本 ATT |
| $\widehat{\mathrm{ATT}}$ | `res.(手法).ATT` | 手法ごとの推定値 |

# 2. 全体の流れ

![causal/ の処理の流れ。① スクリプトが ② でデータを作り、③ で推定・評価・記録を Monte Carlo の回数だけ繰り返し、④ で表示・保存します。矢印のラベルは、受け渡す構造体です。](docs_build/causal_code_note/fig_pipeline.png){width=88%}

どのスクリプトも同じ形をしています。`causal_varying_conf.m` の骨組みは次のとおりです（コメントはこのノートで足したものです）。

```matlab
for ic=1:length(confs)                   % 変えるパラメータの値ごと
  gopt.conf = confs(ic);
  for mc=1:nmc                           % Monte Carlo の繰り返し
    rng(mc);                             % 乱数の種 = 繰り返しの番号
    D   = gen_causal_panel(p,q,r,gopt);              % ② データ
    res = causal_methods(D.Yobs,D.W,D.X,mopt);       % ③ 推定
    met = causal_metrics(res,D);                     % ③ 評価
    R   = causal_store(R,met,ic,mc,length(confs),nmc);   % ③ 記録
  end
end
causal_summary(R,'conf',confs);                      % ④ 表（印字）
save(fullfile(outdir,'results_causal_varying_conf.mat'), ...
     'R','confs','gopt','mopt');                   % ④ 保存
export_causal_results(R,confs,'conf','causal_varying_conf', ...
     'outdir',outdir,'tableAt',1);                 % ④ 図と表のファイル
```

`outdir` は `outputs/causal_varying_conf_<日時>/` です（§3.3）。

`rng(mc)` で、パラメータの値が違っても同じ繰り返し番号には同じ乱数の種を使います（共通乱数と呼ばれる工夫で、値どうしの比較のぶれが小さくなります）。`gen_causal_panel` は $U, V, \alpha, \beta$ を割当より先に作るので、`conf` だけを変えたときは潜在指標 $M^{(0)}$ が同じになります。ただし、割当の中で引く乱数の数が処置ユニットの数によって変わるので、そのあとに引くノイズ $\varepsilon$ は変わり、$Y(0)$ そのものは同じにはなりません。

受け渡す構造体の中身は次のとおりです。

| 構造体 | 作る関数 | 中身 |
|:------|:----------|:-------------------------|
| `D` | `gen_causal_panel`（人工） | `Yobs, W, X, M0, M1, P0, P1, Y0, Y1, treated, ATT, ATT_pop, opts` |
| `D` | `semisyn_assign`（半人工） | `treated, ATT, Y0, Yobs`（真の確率 `P0` は無い） |
| `Dpl` | `causal_realdata` の中（プラセボ） | `treated, ATT = 0, Y0`（= 観測そのもの） |
| `res.(手法)` | `causal_methods` | `pred`（全セルの予測確率）、`Mhat`（潜在指標、無い手法は `[]`）、`ATT`、`ci`（EB だけ、ほかは `[NaN NaN]`）、`draws`（EB だけ）、`time`（秒、信用区間の計算は含まない）、`rank`（低ランク法だけ） |
| `met.(手法)` | `causal_metrics` | `ATT, ATT_err, KL_unobs, hellinger_unobs, logloss_unobs, accuracy_unobs, ECE_unobs, MSE_unobs, cover, len, time, rank` |
| `R.(手法).(指標)` | `causal_store` | 指標ごとに（パラメータの数 × `nmc`）の行列。未記入は NaN |

**動かし方**（README より）。スクリプトはルートに置いてあり、今いるフォルダがどこでも `cd` は要りません。

```matlab
causal_varying_conf                      % 実行（時間がかかる）
% 別のセッションで結果を見るとき
addpath('causal')                        % causal/ の関数にパスを通す（ルートにいるとき）
load outputs/causal_varying_conf_<日時>/results_causal_varying_conf.mat
causal_summary(R,'conf',confs);          % 表
causal_plot(R,'conf',confs,'RMSE');      % 図を 1 枚その場で開く（保存しない）
d = 'outputs/causal_varying_conf_<日時>';  % 図と表のファイルを作り直すとき
export_causal_results(R,confs,'conf','causal_varying_conf','outdir',d);
mopt.methods = {'DiD','MMGN_FE','EB2'};  % 手法をしぼるとき（スクリプト内で設定）
```

続けて回すときは `run_all('causal_varying_conf','causal_varying_rank')` のように、ルートの `run_all.m` も使えます。

\clearpage

# 3. 依存関係

## 3.1 causal_methods から下の呼び出し関係

![causal_methods から下の呼び出し関係（A → B は「A が B を呼ぶ」）。灰色の点線は、ルートの既存ファイルとその先です。左から、窓口・手法・下請け・部品・外部の部品の順に並べています。](docs_build/causal_code_note/fig_deps.png){width=100%}

図 3 から読み取れることをまとめます。

- **`fe_design` は、固定効果を使う 5 手法すべてから呼ばれます**（`DiD_impute`, `DiD_probit`, `MMGN_FE`, `TraceNorm_FE`, `MaxNorm_FE`）。`theta` の並び方（何番目が $\alpha_i$ か）はここで決まるので、ここを変えると、`fe_center` / `fe_center_L` も含めて全部に影響します。
- **`fe_probit` は 4 か所から呼ばれます**（`DiD_probit`、`fe_start`、`TraceNorm_FE` の $\theta$ の更新、`MaxNorm_FE` のランク 0 のあてはめ直し）。
- **`obj_1bit`**（`comparison_methods/MMGN/`）は、`*_FE` の 3 手法すべてが、検証データの対数尤度と目的関数の計算に使います。
- **`MCNNM` は外に何も依存しません**（中のサブ関数 `mcnnm_fit`, `twfe_means` だけで動きます）。
- `fe_lsq_solver` のヘッダには「MMGN_FE でも使う」とありますが、実際に呼んでいるのは `DiD_impute` と `Max_norm_FE` だけです。`MMGN_FE_probit` は $\theta$ を PCG の中で一緒に解くので、使いません。

## 3.2 causal/ の外への依存

| 依存先（置き場所） | 使う側のファイル | 用途 |
|:-----------------|:----------------|:-------------|
| `EB1.m`, `EB2.m`（ルート） | `causal_methods` | 既存の EB（$\mu=0$ / $\mu$ を推定） |
| `MMGN.m`, `TraceNorm.m`, `MaxNorm.m`（ルート、ラッパー） | `causal_methods` | 既存の低ランク法（ランク候補 1〜`max_rank`） |
| `trandnorm.m`（ルート） | `EB3`, `EB_ATT_draws` | 切断正規分布の乱数（`EB1`, `EB2` も使う） |
| `KL_bernoulli.m`, `hellinger_bernoulli.m`（ルート） | `causal_metrics` | 評価指標 |
| `obj_1bit.m`（`comparison_methods/` の `MMGN/`） | `MMGN_FE`, `MMGN_FE_probit`, `TraceNorm_FE`, `MaxNorm_FE`, `Max_norm_FE` | 1-bit の負の対数尤度 |
| `spgSolver.m`, `projNucnorm.m`, `logObjectiveGeneral.m`（`comparison_methods/` の `TraceNorm/1BMC-1.2/`） | `TraceNorm_FE` | 射影勾配法、核ノルム球への射影、負の対数尤度とその勾配 |
| `proj.m`（`comparison_methods/` の `Maxnorm/`） | `Max_norm_FE` | 因子の行ノルムを上限 $B$ に収める |
| （間接）`MMGN_probit_auto` → `MMGN_probit`（`comparison_methods/` の `MMGN/`） | `MMGN.m` 経由 | 元の MMGN（`build_sparse` の MEX も使う） |
| （間接）`TraceNorm_auto`（`comparison_methods/` の `TraceNorm/`） | `TraceNorm.m` 経由 | 元の TraceNorm |
| （間接）`MaxNorm_auto_modified` → `Max_norm_modified`（`comparison_methods/` の `Maxnorm/`） | `MaxNorm.m` 経由 | 元の MaxNorm |
| データ `movielens100K`（ルート） | `causal_semisynthetic_movielens`, `causal_realdata` | MovieLens 100K の評価データ |
| データ `jester-data-1.xls`（ルート） | `causal_semisynthetic_jester` | Jester の評価データ |
| データ `panel.csv`（`causal/` に自分で置く） | `causal_realdata` | 実データ（任意） |

MATLAB の関数で、本体以外に必要なものは次のとおりです。

- **Statistics and Machine Learning Toolbox**：`normcdf`, `normpdf`, `norminv`, `mvnrnd`, `randsample`（`quantile` も、MATLAB のバージョンによってはこのツールボックスの関数です）。
- **MATLAB 本体**：`pcg`（共役勾配法）, `erfcx`, `chol`（疎行列のコレスキー分解）, `sparse`, `svd`, `accumarray`, `evalc`, `readmatrix`（R2019a 以降）, `dlmread`。

## 3.3 パスと置き場所

- **スクリプトはルートに置き、`cd` せずに実行します。** 8 本とも冒頭で `here = fileparts(mfilename('fullpath'))`（スクリプトのある場所 = ルート）を求め、`comparison_methods/`（`genpath` で下のフォルダも）、ルート、`causal/` を検索パスに足します。そのため、今いるフォルダがルートでも `causal/` でも、ほかの場所でも同じように動きます。`movie_ordered.m` などと同じ書き方です。選択した行だけを実行したとき（`mfilename` が空になる）は、`here` に今いるフォルダを使うので、そのときだけはルートにいる必要があります。
- データも `here` を基準に読みます（`movielens100K`, `jester-data-1.xls` はルート、`panel.csv` は `causal/`）。結果は `outputs/<スクリプト名>_<日時>/results_<スクリプト名>.mat` に保存するので、前の結果を上書きしません。同じフォルダに、図（`fig_*.png / .pdf / .fig`）と表（`table_*.csv / .tex`）、`summary.txt` も保存します（§4.7）。`causal_realdata` は、実際の処置の ATT をそのフォルダに、プラセボ検査を `placebo/` に分けて保存します。
- 関数ファイル（`causal_methods.m` など）は自分では `addpath` しません。別のセッションで `causal_summary` や `causal_plot` だけを使うときは、`addpath('causal')` などでパスを通してから呼びます。
- `causal/` の関数名は、ルートや `comparison_methods/` の関数名と重なりません（`MaxNorm_FE` と `Max_norm_FE` は別のファイルです）。

# 4. ファイル別の解説

## 4.0 一覧

| ファイル | 一言で | 呼ばれる元 |
|:-----------------|:--------------------|:-------------|
| **スクリプト（ルート）** | | |
| `causal_demo` | 人工データ、1 設定 | （実行する） |
| `causal_varying_conf` | 交絡の強さを変える | （実行する） |
| `causal_varying_rank` | 交互作用のランクを変える | （実行する） |
| `causal_varying_p` | ユニット数を変える | （実行する） |
| `causal_varying_covariate` | 共変量の効果の強さを変える | （実行する） |
| `causal_semisynthetic_movielens` | MovieLens の半人工データ | （実行する） |
| `causal_semisynthetic_jester` | Jester の半人工データ | （実行する） |
| `causal_realdata` | 実データ ＋ プラセボ検証 | （実行する） |
| **中核** | | |
| `causal_methods` | 全手法の窓口。$Y(0)$ を補完して ATT を出す | スクリプト 8 本 |
| `causal_metrics` | 真値と比べて指標を計算する | スクリプト 8 本 |
| `causal_store` | 1 回分の指標を `R` に書き込む | スクリプト 8 本 |
| `causal_summary` | `R` から表を印字する | スクリプト 8 本 |
| `causal_plot` | `R` から図を描く | （手で呼ぶ） |
| **新しい推定法** | | |
| `MMGN_FE` | MMGN ＋ 固定効果 ＋ 共変量（ランク選択つき） | `causal_methods` |
| `MMGN_FE_probit` | 上のランク固定版（MM ＋ Gauss–Newton） | `MMGN_FE` |
| `TraceNorm_FE` | TraceNorm ＋ 固定効果 ＋ 共変量 | `causal_methods` |
| `MaxNorm_FE` | MaxNorm ＋ 固定効果 ＋ 共変量（ランク選択つき） | `causal_methods` |
| `Max_norm_FE` | 上のランク固定版（射影勾配） | `MaxNorm_FE` |
| `EB3` | 事前平均を共変量の回帰にした EB | `causal_methods` |
| `EB_ATT_draws` | EB の ATT の事後サンプル（信用区間用） | `causal_methods` |
| **固定効果の部品** | | |
| `fe_design` | 固定効果と共変量の計画行列 $A$ を作る | `DiD_impute`, `DiD_probit`, `*_FE` の 3 本 |
| `fe_probit` | オフセットつきの probit 回帰（リッジつき） | `DiD_probit`, `fe_start`, `TraceNorm_FE`, `MaxNorm_FE` |
| `fe_lsq_solver` | $(A^\top A+cI)^{-1}b$ を速く解く関数を返す | `DiD_impute`, `Max_norm_FE` |
| `fe_start` | `*_FE` の初期値（固定効果だけのあてはめと、潜在スコアの残差） | `*_FE` の 3 本 |
| `fe_center` | 因子 $U,V$ の行平均・列平均を固定効果へ移す | `MMGN_FE_probit` |
| `fe_center_L` | 行列 $L$ の行平均・列平均を固定効果へ移す | `TraceNorm_FE`, `MaxNorm_FE` |
| **比較手法** | | |
| `DiD_impute` | 線形の二元固定効果で補完（DiD） | `causal_methods` |
| `DiD_probit` | probit の二元固定効果で補完 | `causal_methods` |
| `MCNNM` | Athey ら（2021）の核ノルム最小化 | `causal_methods` |
| **データ作成** | | |
| `gen_causal_panel` | 人工パネルを作る | `causal_demo`, `causal_varying_*` |
| `assign_staggered` | 交絡つきの段階的な処置割当 | `gen_causal_panel`, `semisyn_assign`, `placebo_assign` |
| `semisyn_assign` | 実データを $Y(0)$ として処置と効果を入れる | 半人工の 2 本 |
| `placebo_assign` | 処置直前の期間を偽の処置にする | `causal_realdata` |
| `panel_from_long` | 縦長の表（unit, time, y, w, x…）を行列に | `causal_realdata` |
| `movielens_activity_panel` | MovieLens の「ユーザー×週」パネルを作る | `causal_realdata` |
| **図と表の保存** | | |
| `export_causal_results` | `R` から図と表を作って保存する（`export_sim_results` と同じ並び） | スクリプト 8 本 |
| `export_causal_att` | 実データの ATT と信用区間の表と図を保存する | `causal_realdata` |

## 4.1 スクリプト（8 本）

8 本ともリポジトリのルートに置いています（§3.3）。どれも §2 の形（パラメータ × Monte Carlo の 2 重ループ → 表 → 保存）です。違いは、データの作り方と、何を変えるかだけです。

| スクリプト | データ | 変えるもの | ほかの設定 |
|:----------------|:--------|:------------|:------------|
| `causal_demo` | 人工 | なし（1 設定） | $p=1000,\ q=100,\ r=5$、`conf` = 1、`nmc` = 100 |
| `causal_varying_conf` | 人工 | 交絡の強さ `conf` = 0, 0.5, …, 2 | 同上 |
| `causal_varying_rank` | 人工 | 交互作用のランク $r$ = 1, 3, …, 15 | `conf` = 1 |
| `causal_varying_p` | 人工 | ユニット数 $p$ = 200, 400, …, 1000 | `conf` = 1 |
| `causal_varying_covariate` | 人工 | 共変量の効果 `gx` = 0, 0.5, …, 2 | $d=2$、`xtype` = `'time'`、`conf_on` = `'covariate'` |
| `causal_semisynthetic_movielens` | MovieLens（評価 4 以上を 1） | `conf` = 0, 1, 2 | `nmc` = 10、$\delta=0.1$、`conf_on` = `'factor'` |
| `causal_semisynthetic_jester` | Jester（評価 0 以上を 1） | `conf` = 0, 1, 2 | 同上。`nrow` で行数を減らせる |
| `causal_realdata` | `panel.csv`、無ければ MovieLens の「ユーザー×週」 | なし | `k_placebo` = 5 |

**人工データの共通設定**（`gopt`）：交互作用の大きさ `s` = 1、ユニット効果 `a` = 1、時間効果 `b` = 1、$\sigma=1$、潜在指標での効果 $\tau=0.5$、交絡の対象 `conf_on` = `'factor'`、処置ユニットの割合 0.3、処置の始まり $T_0=\lfloor q/2\rfloor$ 以降、`'staggered'`。

**手法の共通設定**（`mopt`）：`max_rank` = 10、EB のモンテカルロ数 `nmc_EB` = 100、EM の回数 `iter_EB` = 20、信用区間のサンプル数 `ndraw` = 200、`burnin` = 50。

各スクリプトの補足です。

- **`causal_varying_rank`**：DiD は「ランク 2 の加法構造 $\alpha_i+\beta_t$」しか使えないので、交互作用のランクが上がるほど、低ランク法との差が出るかを見ます。
- **`causal_varying_p`**：EB は行を独立な標本とみなして $q\times q$ の $\Sigma$ を推定するので、$p$ が大きいほど有利になるはずです。
- **`causal_varying_covariate`**：DiD と DiDX、DiDprobit と DiDprobitX、EB2 と EB3、MMGN と MMGN_FE を比べ、共変量で条件づけた効果を見ます。`'time'` 型の共変量は $X_{itj}=c_{ij}s_t+0.5e_{itj}$ で、処置されやすいユニットほど傾き $c_{i1}$ が大きくなります。
- **`causal_semisynthetic_movielens`**：`movielens.m` と同じ前処理です。行 = 映画（評価 5 件以上の 1349 本）、列 = ユーザー（943 人）。**列は時間ではありません**。列の順序は、欠測の形を決めるためだけに使っています。
- **`causal_semisynthetic_jester`**：`jester.m` と同じ前処理です。行 = ユーザー、列 = ジョーク（100 本）、値 99（未評価）は NaN です。
- **`causal_realdata`**：（1）処置があれば、全手法で実際の ATT と EB の信用区間を出します。（2）**プラセボ検証**：処置後のセルを NaN にした行列 `Ycontrol` を作り、各処置ユニットの処置直前 5 期間を偽の処置にして、同じ推定をします。真の効果は 0 なので、プラセボ ATT（`ATT_err`）が 0 に近いほど、また `logloss`・`accuracy`・`ECE` が良いほど、$Y(0)$ の予測が当たっていることになります。

## 4.2 中核（5 本）

### `causal_methods`

**何の関数か。** すべての手法の窓口です。処置セルを NaN にした行列を各手法に渡し、予測確率と ATT を集めます。

**呼び方。** `res = causal_methods(Yobs,W,X,opts)`。`X` は `[]`（なし）、$p\times d$（ユニットの属性）、$p\times q\times d$（時点で変わる共変量）のどれかです。

| `opts` の項目 | 既定値 | 意味 |
|:--|:--|:--------|
| `sigma` | 1 | probit のノイズの大きさ |
| `max_rank` | 10 | 低ランク法のランク候補の上限 |
| `nmc_EB`, `iter_EB` | 100, 20 | EB のモンテカルロ数と EM の回数 |
| `ndraw`, `burnin`, `level` | 200, 50, 0.95 | EB の信用区間（サンプル数、捨てる回数、水準） |
| `quiet` | `false` | `false` なら各手法の途中経過を表示する（順序版のスクリプトと同じ。手法ごとに `--- 名前 ---` の行を出す）。`true` で消す（`evalc` で包む） |
| `methods` | 全 15 手法 | 使う手法の名前のセル配列 |

**手順。**

1. 既定値を入れます。`X` が空なら、共変量を使う `DiDX`, `DiDprobitX`, `EB3` を自動で外します。
2. 共変量を標準化します（内部関数 `standardize`）。$p\times d$ は列ごとにユニット方向で、$p\times q\times d$ は共変量ごとに全セルで、平均 0・標準偏差 1 にします。
3. `Ycf`（処置セル = NaN）、`ind_omega`（観測の印）、`treated`（ATT に使うセル）を作ります。
4. 手法ごとに `switch` で関数を呼び、`pred`, `fit`, `Mhat`, `rank` を受け取ります（下の表）。
5. `ATT = mean(ytr - fit(treated))` を計算します。
6. EB の手法（事前平均 `MU` があるもの）だけ、`EB_ATT_draws` で事後サンプルを作り、2.5% 点と 97.5% 点を信用区間にします。この時間は `time` に含めません。

| 手法 | 呼ぶ関数 | ATT に使う `fit` | `Mhat` | ランク |
|:--|:--|:------|:----|:--|
| `Naive` | なし | 制御セル全体の平均（定数） | なし | – |
| `DiD`, `DiDX` | `DiD_impute` | **クリップ前**の線形予測 | なし | – |
| `DiDprobit`, `DiDprobitX` | `DiD_probit` | `pred` | 潜在指標 | – |
| `MCNNM` | `MCNNM` | **クリップ前**の線形予測 | なし | – |
| `MMGN`, `TraceNorm`, `MaxNorm` | ルートのラッパー | `pred` | $UV^\top$ | 1〜10 |
| `MMGN_FE`, `TraceNorm_FE`, `MaxNorm_FE` | §4.3 | `pred` | $L+A\theta$ | 0〜10 |
| `EB1`, `EB2`, `EB3` | ルートの `EB1`, `EB2`、§4.3 の `EB3` | `pred` | `norminv(pred)` | – |

**`fit` と `pred` の違い。** 線形の手法（`DiD`, `DiDX`, `MCNNM`）の予測は、[0, 1] をはみ出すことがあります。ATT にはクリップ前の `fit` を使うので、教科書どおりの補完型 DiD 推定量になります。一方、評価指標（`causal_metrics`）は [0, 1] にクリップした `pred` で計算します。ほかの手法では `fit = pred` です。

### `causal_metrics`

**何の関数か。** `res` を真値 `D` と比べ、手法ごとに指標を計算します。`met = causal_metrics(res,D,nbin)`（`nbin` = 10）。

**Oracle（神様の推定量）。** `D` に真の確率 `P0` があるとき（人工データ）、`pred = P0` とした `Oracle` を自動で足します。Oracle の誤差 $\frac1{\lvert\mathcal T\rvert}\sum_{\mathcal T}(Y_{it}(0)-P_{0,it})$ は、真のモデルを知っていても避けられない、標本 ATT のばらつきです。

**指標の式。** 平均はすべて処置セル $\mathcal T$ でとります。予測 $\hat p$ は $[10^{-12},\,1-10^{-12}]$ にクリップします（KL と log loss が無限大にならないように）。

| 指標 | 式 | 何と比べるか |
|:--|:--------|:----|
| `ATT_err` | $\widehat{\mathrm{ATT}}-\mathrm{ATT}$ | 標本 ATT |
| `KL_unobs` | $P_0\log\frac{P_0}{\hat p}+(1-P_0)\log\frac{1-P_0}{1-\hat p}$ の平均 | 真の確率 $P_0$ |
| `hellinger_unobs` | $(\sqrt{P_0}-\sqrt{\hat p})^2+(\sqrt{1-P_0}-\sqrt{1-\hat p})^2$ の平均 | 真の確率 $P_0$ |
| `logloss_unobs` | $-y\log\hat p-(1-y)\log(1-\hat p)$ の平均 | 真の $Y(0)=y$ |
| `accuracy_unobs` | $\mathbf 1\{\hat p\ge 0.5\}=y$ の割合 | 真の $Y(0)$ |
| `ECE_unobs` | $\frac1n\sum_{b=1}^{10}\bigl\lvert\sum_{k\in b}(\hat p_k-y_k)\bigr\rvert$（幅 0.1 のビン） | 真の $Y(0)$ |
| `MSE_unobs` | $\lVert\hat M-M_0\rVert^2/\lVert M_0\rVert^2$（有限の値だけ） | 真の潜在指標 $M_0$ |
| `cover`, `len` | $\mathbf 1\{\text{ATT}\in\text{区間}\}$、区間の長さ | EB だけ |

データの種類によって、計算できる指標が違います。人工データは全部、半人工データとプラセボ検証は $P_0$ と $M_0$ が無いので、`ATT_err`, `logloss`, `accuracy`, `ECE`（と EB の `cover`）だけです。

### `causal_store` / `causal_summary` / `causal_plot`

- **`causal_store(R,met,ip,mc,npar,nmc)`**：`R.(手法).(指標)(ip,mc)` に値を入れます。初めて出てきた手法には、NaN で埋めた（`npar` × `nmc`）の行列を用意します。
- **`causal_summary(R,parname,parvals)`**：パラメータの値ごとに、`bias` = `ATT_err` の平均、`RMSE` = $\sqrt{\text{平均}(\texttt{ATT\_err}^2)}$、KL、Hellinger、log loss、正答率、ECE、被覆率、区間の長さ、時間を表にして印字します。NaN を除いた平均です。戻り値 `T` は（パラメータ数 × 手法数 × 10）の配列です。`MSE_unobs` と `rank` は表に出ません（`R` には残っています）。
- **`causal_plot(R,parname,parvals,metric,names)`**：横軸をパラメータにして、手法ごとに折れ線を描きます。`metric` は `'RMSE'`, `'bias'`, または `R` の指標名（`'KL_unobs'`, `'cover'` など）です。どのスクリプトからも呼ばれないので、結果を `load` したあとに手で呼びます。図をその場で 1 枚開くだけで、保存はしません（ファイルに残すのは `export_causal_results` の役目です。§4.7）。

## 4.3 新しい推定法

### 4.3.1 `*_FE` の 3 手法に共通の骨組み

3 手法とも、次の問題を解きます（参考 PDF §7.1 に、弱いリッジを足したもの）。

$$
\min_{L,\ \theta}\ \ \ell_\Omega(L+A\theta)+\frac{\lambda}{2}\lVert\theta\rVert^2
\quad\text{s.t.}\quad L\in\mathcal C,
\qquad
\ell_\Omega(M)=-\sum_{(i,t)\in\Omega}\Bigl[Y_{it}\log\Phi\bigl(\tfrac{M_{it}}{\sigma}\bigr)+(1-Y_{it})\log\Bigl(1-\Phi\bigl(\tfrac{M_{it}}{\sigma}\bigr)\Bigr)\Bigr]
$$

ここで $A\theta$ は固定効果と共変量の部分（§4.4 の `fe_design`）、$\lambda$ は既定で 1 です。手順は 3 手法で共通です。

1. 0/1 を $\pm1$ に、NaN を 0 に直します（元の MMGN などと同じ符号化）。全セルの計画行列 $A$ を `fe_design` で作ります。
2. 観測の 80% を学習用、20% を検証用に分けます（`rng(2022)` と `randsample`。元の `*_auto` と同じ分け方です）。
3. **初期値**：`fe_start` で、ランクなし（固定効果だけ）の probit をあてはめた $\theta_0$ と、潜在スコアの残差の行列を作ります。その上位の特異ベクトル（`svds`）から $L$ の初期値を作ります（順序版の `MMGN_ordered_auto` と同じ考え方。§4.4）。
4. ランク $r=0,1,\dots,\texttt{max\_rank}$ のそれぞれで学習用データにあてはめ、検証用データの対数尤度が最大の $r$ を選びます。
5. 選んだ $r$ で、観測全部を使ってあてはめ直します（選んだときの解から始めます）。
6. 出力は `pred` $=\Phi(\hat M/\sigma)$、`Mhat` $=L+A\theta$、`rnk`、`theta`、`L` です。

**ランク 0 は DiD-probit です。** $L=0$ なら指標は $\alpha_i+\beta_t+(\text{共変量})$ だけなので、probit の二元固定効果モデル（`DiD_probit`）と同じ形になります。ランクの候補を 0 から始めることで、DiD を特別な場合として含み、データが「交互作用は要らない」と言えば DiD を選べます（ただし $\lambda$ の既定値の違いについては §6（1））。

| | `MMGN_FE` | `TraceNorm_FE` | `MaxNorm_FE` |
|:--|:-----|:-----|:-----|
| $L$ の制約 $\mathcal C$ | $L=UV^\top$（$r$ 列） | $\lVert L\rVert_*\le\alpha\sqrt{pqr}$（凸） | $L=UV^\top$、行ノルム $\lVert U_i\rVert^2,\lVert V_t\rVert^2\le\alpha\sqrt r$ |
| 解き方 | MM ＋ Gauss–Newton を $(\Delta U,\Delta V,\Delta\theta)$ で同時に | ブロック座標降下（$L$ と $\theta$ を交互に） | $U,V$ の射影勾配と $\theta$ の MM を同時に |
| 下請け | `MMGN_FE_probit` | 内部関数 `tracenorm_fe_fit` | `Max_norm_FE` |
| 二重中心化 | `fe_center`（毎反復） | `fe_center_L`（$L$ を更新するたび） | `fe_center_L`（最後に 1 回） |
| ランク $r$ への切り詰め | 不要（もともと $r$ 列） | 最後に SVD で $r$ に | $r+1$ 列で解いて、最後に $r$ に |
| 主な既定値 | 反復 100、`tol` 1e-4 | 外側 5 回、SPG 1e4 回（`fTol` 1e-6） | 反復 1000、ステップ $\tau$ を 20 候補から |

### 4.3.2 `MMGN_FE` と `MMGN_FE_probit`

**何の関数か。** 元の `MMGN_probit` に固定効果と共変量を足したものです。`MMGN_FE` がランク選択の外枠、`MMGN_FE_probit` がランクを決めたときの本体です。

**1 回の反復**（参考 PDF §4(c) と同じ考え方です）。

1. **MM（上から押さえる）**：probit の負の対数尤度の 2 階微分は $\mathcal L=1/\sigma^2$ 以下なので、今の点のまわりで 2 次式で上から押さえられます。それを最小にする「作業応答」が
   $$
   x=\frac{1}{\mathcal L}\cdot\frac{y\,\phi_\sigma(m)}{\Phi_\sigma(y\,m)}=-\frac{1}{\mathcal L}\nabla\ell\qquad(\text{観測セルのみ、}y=\pm1)
   $$
   です。
2. **Gauss–Newton（線形化）**：$(U+\Delta U)(V+\Delta V)^\top\approx UV^\top+\Delta U V^\top+U\Delta V^\top$ と線形化し、次の最小二乗問題を解きます（$c=\lambda/\mathcal L$）。
   $$
   \min_{\Delta U,\Delta V,\Delta\theta}\ \tfrac12\bigl\lVert x-(\Delta U V^\top+U\Delta V^\top+A\Delta\theta)\bigr\rVert_{F(\Omega)}^2+\tfrac{c}{2}\lVert\theta+\Delta\theta\rVert^2
   $$
   $\theta$ は指標に線形に入るので、元の MMGN の最小二乗に**列を足すだけ**で済みます。これを PCG（前処理つき共役勾配法、許容誤差 1e-2、最大 50 回、対角の前処理）で解きます。内部関数 `gn_operator` が、係数行列とベクトルの積 $(J^\top J+cI_\theta)v$ を計算します。
3. **バックトラック**：ステップ幅 1 から始め、Armijo 条件（$\beta=0.5$）を満たすまで 0.9 倍します（最大 100 回）。それでも目的関数が下がらなければ止めます。
4. **二重中心化**：`fe_center` で $UV^\top$ の行平均・列平均を $\theta$ に移します（$M$ は変わりません）。
5. 目的関数の相対変化が `tol` 未満なら止めます。

### 4.3.3 `TraceNorm_FE`

**何の関数か。** Davenport ら（2014）の TraceNorm（核ノルム制約）に、固定効果と共変量を足したものです。問題全体が $(L,\theta)$ について凸なので、2 つのブロックを交互に最適化します（内部関数 `tracenorm_fe_fit`）。

1. **$L$ の更新**：$A\theta$ をオフセット（固定の足し算）にして、$\ell(L+A\theta)$ を核ノルム球 $\lVert L\rVert_*\le\alpha\sqrt{pqr}$（$\alpha=5$）の上で最小にします。元の `TraceNorm_auto` と同じ `spgSolver` と `projNucnorm` を使い、目的関数だけ `logObjectiveGeneral(x+off, …)` とずらします。そのあと `fe_center_L` で二重中心化します。
2. **$\theta$ の更新**：$L$ をオフセットにして、`fe_probit`（リッジつき probit 回帰）で $\theta$ を推定します。
3. これを最大 5 回（`outer`）繰り返し、負の対数尤度の相対変化が 1e-4 未満なら止めます。
4. あてはめのあと、`TraceNorm_auto` と同じく、SVD で $L$ をランク $r$ に切り詰めます。

**補足。** 凸問題なので、交互の最適化を続ければ全体の最適解に近づきます。ただし外側は最大 5 回なので、実際には近似解で止まることもあります。また、二重中心化した行列は、ランクを切り詰めても二重中心化されたままです（特異ベクトルが定数ベクトル $\mathbf 1$ と直交するため）。

### 4.3.4 `MaxNorm_FE` と `Max_norm_FE`

**何の関数か。** max ノルム制約の 1-bit 補完（元の `Max_norm_modified`）に、固定効果と共変量を足したものです。`MaxNorm_FE` がランク選択の外枠、`Max_norm_FE` が本体です。

**本体（`Max_norm_FE`）の手順。** ステップの大きさ $\tau$ の 20 候補（既定は 0.05〜5 の等間隔）それぞれについて、次を最大 1000 回繰り返します（$s$ は観測数、$k$ は反復の番号）。

$$
U\leftarrow \mathrm{proj}_B\Bigl(U-\tfrac{\tau}{\sqrt k}\,G V\Bigr),\quad
V\leftarrow \mathrm{proj}_B\Bigl(V-\tfrac{\tau}{\sqrt k}\,G^\top U\Bigr),\quad
\theta\leftarrow\theta-\tfrac{1}{\mathcal L}\Bigl(A_\Omega^\top A_\Omega+\tfrac{\lambda}{\mathcal L}I\Bigr)^{-1}\bigl(A_\Omega^\top\nabla\ell+\lambda\theta\bigr)
$$

ここで $G=\nabla\ell/s$、$\mathrm{proj}_B$ は行ノルムの 2 乗が $B=\alpha\sqrt r$ を超える行を縮める射影（`proj.m`）です。$\theta$ の式は、2 次式で上から押さえる MM ステップです（逆行列の部分は `fe_lsq_solver` で 1 回だけ分解して使い回します）。値が有限でなくなるか、10 回を超えてから相対変化が `tol` 未満になったら止め、最後の目的関数がいちばん小さい $\tau$ を採用します。

- 行ノルムの制約から $\lvert L_{it}\rvert\le\lVert U_i\rVert\,\lVert V_t\rVert\le B=\alpha\sqrt r$ が自動的に成り立ちます。
- `MaxNorm_auto_modified` と同じく、因子は $r+1$ 列で解き、最後に SVD でランク $r$ に切り詰めてから二重中心化します。ランク 0 は $L=0$ で、選ぶときは $\theta_0$ のまま、あてはめ直しでは `fe_probit` を使います。
- $U,V$ と $\theta$ は**同じ勾配から同時に**更新します。$\theta$ だけを動かすなら MM なので目的関数は下がりますが、同時に動かすと毎回下がる保証はありません。最後の目的関数で $\tau$ を選ぶことで補っています。
- 計算量は、$\tau$ の 20 候補 × 最大 1000 回 × ランク 10 通り（＋あてはめ直し）です。README にも、MaxNorm 系が時間を支配すると書かれています。

### 4.3.5 `EB3`

**何の関数か。** EB2（行ベクトル $m_i\sim N_q(\mu,\Sigma)$）の事前平均を、共変量の回帰にしたものです（参考 PDF §7.2 の Efron–Morris 型）。`[B,SIGMA,pred_EB,cnt,MU] = EB3(Y,X,nmc,max_iter)`。

| 共変量の形 | 事前分布 | 係数 |
|:--|:------|:------|
| $p\times d$（ユニットの属性） | $m_i\sim N_q(B^\top\tilde x_i,\Sigma)$、$\tilde x_i=(1,x_i^\top)^\top$ | $B$：$(d+1)\times q$（期間ごとの係数） |
| $p\times q\times d$（時点で変わる） | $m_i\sim N_q(\mu+X_i\gamma,\Sigma)$、$X_i$ は $q\times d$ | $B=(\mu;\gamma)$ |
| なし | EB2 と同じ（$B=\mu^\top$） | |

**E ステップ**（EB2 と同じ Gibbs サンプラー）：観測が 1 のセルは $Z$ を $(0,\infty)$、0 のセルは $(-\infty,0)$ の切断正規分布から引き（`trandnorm`）、欠測セルは $M+$ 正規乱数とします。次に $m_i\mid z_i\sim N\bigl(C(\Sigma^{-1}\mu_i+z_i),\,C\bigr)$、$C=(\Sigma^{-1}+I)^{-1}$ を引きます。これを `nmc` 回繰り返し、$\mathrm E[M]$（`momM`）、$\mathrm E[M^\top M]/p$（`mom2`）、予測 $\mathrm E[\Phi(M)]$（`pred_EB`）を平均で近似します。連鎖は EM の前に 1 回だけ $Z=0$, $M=$ `MU`（最初は 0）と置き、EM の回をまたいで続けます（今の `EB2.m` や `EB2_ordered.m` と同じ）。

**M ステップ**：

- **$p\times d$ のとき**：$B=(\tilde X^\top\tilde X)^{-1}\tilde X^\top\mathrm E[M]$（列ごとの最小二乗）です。どの列も説明変数 $\tilde X$ が同じなので、$\Sigma$ で重みをつけた一般化最小二乗（GLS）が普通の最小二乗（OLS）と一致し、$\Sigma$ を使わずに更新できます。
- **$p\times q\times d$ のとき**：今の $\Sigma$ を使った GLS の正規方程式を解きます（$Q=\Sigma^{-1}$）。$\Sigma$ はそのあとで更新します（ECM：パラメータを 1 つずつ条件つきで最大化する EM）。
  $$
  \begin{pmatrix} pQ & Q\sum_i X_i\\ \sum_i X_i^\top Q & \sum_i X_i^\top Q X_i\end{pmatrix}
  \begin{pmatrix}\mu\\ \gamma\end{pmatrix}
  =\begin{pmatrix} Q\sum_i \mathrm E[m_i]\\ \sum_i X_i^\top Q\,\mathrm E[m_i]\end{pmatrix}
  $$
- **共分散**：$\Sigma=\frac1p\sum_i\mathrm E\bigl[(m_i-\mu_i)(m_i-\mu_i)^\top\bigr]$ を `mom2` と `MU` から計算します。

止める条件の `EPS_B`, `EPS_SIGMA` は既定で 0 なので、実際には毎回 `max_iter`（= `iter_EB` = 20）回まわります。出力の `MU`（$p\times q$ の事前平均）は `EB_ATT_draws` に渡します。

### 4.3.6 `EB_ATT_draws`

**何の関数か。** EB の手法について、ATT の事後サンプルを作り、信用区間を出します。

1. EB が推定したハイパーパラメータ（`MU`, `SIGMA`）を固定して、同じ Gibbs サンプラーを事前平均 $M=$ `MU` から始めます（`EB2.m` の `M = ones(p,1)*mu'` と同じ。EB1 では 0）。
2. 最初の 50 回（`burnin`）を捨て、続く 200 回（`ndraw`）の各回 $k$ で、処置セルの $Y(0)$ を事後予測から引きます：$Y^{(k)}_{it}(0)=\mathbf 1\{m^{(k)}_{it}+e_{it}>0\}$。
3. $\mathrm{ATT}^{(k)}=\frac1{\lvert\mathcal T\rvert}\sum_{\mathcal T}\bigl(Y_{it}-Y^{(k)}_{it}(0)\bigr)$ を記録します。`causal_methods` は、その 2.5% 点と 97.5% 点を 95% 信用区間にします。

$Y(0)$ そのもの（0/1）を引くので、これは**標本 ATT** の区間で、真値 `D.ATT` と同じものを対象にしています。ほかに `ATTp_draws`（$\Phi(m)$ を使った版）と `pred0` も返しますが、`causal_methods` は使っていません。点推定の手法には事後分布が無いので、区間は EB だけです。

## 4.4 固定効果の部品

### `fe_design`

**何の関数か。** 潜在指標の「固定効果 ＋ 共変量」の部分 $A\theta$ を作る、疎な計画行列 $A$ を返します。`A = fe_design(ii,tt,p,q,X)`。

列の並び（＝ `theta` の並び）は次のとおりです。

| 列 | 個数 | 中身 |
|:--|:--|:--------|
| ユニットのダミー | $p$ | $\alpha_1,\dots,\alpha_p$ |
| 時間のダミー | $q-1$ | $\beta_2,\dots,\beta_q$（$\beta_1=0$） |
| 共変量（$p\times q\times d$） | $d$ | 共通の係数 $\gamma_j$：$\sum_j X_{itj}\gamma_j$ |
| 共変量（$p\times d$） | $d(q-1)$ | 期間ごとの係数 $g_t$：$X_i^\top g_t$（$t\ge2$、$g_1=0$） |

**なぜ $\beta_1=0$ か。** $\alpha_i+\beta_t=(\alpha_i+c)+(\beta_t-c)$ なので、定数 $c$ の分だけ決まりません。1 つ固定して決まるようにします。同じ理由で、時間で変わらない $X_i$ に一定の係数をかけた $X_i^\top\gamma$ は $\alpha_i$ と区別できないので、$p\times d$ 型は係数を期間ごとに変え、最初の期間を 0 にしています。

\needspace{16\baselineskip}

**小さな例**（$p=2,\ q=3$、共変量なし。列は $\alpha_1,\alpha_2,\beta_2,\beta_3$）。セルは列優先の順（`ndgrid` と `(:)`）に並びます。

| セル $(i,t)$ | $\alpha_1$ | $\alpha_2$ | $\beta_2$ | $\beta_3$ |
|:--|:-:|:-:|:-:|:-:|
| (1,1) | 1 | 0 | 0 | 0 |
| (2,1) | 0 | 1 | 0 | 0 |
| (1,2) | 1 | 0 | 1 | 0 |
| (2,2) | 0 | 1 | 1 | 0 |
| (1,3) | 1 | 0 | 0 | 1 |
| (2,3) | 0 | 1 | 0 | 1 |

$p=1000,\ q=100,\ d=2$ なら、列の数は $p\times q\times d$ 型で $1000+99+2=1101$、$p\times d$ 型で $1000+99+198=1297$ です。

### `fe_probit`

**何の関数か。** オフセットつきの probit 回帰 $\Pr(y_k=1)=\Phi\bigl((\text{offset}_k+A_k\theta)/\sigma\bigr)$ を、リッジ $\frac\lambda2\lVert\theta\rVert^2$ つきの最尤法で解きます。`theta = fe_probit(y,Aobs,offset,sigma,lambda,theta0)`。

- **Fisher scoring**（ニュートン法のヘッセ行列を期待値に置きかえたもの）で、勾配 $g=A^\top s/\sigma-\lambda\theta$、行列 $H=A^\top\mathrm{diag}(w)A/\sigma^2+\lambda I$ を使って $\theta\leftarrow\theta+tH^{-1}g$ と更新します。$s=yR_1-(1-y)R_0$、$w=R_1R_0$、$R_1=\phi(\eta)/\Phi(\eta)$、$R_0=\phi(\eta)/(1-\Phi(\eta))$ です。
- $R_1, R_0$ と $\log\Phi$ は `erfcx`（スケールした相補誤差関数）で計算し、分布のすそで 0/0 にならないようにしています。
- ステップ $t$ は 1 から半分ずつにし、良くならなければ止めます。相対変化が 1e-8 未満でも止めます（最大 100 回）。
- **リッジの理由。** あるユニットの観測が全部 1（または全部 0）だと、罰則なしでは $\alpha_i\to\pm\infty$ に発散します（「分離」）。既定値は 0.01 ですが、`*_FE` からは `opts.lambda`（既定 1）が渡されます。

### `fe_lsq_solver`

`solve = fe_lsq_solver(Aobs,ridge)` は、$(A^\top A+\text{ridge}\cdot I)^{-1}b$ を計算する関数ハンドルを返します。疎行列のコレスキー分解を最初に 1 回だけ行い（並べかえつき）、あとは三角行列の解を 2 回とくだけにして、繰り返しの中で安く使えるようにします。正定値でなければ $10^{-6}I$ を足してやり直します。`DiD_impute`（ridge = 1e-10）と `Max_norm_FE`（ridge = $\lambda/\mathcal L$）が使います。

### `fe_start`

`*_FE` の初期値を作ります。使うセルで、ランクなしの probit（`fe_probit`）をあてはめて $\theta_0$ を求めます。そのうえで、潜在指標の目盛りの残差（**潜在スコア**）を返します。

$$
R_{it}=\mathrm E\bigl[Z_{it}-\eta_{it}\mid Y_{it}\bigr]
=\begin{cases}
\ \ \sigma\,\phi(t)/\Phi(t) & (Y_{it}=1)\\
-\sigma\,\phi(t)/\bigl(1-\Phi(t)\bigr) & (Y_{it}=0)
\end{cases},\qquad
\eta=A\theta_0,\ \ t=\eta_{it}/\sigma
$$

ここで $Z=\eta+e$, $e\sim N(0,\sigma^2)$ です。これは、順序版の `MMGN_ordered_auto` が初期値に使う潜在スコア $s_c=\mathrm E[Z\mid Y=c]$ と同じ考え方で、「固定効果だけでは説明しきれなかった残り」を潜在指標の目盛りで表したものです。$\phi/\Phi$ は `erfcx` で計算するので、分布のすそでも 0/0 になりません。`*_FE` はこの行列の上位の特異ベクトル（`svds`）から $L$ を始めます（以前は $\pm1$ の目盛りの残差 $Y-(2\Phi-1)$ の SVD でした。§6.6）。

### `fe_center` と `fe_center_L`

**何の関数か。** 低ランク部分の行平均・列平均を固定効果に移して、$L$ を二重中心化（各行・各列の平均が 0）します。$M=L+A\theta$ は変わりません。

$\bar L_{i\cdot}$ を行平均、$\bar L_{\cdot t}$ を列平均、$\bar L_{\cdot\cdot}$ を全体平均とすると、

$$
L_{it}=\tilde L_{it}+\bar L_{i\cdot}+\bar L_{\cdot t}-\bar L_{\cdot\cdot},\qquad
\alpha_i\leftarrow\alpha_i+\bar L_{i\cdot}-\bar L_{\cdot\cdot}+\bar L_{\cdot 1},\qquad
\beta_t\leftarrow\beta_t+\bar L_{\cdot t}-\bar L_{\cdot 1}\ (t\ge2)
$$

と移します（$\beta_1=0$ なので、1 列目の平均は $\alpha_i$ 側に入れます）。`fe_center` は因子 $U,V$ の列平均を引いて同じことをし（$\bar L_{i\cdot}=U_i\bar v^\top$ など）、`fe_center_L` は行列 $L$ に直接行います。

**なぜ必要か。** 参考 PDF §7 の「識別の注意」のとおり、$\alpha_i\mathbf 1^\top+\mathbf 1\beta^\top$ はランク 2 以下なので、放っておくと $L$ が固定効果の分まで吸い込んでしまい、分け方が決まりません。二重中心化で、$L$ を純粋な交互作用だけにします。`fe_center_L` は $L\mapsto HLH$（$H=I-\frac1n\mathbf 1\mathbf 1^\top$ は射影）なので、核ノルムは増えません。そのため `TraceNorm_FE` の制約を壊しません。

## 4.5 比較手法

### `DiD_impute`

線形確率モデル $Y_{it}=\alpha_i+\beta_t+(\text{共変量})+e_{it}$ を、制御セルだけで最小二乗法によりあてはめ（`fe_design` ＋ `fe_lsq_solver`）、全セルの $Y(0)$ を補完します。`fit` は補完した値そのもの、`pred` は [0, 1] にクリップした値です。ランク 2 の加法構造だけを使う行列補完で、仮定は平行トレンドです（共変量つきなら、条件つき平行トレンド）。

### `DiD_probit`

probit の二元固定効果 $\Pr(Y_{it}=1)=\Phi\bigl((\alpha_i+\beta_t+\cdots)/\sigma\bigr)$ を、制御セルで `fe_probit`（$\lambda=0.01$）によりあてはめ、$\Pr(Y(0)=1)$ を補完します。平行トレンドを**潜在指標の尺度で**仮定することになります。効果は係数ではなく確率の差で測るので、参考 PDF §8 の「係数 $\tau$ は ATT ではない」という問題は起きません。

### `MCNNM`

Athey ら（2021）の行列補完です。0/1 を連続値とみなして（二乗損失）、次を解きます。

$$
\min_{L,a,b}\ \frac12\sum_{(i,t)\in\mathcal O}\bigl(Y_{it}-L_{it}-a_i-b_t\bigr)^2+\lambda\lVert L\rVert_*
$$

1. **内部関数 `mcnnm_fit`**：（1）$Y-L$ に対して、行平均と列平均を交互に求める方法（backfitting、3 往復）で $a,b$ を更新します。（2）観測セルを $Y-a-b$ に置きかえた行列を作ります。（3）その SVD の特異値から $\lambda$ を引き、負なら 0 にします（ソフトしきい値）。これを相対変化が 1e-6 未満になるか 300 回まで繰り返します。
2. **$\lambda$ の選び方**：学習用の残差のいちばん大きい特異値 $\lambda_{\max}$ から $\lambda_{\max}\times10^{-3}$ まで、対数で等間隔に 10 個とります。大きい $\lambda$ から順に、前の解を初期値にして（ウォームスタート）解き、検証用 20% の二乗誤差が最小の $\lambda$ を選びます。最後に、観測全部であてはめ直します。

## 4.6 データ作成

### `gen_causal_panel`

**何の関数か。** 人工パネルを作ります。`D = gen_causal_panel(p,q,r,opts)`。

$$
M^{(0)}=s\,UV+\alpha\mathbf 1^\top+\mathbf 1\beta+(\text{共変量の項}),\qquad
U\sim\mathrm U(-1,1)^{p\times r},\ V\sim\mathrm U(-1,1)^{r\times q},\ \alpha_i\sim a\,\mathrm U(-1,1),\ \beta_t\sim b\,\mathrm U(-1,1)
$$

- **共変量**：`'unit'` 型は $X\sim N(0,1)^{p\times d}$ に期間ごとの係数 $\Gamma\sim g_x\mathrm U(-1,1)^{d\times q}$ をかけた $X\Gamma$。`'time'` 型は $X_{itj}=c_{ij}s_t+0.5e_{itj}$（$s_t$ は $-1$ から $1$ の等間隔、$c\sim N(0,1)$）に $\gamma_j=\pm g_x$ をかけたもの。
- **交絡**（何が処置のされやすさを決めるか）：`'factor'` は $U$ の 1 列目（処置ユニットは交互作用の傾向が違い、平行トレンドが崩れる）、`'level'` は $\alpha_i$（水準だけが違い、平行トレンドは成り立つ）、`'covariate'` は共変量の 1 つ目（`'time'` 型なら傾き $c_{i1}$）。この値を `assign_staggered` に渡します。
- **潜在的な結果**：$\tau_{it}=\tau+\tau_{sd}\cdot N(0,1)$、$M^{(1)}=M^{(0)}+\tau_{it}$ として、**共通のノイズ** $\varepsilon$ で $Y(0)=\mathbf 1\{M^{(0)}+\varepsilon>0\}$、$Y(1)=\mathbf 1\{M^{(1)}+\varepsilon>0\}$ とします。$\tau_{it}\ge0$ なら必ず $Y(1)\ge Y(0)$ です。
- **観測**：処置セルは $Y(1)$、ほかは $Y(0)$。`rho` < 1 なら、さらにランダムに NaN にします。

| オプション | 既定値 | 意味 |
|:--|:--|:--------|
| `s`, `a`, `b` | 1, 0, 0 | 交互作用・ユニット効果・時間効果の大きさ（スクリプトは `a` = `b` = 1） |
| `d`, `xtype`, `gx` | 0, `'unit'`, 0 | 共変量の数・形・効果の大きさ |
| `sigma`, `rho` | 1, 1 | ノイズの大きさ、観測される確率 |
| `tau`, `tau_sd` | 0.5, 0 | 潜在指標での効果とそのばらつき |
| `conf`, `conf_on` | 1, `'factor'` | 交絡の強さと対象 |
| `frac_treated`, `T0`, `design` | 0.3, $\lfloor q/2\rfloor$, `'staggered'` | 処置ユニットの割合、処置の始まり、割当の形 |

**補足。** `'unit'` 型の共変量の項 $X\Gamma$ はランク $d$ の交互作用なので、共変量を使わない低ランク法でも、原理的には吸収できます。共変量版は、その負荷 $X$ が観測されている分だけ推定が楽になります。

### `assign_staggered`

**何の関数か。** 交絡つきの段階的な処置割当 `W` を作ります。`W = assign_staggered(z,q,conf,frac_treated,T0,design)`。

1. 交絡の値 $z$ を標準化し、ユニット $i$ を確率 $\Phi(c_0+\text{conf}\cdot z_i)$ で処置群にします。$c_0=\Phi^{-1}(\text{frac})\sqrt{1+\text{conf}^2}$ です。
2. 処置ユニットの開始時点 $T_i$ を決め、$W_{i,T_i:q}=1$ にします。`'staggered'` は $T_i\sim\{T_0+1,\dots,q\}$ の一様、`'block'` は全員 $T_0+1$ です。

**$c_0$ の意味。** $z\sim N(0,1)$ なら $\mathrm E[\Phi(a+bz)]=\Phi\bigl(a/\sqrt{1+b^2}\bigr)$ という恒等式があり、これで処置ユニットの割合の期待値がちょうど `frac_treated` になります。$z$ が正規分布でないとき（`'factor'` の $U$ の 1 列目は一様分布）は、近似的にそうなります。`conf` = 0 なら完全なランダム割当です。

### `semisyn_assign`

**何の関数か。** 実データの 0/1 行列をそのまま $Y(0)$ とみなし、交絡つきの処置と既知の効果を入れます。`[Yobs,W,D] = semisyn_assign(Y0,conf,conf_on,frac_treated,T0,design,delta)`。

- 交絡の値：`'level'` は行の平均、`'factor'` は行の平均を引いた行列（欠測は 0）の第 1 左特異ベクトルです（行の平均と正の相関になるよう向きをそろえます）。
- 効果：処置セルで $Y(1)=\max\bigl(Y(0),\ \mathrm{Bernoulli}(\delta)\bigr)$（0 を確率 $\delta$ で 1 にする）。真の ATT が分かります。$\delta=0$ ならプラセボです。
- 出力の `D` は `treated, ATT, Y0, Yobs` だけです（真の確率は無い）。

### `placebo_assign`

実データの検証用に、偽の処置を作ります。処置ユニットごとに、処置の開始 $T_i$ の直前 $k$ 期間（$\max(2,T_i-k),\dots,T_i-1$）を偽の処置にします。1 期目は必ず制御のまま残します。処置ユニットが 1 つも無いデータでは、`conf` = 0、30%、後半開始のランダムな段階的割当を使います。

### `panel_from_long`

縦長の表（1 行 = 1 つの (unit, time)、列は `unit, time, y, w, x1, …`）を行列に直します。ID は小さい順に並べ、表に無いセルは `Yobs` = NaN、`W` = 0 にします。共変量は、**全部の共変量**が各ユニットの中で一定なら $p\times d$、1 つでも時点で変わるなら $p\times q\times d$ にします（欠けたセルはそのユニットの平均で、全部欠けていれば 0 で埋めます）。

### `movielens_activity_panel`

MovieLens 100K のタイムスタンプから、「ユーザー × 週」の実パネルを作ります。$Y_{it}=1$ は「ユーザー $i$ が週 $t$ に 1 本以上評価した」ことです。2 週以上活動したユーザーだけを残し、処置は無し（`W` = 0）、共変量も無し（`X` = `[]`）です。データファイルを Python で同じ規則で数えると、**277 ユーザー × 31 週**、$Y$ の平均は約 0.16 でした。全セルが観測（NaN なし）で、1 の割合が 0.5 から遠いデータです（README の「EB1 はベースレートが 0.5 から遠いデータに不向き」は、このパネルでの話です）。

## 4.7 図と表の保存（2 本）

### `export_causal_results`

`export_causal_results(R, xvals, xname, tag, 'outdir', outdir, 'tableAt', 値)` で、`R` から表と図を作り、`outdir` に保存します。各スクリプトの最後（`.mat` を保存した直後）で呼びます。ファイルの名前と並びは、順序版の `export_sim_results.m` と同じにしてあります。

- **指標**：`bias` と `RMSE`（どちらも `ATT_err` から）、`ATT`、`KL_unobs`, `hellinger_unobs`, `logloss_unobs`, `accuracy_unobs`, `ECE_unobs`, `MSE_unobs`, `cover`, `len`, `time`, `rank` です。NaN を除いて平均します。どの手法でも NaN の指標（半人工データの KL や Hellinger など）は、表も図も作りません。
- **保存するもの**：

\needspace{12\baselineskip}

| ファイル | 中身 |
|:------------------------------|:----------------------------------------------|
| `table_mean_<指標>.csv`（`_sd`, `_n` も） | 行が手法、列が x の値。`table_mean_ATT.csv` の 1 行目は真の ATT の平均 |
| `table_RMSE.tex` | ATT の RMSE の LaTeX の表（列が x の値） |
| `table_at_<x>=<値>.csv` / `.tex` | `tableAt` の x での全部の指標（論文の Table 1 の形） |
| `fig_main_<tag>` | bias・RMSE・被覆率（EB が無ければ ECE）・計算時間の 2×2 |
| `fig_<指標>_vs_<x>` | 指標ごとの線グラフ。x が 1 つだけのときは `fig_<指標>`（手法ごとの横棒） |
| `fig_ATT_err_at_<x>=<値>` | 繰り返しごとの $\widehat{\mathrm{ATT}}-\mathrm{ATT}$ を点で、その平均を黒い縦線で描く |
| `summary.txt`, `summary.mat` | 平均と件数の一覧、選ばれたランクの中央値・範囲・度数 |

- **図の決まり**：`.png`（300 dpi）、`.pdf`、`.fig` で保存します。MaxNorm・TraceNorm・MMGN・EB1・EB2 の色は `export_sim_results` と同じです。`*_FE` と `*X` は、元の手法と同じ色の破線・白抜きにします。bias の図には 0、被覆率の図には信用区間の水準 0.95 の破線を引きます。計算時間は手法によって桁が違うので、対数の軸です。
- **点の図**：点が重ならないように縦に少しずらします。ずらし方は黄金比の列で決め、乱数は使いません。そのため、後から作り直しても同じ図になります。
- **保存した `.mat` から作り直せます**。シミュレーションを回し直す必要はありません。

```matlab
addpath('causal')
d = 'outputs/causal_varying_rank_<日時>';
load(fullfile(d,'results_causal_varying_rank.mat'))   % R, rs, gopt, mopt
export_causal_results(R,rs,'r','causal_varying_rank','outdir',d,'tableAt',5);
```

スクリプトごとの `tableAt` は、順序版と同じ基準の値です（`conf` = 1、`r` = 5、`p` = 1000。`gx` と `causal_demo` は真ん中の値）。

### `export_causal_att`

`causal_realdata` 用です。実際の処置の ATT を、`table_ATT.csv` / `.tex`（ATT、EB の信用区間、計算時間、ランク）と `fig_ATT_forest`（点 = ATT、線 = EB の信用区間、破線 = 0）に保存します。プラセボ検査の結果は、`export_causal_results` で `placebo/` に保存します（x は `k_placebo` の 1 つだけなので、図は手法ごとの横棒です。本当の効果は 0 なので、`bias` がそのままプラセボの ATT です）。

# 5. 参考 PDF の定式化とコードの対応・違い

| 項目 | 参考 PDF（二値・順序の因果パネル行列補完） | コード |
|:----|:--------|:----------|
| 損失 | 制御セルの 1-bit 負の対数尤度（§3） | `obj_1bit`, `logObjectiveGeneral`, `fe_probit`（probit、$\sigma=1$） |
| Trace norm | 罰則形 $\lambda\lVert L\rVert_*$ ＋ $\lVert L\rVert_\infty\le\alpha$（§4(a)） | 制約形 $\lVert L\rVert_*\le\alpha\sqrt{pqr}$（$\alpha=5$）。$\lVert L\rVert_\infty$ の制約は使わない（元の `TraceNorm_auto` と同じ）。凸問題では罰則の強さと球の半径が 1 対 1 に対応するので、同じ解の集まりを別の目盛りでたどっているだけ |
| Max norm | $\lVert L\rVert_{\max}\le\alpha\sqrt r$、$\lVert L\rVert_\infty\le\alpha$（§4(b)） | 因子の行ノルムで $\lVert L\rVert_{\max}\le\alpha\sqrt r$。$\lvert L_{it}\rvert\le\alpha\sqrt r$ は自動的に成り立つが、$\lVert L\rVert_\infty\le\alpha$ は使わない |
| MMGN | 2 次で押さえて Gauss–Newton（§4(c)） | 同じ。$\theta$ を Gauss–Newton の未知数に足しただけ（`MMGN_FE_probit`） |
| EB | 事前分布 $N_q(\mu,\Sigma)$、EM と Gibbs（§4(d)） | `EB1`（$\mu=0$）、`EB2`、`EB3` |
| ATT | $\mathrm{mean}_{\mathcal T}\bigl(Y-F(\hat L)\bigr)$（§5） | `causal_methods` の `out.ATT`（線形の手法はクリップ前の値） |
| 効果の尺度 | 確率の尺度で定義（§6） | 同じ。真値 `D.ATT` は標本 ATT（0/1 の差）、`D.ATT_pop` が確率の差 |
| 指標のモデル | $L+\alpha_i+\beta_t+X_{it}^\top\gamma$（§7） | 同じ（`fe_design`）。$X_i^\top g_t$ 型（$p\times d$）も使える |
| 固定効果の罰則 | 罰則なし（§7.1） | **弱いリッジ** $\frac\lambda2\lVert\theta\rVert^2$（$\lambda=1$）。少ない観測から推定する $\alpha_i$ のノイズ（incidental parameter 問題）と、全部 0 や全部 1 の行での発散を防ぐため |
| 識別 | $L$ を固定効果の空間に直交させる（§7 の注意） | `fe_center` / `fe_center_L` ＋ $\beta_1=0$ |
| EB と共変量 | 事前平均 $X_i^\top B$（§7.2） | `EB3`（$p\times d$）。さらに $p\times q\times d$ 型（$\mu+X_i\gamma$）も |
| DiD との関係 | DiD はランク 2 の特別な場合（§8） | `DiD_impute` / `DiD_probit`。`*_FE` のランク候補が 0 から始まり、DiD-probit を含む |
| 不確実性 | EB なら事後分布から区間が出せる（§4(d)、§9） | `EB_ATT_draws`（EB1/2/3 の 95% 信用区間） |
| 順序アウトカム | §9 で拡張を提案 | **未実装**（`causal/` は二値だけ） |

# 6. 読んでいて気づいた点

> **要点**
>
> - （1）**$\lambda$ の既定値が違います。** `DiD_probit` は 0.01、`*_FE` は 1 です。「ランク 0 = DiDprobit」は、$\lambda$ をそろえたときだけ数値が一致します。
> - （2）**【修正済み】`TraceNorm_FE` の早期停止 `fTol`。** 以前は無かったので、ルートの `TraceNorm.m` と同じ `fTol = 1e-6` を入れました（§6.5）。
> - （3）**EB の点推定と信用区間は、別々の連鎖から計算しています。** 点推定が区間のまん中に来るとは限りません。
> - （4）**EB の `Mhat` は「確率の逆変換」です。** 潜在指標の事後平均とは違うので、EB の `MSE_unobs` は、ほかの手法と同じ目盛りでは比べられません（表には出ない指標です）。
>
> （1）（3）（4）は説明だけで、`.m` ファイルは変えていません。（2）は、今のルートのファイルにそろえる修正（§6.5）の 1 つとして直しました。

**（1）`DiD_probit` と `*_FE` のリッジの強さ。** `causal_methods` は `DiD_probit(Ycf,[],sigma)` と $\lambda$ を渡さずに呼ぶので、既定の 0.01 になります。一方、`*_FE` は `fe_start`・`MMGN_FE_probit`・`fe_probit` のどれにも `opts.lambda` = 1 を渡します。そのため `*_FE` がランク 0 を選んでも、その予測は `DiDprobit` と同じにはなりません。違いが出るのは、主に観測の少ないユニットや、全部 0・全部 1 の行の $\alpha_i$ です。README の実験でも、$\lambda$ だけで結果がかなり動いています（TraceNorm_FE の未観測セルの KL が、$\lambda=0\to1$ で 0.108 → 0.064）。比較の表で「`MMGN_FE` が `DiDprobit` より良い」と見えるとき、その一部は低ランク部分ではなくリッジの効果かもしれません。切り分けたいときは、$\lambda=1$ の DiD-probit も並べるのが簡単です（`causal_methods` の `'DiDprobit'` の行で `DiD_probit(Ycf,[],sigma,1)` とする、または別名の手法として足す）。

**（2）`TraceNorm_FE` の早期停止（修正済み）。** 以前の `TraceNorm_FE` は、`opts.spg` の既定値が `iterations` = 1e4、`optTol` = 1e-3 だけで、`fTol` がありませんでした。`spgSolver` の `fTol` の既定値は 0（使わない）なので、各呼び出しは `optTol` を満たすか 1e4 回に達するまで回ります。`spgSolver` は、外側の最大 5 回 × （ランク 1〜10 の 10 通り ＋ あてはめ直し）で、最大 55 回呼ばれます（ランク 0 では呼びません）。ルートの `TraceNorm.m` は `fTol` = 1e-6（目的関数の相対変化が 3 回続けて 1e-6 未満なら停止）を入れていて、以前の調べ（研究ノート A-14）でも、TraceNorm は 1e4 回と 300 回で結果が同じでした。そこで、`TraceNorm_FE.m` の既定値を次のようにそろえました。

```matlab
opts.spg = struct('iterations',1e4,'stepMax',1e9,'stepMin',1e-4, ...
                  'optTol',1e-3,'fTol',1e-6,'verbosity',0);
```

止まるのが早くなるので、`TraceNorm_FE` の結果は許容誤差の範囲で変わることがあります（MATLAB では確かめていません）。

**（3）EB の点推定と信用区間。** 点推定 `ATT` は、EM の最後の E ステップの `pred`（最後の M ステップの**前**のハイパーパラメータで、100 サンプルの平均）から計算します。一方、信用区間は、最後のハイパーパラメータで新しく回した連鎖（捨てる 50 回のあと 200 回）から作ります。この 2 つは別の乱数・別のパラメータによるので、点推定が区間の中央からずれることがあります。誤りではありませんが、報告するときに点推定と区間をそろえたいなら、`res.(手法).draws` の平均を点推定に使う方法もあります。

**（4）EB の `Mhat`。** `Mhat = norminv(pred)` は $\Phi^{-1}\bigl(\mathrm E[\Phi(m)]\bigr)$ です。事後分布がおよそ $N(\mu,v)$ なら、これは $\mu/\sqrt{1+v}$ に近く、事後平均 $\mu$ より 0 の側に縮みます。そのため EB の `MSE_unobs` は、ほかの手法の $\hat M$ と同じ目盛りでは比べられません。`causal_summary` の表には出ない指標なので、`R.(EB).MSE_unobs` を直接見るときだけ気をつければ十分です。

## 6.5 今のルートのファイルにそろえた箇所（2026-12-03）

`causal/` は、昔のルートのファイルを参考にして作られていました。今のルートのファイルと比べると、写した部分の設定が古いままの箇所が 3 つあったので、今の設定にそろえました。ルートと `comparison_methods/` のファイルは変えていません。

| ファイル | 以前 | 今（合わせた先） | 結果への影響 |
|:------------------------------|:--------------------|:------------------------|:--------------------|
| `TraceNorm_FE.m`（`opts.spg` の既定値） | `fTol` なし | `fTol` = 1e-6（`TraceNorm.m` 7 行目） | 早く止まる。数値は許容誤差の範囲で変わりうる |
| `EB3.m`（EM の 1 回ごとの表示） | `[cnt,rel_B,rel_SIGMA]` | `fprintf('iteration = %d\n', cnt);`（`EB1.m`, `EB2.m`） | 表示だけ |
| `causal_semisynthetic_movielens.m`（映画の選び方） | `sum(obs0')>=5` | `sum(obs0,2)>=5`（`movielens.m` 19 行目） | なし（選ばれる映画は同じ） |

比べた範囲で、ほかに合わせる必要のある差はありませんでした。たとえば次の点は、今のルートと同じです。

- `MMGN_FE_probit` の反復 100 回・`tol` 1e-4・ホールドアウト 20%（seed 2022）。
- `Max_norm_FE` の $\tau$ の 20 候補、反復 1000 回、「10 回を超えてから」の停止判定。
- EB の `nmc` = 100・EM 20 回（`demo1.m`, `movielens.m` などの `EB1(Y,100,20)` と同じ）。
- ECE の定義（ビン 10 個、`max(1,ceil(p*10))`、テストセルの数で割る）。

ルートと `comparison_methods/` で、最初の取り込み（コミット `8f27037`）から変わったのは、`TraceNorm.m` の `fTol` と `spgSolver.m` の `fTol` の追加、`EB1.m`, `EB2.m` の表示だけでした。ほかはコメントの追加だけです。

ランク候補を 0 から始めることや、固定効果へのリッジ $\lambda=1$ など、`causal/` で新しく決めた部分は、昔のファイルの名残ではないので、そのままにしています。

## 6.6 順序版（ordered）の設定にそろえた箇所（2026-12-03）

コマンドウィンドウの表示と初期値を、順序版のファイル（`varying_p_ordered.m`、`MMGN_ordered_auto.m`、`TraceNorm_ordered_auto.m`、`Max_norm_ordered_modified.m`、`EB2_ordered.m`）の書き方にそろえました。

| ファイル | 以前 | 今（合わせた先） |
|:--------------------------|:----------------------|:----------------------------|
| スクリプト 7 本（進み具合の表示） | 繰り返しの**最後**に `conf = 1, mc = 3/100, true ATT = …` | 繰り返しの**最初**（`rng` の前）に `conf = 1, mc = 3`（`varying_p_ordered.m` と同じ） |
| `causal_methods`（`quiet` の既定値） | `true`（各手法の表示を `evalc` で消す） | `false`（表示する。手法ごとに `--- 名前 ---` の行を出す） |
| `MMGN_FE` | 表示なし | ランクごとに `r = 2 : 反復 15 回, CV loglik/件 = …`、最後に `選んだランク rhat = …`（`MMGN_ordered_auto` と同じ形） |
| `TraceNorm_FE` | 表示なし | ランクごとに `r=2  CV loglik/件 = …`（`TraceNorm_ordered_auto` と同じ形） |
| `MaxNorm_FE`, `Max_norm_FE` | 表示なし | $\tau$ ごとに ` rank= 2 tau=0.050  iters= 120  obj=…`（`Max_norm_ordered_modified` と同じ形。$\theta$ は個数が多いので出さない） |
| `fe_start`（`*_FE` の初期値） | $\pm1$ の残差 $Y-(2\Phi-1)$ の SVD | 潜在スコア $\mathrm E[Z-A\theta_0\mid Y]$ の上位の特異ベクトル（`svds`）（`MMGN_ordered_auto` の潜在スコアと同じ考え方） |
| `EB3`（Gibbs 連鎖の初期値） | EM の回ごとに $Z=2Y-1$, $M=0$ から始め直す | EM の前に 1 回だけ $Z=0$, $M=$ `MU` と置き、回をまたいで続ける（今の `EB2.m`、`EB2_ordered.m`） |
| `EB_ATT_draws`（連鎖の初期値） | $M=0$ | 事前平均 $M=$ `MU`（`EB2.m` の `M = ones(p,1)*mu'`） |

**保存するもの**も順序版にそろえました。以前は `.mat` だけを保存し、表はコマンドウィンドウに出すだけでした。今は、`export_sim_results` と同じ並びの図と表のファイルも保存します（`export_causal_results`, `export_causal_att`。§4.7）。

表示の変更（上の 5 行）は、結果を変えません。表示がいらないときは `mopt.quiet = true` とします。初期値の変更（下の 3 行）は、`*_FE`、`EB3`、EB の信用区間の結果を少し変えることがあります（MATLAB では確かめていません）。乱数の流れは変わりません（`svds` は自分専用の乱数を使い、終わると元に戻します）。

次の点は、二値版にそのまま当てはまらないので、そろえていません。

- **EB の EM の回数**：順序版は `EB*_ordered_auto(Y,100,30,5)` で、最大 30 回のうち検証で回数 $T^*$ を選びます。二値版には自動で選ぶ版が無く、ルートの二値スクリプトも `EB1(Y,100,20)` なので、`iter_EB = 20` のままです。
- **EB の最後の予測**：順序版は、EM が終わったあと最後のパラメータで連鎖を回して予測を作ります（`burnin_pred = 20`）。二値版の `EB1.m` / `EB2.m` は EM の最後の回の中で作るので、`EB3` もそれに合わせています（§6（3））。
- **EB の $\mu$ の初期値**：順序版の `EB2_ordered` は累積相対度数から $\mu$ を決めますが、二値版の `EB2.m` は $\mu=0$ から始めるので、`EB3` も 0 からです。
- **EB の表示**：順序版は `iteration = 1: theta = [...]` ですが、二値には閾値 $\theta$ が無いので、`EB1.m` / `EB2.m` と同じ `iteration = 1` です。

# 付録 A. 用語集

| 用語 | 意味 |
|:----|:----------------|
| ATT | 処置群の平均処置効果。$\mathrm E[Y(1)-Y(0)\mid W=1]$ |
| 標本 ATT | 実際の処置セルでの $Y(1)-Y(0)$ の平均。このコードの真値 `D.ATT` |
| staggered adoption | 段階的導入。ユニットごとに処置の開始時期が違い、一度始まると続く |
| 構造的欠測 | 欠け方がランダムでなく、割当の仕組みで決まる欠測（ここでは右下の階段状） |
| 二元固定効果 | ユニットごとの定数 $\alpha_i$ と期間ごとの定数 $\beta_t$ の和 |
| 平行トレンド | 処置が無ければ、処置群も制御群と同じだけ変化したはず、という仮定 |
| 交絡 | 処置のされやすさと結果の両方に関係する要因があり、単純な比較がずれること |
| プラセボ検証 | 本当は処置の無いセルを偽の処置とみなし、推定値が 0 になるかを確かめる方法 |
| ホールドアウト | 観測の一部（ここでは 20%）を学習に使わずに残し、ランクや $\lambda$ を選ぶのに使う方法 |
| リッジ | 係数の 2 乗の和に罰則をかけて、0 の方へ縮める方法 |
| incidental parameter 問題 | パラメータ（ここでは $\alpha_i$）の数がデータとともに増え、1 つあたりの観測が少ないので推定がぶれる問題 |
| 分離（separation） | ある行の観測が全部 1（全部 0）のとき、最尤推定が無限大に発散すること |
| MM | 目的関数を上から押さえる簡単な関数を作り、それを最小にして下げていく方法 |
| Gauss–Newton | 非線形な部分を 1 次式で近似して、最小二乗問題に直して解く方法 |
| PCG | 前処理つき共役勾配法。大きな連立一次方程式を、行列とベクトルの積だけで解く方法 |
| Fisher scoring | ニュートン法のヘッセ行列を、その期待値（Fisher 情報量）に置きかえた方法 |
| 射影勾配法 | 勾配で 1 歩進んだあと、制約を満たす集合に戻す（射影する）方法 |
| ブロック座標降下 | 変数をいくつかの組に分け、1 組ずつ交互に最適化する方法 |
| Gibbs サンプラー | 条件つき分布から順に乱数を引いて、同時分布からの標本を作る方法 |
| モンテカルロ EM / ECM | EM の期待値を乱数で近似する方法 / M ステップを条件つきに分けて行う EM |
| 信用区間 | 事後分布の分位点で作る区間（ベイズの区間） |
| 二重中心化 | 行列の各行・各列の平均が 0 になるようにすること |
