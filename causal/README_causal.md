# 二値パネルデータの因果推論（行列補完）への拡張

Matsuda, *Empirical Bayes 1-bit matrix completion* のリポジトリを、**パネルデータの因果推論**（Athey et al. 2021 の行列補完アプローチ）に拡張するコードです。
関数はこのフォルダ `causal/` に、実行するスクリプト（`causal_demo.m`, `causal_varying_*.m` など 8 本）は**リポジトリのルート**に置きます。
スクリプトは自分の置き場所（ルート）を基準にパスを通すので、**今いるフォルダがどこでも `cd` せずに実行できます**（ルートでも `causal/` でも）。
既存のファイル（`EB1.m`, `EB2.m`, `MMGN.m`, `TraceNorm.m`, `MaxNorm.m`, `comparison_methods/` など）は変更せず、各スクリプトの冒頭で

```matlab
here = fileparts(mfilename('fullpath'));   % スクリプトのある場所 = ルート
if isempty(here)                           % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                             % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));         % causal/ の関数
```

として読み込みます。データはルートの `movielens100K`, `jester-data-1.xls`（と `causal/panel.csv`）を `fullfile(here, ...)` で読み、結果は `outputs/<スクリプト名>_<日時>/results_<スクリプト名>.mat` に保存します（`movie_ordered.m` などと同じ置き場所）。

```
EB_1bit_matrix_completion/
├── EB1.m, EB2.m, MMGN.m, ...        （既存・変更なし）
├── causal_demo.m, causal_varying_*.m, causal_semisynthetic_*.m, causal_realdata.m
│                                    （実行するスクリプト）
├── comparison_methods/              （既存・変更なし）
├── movielens100K, jester-data-1.xls
├── outputs/                         （結果の保存先）
└── causal/                          （このフォルダ：関数と README）
```

## 考え方

- 行列 `Y`（p × q）の **行 = ユニット**、**列 = 期間**。処置 `W`（staggered adoption）。
- 処置セル（`W==1`）では $Y(0)$ が欠測。そこを `NaN` にして各手法で $\Pr(Y_{it}(0)=1)$ を補完し、確率スケールの ATT

$$\widehat{\mathrm{ATT}} = \frac{1}{|\mathcal T|}\sum_{(i,t)\in\mathcal T}\big(Y_{it} - \hat p^{(0)}_{it}\big)$$

  を推定します。
- 潜在指標のモデル：

$$M^{(0)}_{it} = \underbrace{L_{it}}_{\text{低ランク（交互作用）}} + \underbrace{\alpha_i}_{\text{ユニット固定効果}} + \underbrace{\beta_t}_{\text{時間固定効果}} + \underbrace{(\text{共変量})}_{X_{it}^\top\gamma \ \text{または}\ X_i^\top\Gamma_{\cdot t}},\qquad \Pr(Y_{it}(0)=1)=\Phi(M^{(0)}_{it})$$

## 比較する手法（`causal_methods.m`）

| 名前 | 推定している指標 | 固定効果 | 共変量 |
|---|---|---|---|
| `Naive` | 定数（処置セルと制御セルの平均の差） | – | – |
| `DiD` / `DiDX` | $a_i+b_t\,[+\text{共変量}]$（線形確率、ランク2の補完） | 明示 | `X`版のみ |
| `DiDprobit` / `DiDprobitX` | $\Phi(a_i+b_t\,[+\text{共変量}])$ | 明示 | `X`版のみ |
| `MCNNM` | $L+a_i+b_t$（Athey et al. 2021、二乗損失、核ノルム） | 明示 | – |
| `MMGN`, `TraceNorm`, `MaxNorm` | $\Phi(L)$（本リポジトリの手法、低ランクのみ） | 暗黙（ランクで吸収） | – |
| **`MMGN_FE`, `TraceNorm_FE`, `MaxNorm_FE`** | $\Phi(L+a_i+b_t+\text{共変量})$（**新規**） | 明示・弱いリッジ | `X`があれば使用 |
| `EB1`, `EB2` | 本リポジトリの経験ベイズ（$\mu=0$ / $\mu$ 推定） | $\mu_t$＝時間効果、個体差は変量効果 | – |
| `EB3` | 事前平均を共変量の回帰にした EB（**新規**） | 同上 | 使用 |

### `*_FE` の定式化（低ランク＋固定効果＋共変量の同時推定）

固定効果と共変量をまとめて $\theta$、その計画行列を $A$（`fe_design.m`）とすると、

$$\min_{L,\ \theta}\ \ \ell_\Omega\big(L+A\theta\big)+\frac{\lambda}{2}\|\theta\|^2\quad\text{s.t.}\quad L\in\mathcal C,\qquad
\ell_\Omega(M)=-\sum_{(i,t)\in\Omega}\big[Y_{it}\log\Phi(M_{it})+(1-Y_{it})\log(1-\Phi(M_{it}))\big]$$

低ランクの制約は**$L$ だけ**に課し（Athey の MC-NNM と同じ考え方）、$\theta$ には弱いリッジ $\frac{\lambda}{2}\|\theta\|^2$（既定 $\lambda=1$、`opts.lambda`）だけを掛けます。指標が $(L,\theta)$ について線形なので、$\mathcal C$ が凸なら全体も凸です。

リッジの理由：個体効果 $a_i$ は各行の観測（約 $q$ 個）だけから推定されるので、罰則なしではノイズが大きく（incidental parameter 問題）、2 値ではとくに全部 0/1 の行で発散します。$\lambda=1$ は「$a_i$ に 観測 1 個分の事前情報 N(0,1) を足す」程度の弱い縮小で、時間効果 $b_t$（各列 $p$ 個の観測）にはほぼ効きません。EB の変量効果（個体差を縮小）と同じ発想です。$\lambda=0$ で罰則なしになります。

- **`MMGN_FE`**：$\mathcal C=\{\mathrm{rank}\le r\}$。MM で作業応答 $x=\tfrac1{\mathcal L}y\,\phi(m)/\Phi(ym)$ を作り、Gauss-Newton の線形最小二乗 $\min\|x-(\Delta U V^\top+U\Delta V^\top+A\Delta\theta)\|_{F(\Omega)}^2$ を $(\Delta U,\Delta V,\Delta\theta)$ について**同時に** PCG で解きます（$\theta$ は線形に入るので、元の MMGN の GN ステップに列が増えるだけ）。
- **`TraceNorm_FE`**：$\mathcal C=\{\|L\|_*\le\alpha\sqrt{pqr}\}$（凸）。$L$ を元の `spgSolver`＋`projNucnorm`（オフセット $A\theta$ つき。`spgSolver` の設定はルートの `TraceNorm.m` と同じで、`fTol = 1e-6` を含みます）で、$\theta$ をオフセット $L$ つき probit 回帰で、交互に更新します（凸なのでブロック座標降下で大域解）。
- **`MaxNorm_FE`**：$\mathcal C$ は因子の行ノルム $\|U_i\|^2,\|V_t\|^2\le\alpha\sqrt r$（$\|L\|_{\max}\le\alpha\sqrt r$）。元の `Max_norm_modified` と同じ射影勾配（ステップ $\tau/\sqrt k$、$\tau$ を 20 候補から選択）に、$\theta$ の MM ステップ $\theta\leftarrow\theta-\tfrac1{\mathcal L}(A_\Omega^\top A_\Omega+\tfrac{\lambda}{\mathcal L}I)^{-1}(A_\Omega^\top\nabla\ell+\lambda\theta)$ を加えます。
- 3 手法とも、ランクは元の `*_auto` と同じホールドアウト（観測の 20%、seed 2022）で選び、**候補は $r=0,1,\dots$**。$r=0$ は `DiDprobit`（probit の二元固定効果、リッジ $\lambda$ つき）に一致するので、DiD が入れ子になります。
- $L$ は各更新後に二重中心化（行平均・列平均を $a_i,b_t$ に移す、`fe_center*.m`）。$M=L+A\theta$ は変わらず、$L$ が純粋な交互作用だけを表すようにしています。
- $\alpha=5$（固定）は元の `TraceNorm.m` / `MaxNorm.m` と同じで、**$L$ にだけ**掛かります。

### 共変量の形（`fe_design.m`）

- `X` が **p × q × d**：時点で変わる共変量 × 共通の係数、$X_{it}^\top\gamma$（例：その週セール中か）。
- `X` が **p × d**：ユニットの固定属性 × 時点ごとの係数、$X_i^\top\Gamma_{\cdot t}$。時間で変わらない $X_i$ に一定の係数を掛けた $X_i^\top\gamma$ は $\alpha_i$ と区別できないので、係数を時点ごとに変えています。

### EB

推定したハイパーパラメータのもとで同じ Gibbs サンプラーを回し（`EB_ATT_draws.m`）、処置セルの $Y(0)$ の事後予測から **ATT の 95% 信用区間**も出します。`EB3` は事前平均を、p × d の共変量なら $B^\top x_i$、p × q × d なら $\mu+X_i\gamma$（GLS による ECM 更新）とします。

## ファイル

| 種類 | ファイル |
|---|---|
| 中核 | `causal_methods.m`（全手法で ATT を推定）, `causal_metrics.m`, `causal_store.m`, `causal_summary.m`, `causal_plot.m` |
| 新しい推定法 | `MMGN_FE.m` + `MMGN_FE_probit.m`, `TraceNorm_FE.m`, `MaxNorm_FE.m` + `Max_norm_FE.m`, `EB3.m`, `EB_ATT_draws.m` |
| 固定効果の部品 | `fe_design.m`, `fe_probit.m`, `fe_lsq_solver.m`, `fe_start.m`, `fe_center.m`, `fe_center_L.m` |
| 比較手法 | `DiD_impute.m`, `DiD_probit.m`, `MCNNM.m` |
| データ | `gen_causal_panel.m`, `assign_staggered.m`, `semisyn_assign.m`, `placebo_assign.m`, `panel_from_long.m`, `movielens_activity_panel.m` |
| 図と表の保存 | `export_causal_results.m`（`export_sim_results.m` と同じ並び）, `export_causal_att.m`（実データの ATT） |

**スクリプト**（ルートに置く。どこからでも `cd` なしで実行）

| ファイル | 内容 |
|---|---|
| `causal_demo.m` | 人工データ・1設定（`demo1.m` に対応） |
| `causal_varying_conf.m` | 交絡の強さを変える（0 = ランダム割当） |
| `causal_varying_rank.m` | 交互作用のランク r を変える（DiD = ランク2 との比較） |
| `causal_varying_p.m` | ユニット数 p を変える |
| `causal_varying_covariate.m` | 共変量による交絡の強さを変える（DiD vs DiDX、EB2 vs EB3、`*_FE`） |
| `causal_semisynthetic_movielens.m` | 半人工データ（MovieLens、`movielens.m` と同じ前処理） |
| `causal_semisynthetic_jester.m` | 半人工データ（Jester、`jester.m` と同じ前処理） |
| `causal_realdata.m` | 実データ（`causal/panel.csv`）＋プラセボ検証 |

人工データは既定で二元固定効果（`gopt.a = 1`, `gopt.b = 1`）と低ランクの交互作用（`gopt.s = 1`）を含みます。

## 使い方

```matlab
causal_demo                     % cd は不要（ルートに置いたスクリプトを実行）
causal_varying_conf             % 結果は outputs/causal_varying_conf_<日時>/ に保存（.mat、図、表）
% 別のセッションで結果を見るとき（causal/ の関数にパスを通してから読む）
addpath('causal')               % ルートにいるとき。別の場所なら causal/ の絶対パス
load outputs/causal_varying_conf_<日時>/results_causal_varying_conf.mat
causal_summary(R,'conf',confs);
causal_plot(R,'conf',confs,'RMSE');
causal_plot(R,'conf',confs,'KL_unobs',{'MMGN','MMGN_FE','DiDprobit','EB2'});
causal_plot(R,'conf',confs,'cover',{'EB1','EB2'});
% 図と表のファイルを作り直すとき（回し直さなくてよい）
export_causal_results(R,confs,'conf','causal_varying_conf','outdir','outputs/causal_varying_conf_<日時>');
```

保存先のフォルダには、`.mat` のほかに、順序版の `export_sim_results` と同じ並びの図と表が入ります。

- 図（`.png` / `.pdf` / `.fig`）：`fig_main_<名前>`（bias・RMSE・被覆率・時間）、`fig_<指標>_vs_<x>`、`fig_ATT_err_at_<x>=<値>`
- 表：`table_mean_<指標>.csv`（`_sd`, `_n`）、`table_at_<x>=<値>.csv / .tex`、`table_RMSE.tex`
- `summary.txt`、`summary.mat`

`causal_realdata` は、実際の処置の ATT（`table_ATT.csv`、`fig_ATT_forest`）をそのフォルダに、プラセボ検査を `placebo/` に保存します。

コマンドウィンドウには、順序版（`varying_p_ordered.m` など）と同じく、各繰り返しの最初に `conf = 1, mc = 3` の行が出て、各手法の途中経過（ランクごとの CV 対数尤度、EM の回数など）も表示されます。消すときは `mopt.quiet = true;` とします。

放置して続けて回すときは、ルートの `run_all.m` が使えます（例：`run_all('causal_varying_conf','causal_varying_rank')`）。

特定の手法だけ使う場合は `mopt.methods = {'DiD','MMGN_FE','EB2'};` のように指定します。`MaxNorm` / `MaxNorm_FE` / `TraceNorm_FE` は時間がかかるので、試行時は外すと速くなります。

## 評価指標（`causal_metrics.m`）

- `ATT_err` = $\widehat{\mathrm{ATT}} - \mathrm{ATT}$（表では bias と RMSE）。真の ATT は標本 ATT。
- `KL_unobs`, `hellinger_unobs`：処置セルでの真の $\Pr(Y(0)=1)$ との距離（`demo1.m` の `*_unobs` を処置セルで計算）。
- `logloss_unobs`, `accuracy_unobs`, `ECE_unobs`：処置セルの $Y(0)$ に対する対数損失・正答率・較正誤差（`movielens.m` と同じ定義）。
- `cover`, `len`：EB の 95% 信用区間の被覆と長さ。`Oracle`：真の $\Pr(Y(0)=1)$ を使った推定。
- 予測確率は $[10^{-12}, 1-10^{-12}]$ にクリップしています。

**効果の大きさは誤差に影響しません。** 補完型の推定量では $\widehat{\mathrm{ATT}}-\mathrm{ATT} = \frac1{|\mathcal T|}\sum_{\mathcal T}(Y_{it}(0)-\hat p^{(0)}_{it})$ で、処置セルの $Y(1)$ は補完に使われないので打ち消し合います。半人工データでは効果の大きさではなく交絡の強さ `confs` を変えています。

## 半人工データ

実データ（MovieLens / Jester の二値評価）を**そのまま $Y(0)$** とし、行の潜在因子（`conf_on='factor'`）または平均（`'level'`）で交絡させた staggered 割当を行い、$Y(1)=\max(Y(0),\mathrm{Bernoulli}(\delta))$ と既知の効果を注入します。
注：これらのデータの列（ユーザー/ジョーク）は時間ではなく、列の順序は欠測パターンを定めるためだけに使っています。IRT（好み × アイテム特性）の低ランク構造を生かすなら、処置をセル単位で割り当てる設計の方が自然です。

## 実データ

`causal/panel.csv`（ヘッダ1行、カンマ区切り）を置いて `causal_realdata` を実行します。

```
unit,time,y,w,x1,x2
1,1,0,0,0.3,1
1,2,1,0,0.5,1
...
```

- `y`：二値の結果、`w`：処置（0/1、staggered を想定）、`x1,...`：共変量（任意）。各ユニット内で一定なら p × d、時点で変わるなら p × q × d として自動的に扱います。
- 欠測している (unit, time) は**行ごと省略**してください。
- (1) 実際の処置の ATT を全手法で推定、(2) **プラセボ検証**（処置直前 `k_placebo` 期間を偽の処置とみなし、真の効果 0 のもとでの予測精度とプラセボ ATT を確認）。
- `panel.csv` が無い場合は、MovieLens のタイムスタンプから作った「ユーザー × 週（その週に評価したか）」の実パネル（処置なし）でプラセボ検証のみ実行します。

## 注意

- **EB の EM 反復回数。** probit の EM は収束が遅く、既定の `iter_EB = 20` では足りないことがあります。MovieLens「ユーザー×週」パネルのプラセボ検証では、EB2 のプラセボ ATT が −0.106（4回）→ −0.054（20回）→ −0.035（50回）と縮みました。`mopt.iter_EB` を増やして結果が安定するか確認してください。
- **EB1（$\mu=0$）はベースレートが 0.5 から遠いデータに不向き**です（同じパネルで −0.09 程度のバイアスが残りました）。
- **`*_FE` の過学習とリッジ $\lambda$。** 観測が少ない（1 行あたり数十件程度の）データでは、低ランク部分を足すと固定効果だけより悪くなることがあり（incidental parameter の問題、元の MMGN でも同様）、その場合はランク選択が $r=0$（DiD-probit）を選びます。固定効果へのリッジは効果があり、p=600, q=60, 観測 50%, ランク 2＋固定効果 ±1.5 の人工データ（未観測セルの KL）では、$\lambda=0\to1$ で MMGN_FE 0.117→0.107、MaxNorm_FE 0.095→0.092、TraceNorm_FE 0.108→0.064（元の TraceNorm は 0.092、$\lambda=5$ では 0.076）でした。`opts.lambda` で変えられます。
- 計算時間：人工データ（p=1000, q=100）は MaxNorm 系と EB が支配的です。まず `nmc` を小さくして試してください。Jester は `TraceNorm_auto` / `MMGN_probit_auto` 内のフル SVD で大きなメモリを使うので、`nrow` で行数を減らせます。
- Octave でも動作確認しています（MATLAB 版の Statistics Toolbox 相当の関数が必要）。

## 順序変数版（ordered probit）

結果変数が k 段階の順序変数（1..k）のときの版です。流れは二値版と同じで、処置セルの Y(0) について各カテゴリの確率 P(Y0 = c) を補完します。

- **モデル：** Y_it = c ⇔ θ_c < M_it + ε_it ≤ θ_{c+1}、ε ~ N(0, σ²)、M_it = L_it + a_i + b_t +（共変量項）
- **ATT（カテゴリの番号の差）：** mean_{処置セル}(Y_it − E[Y0_it])
- **累積 ATT：** ATT_cum(c−1) = mean_{処置セル}(1{Y_it ≥ c} − P(Y0_it ≥ c))、c = 2..k。ATT はこれらの和になります。

### ファイルの置き場所

| 置き場所 | ファイル | 内容 |
|---|---|---|
| ルート | `causal_demo_ordered.m` | 人工データ（1 設定） |
| ルート | `causal_varying_conf_ordered.m` | 交絡の強さを変える |
| ルート | `causal_schizophrenia_ordered.m` | 統合失調症データ（4 段階のまま）。無作為化ベンチマークとプラセボ検証 |
| causal/ | `gen_causal_panel_ordered.m` | 人工データの生成（gen_causal_panel の潜在指標を k 段階にする。閾値の既定は等頻度、`gopt.theta` で指定可） |
| causal/ | `causal_methods_ordered.m`, `causal_metrics_ordered.m`, `causal_store_ordered.m`, `causal_summary_ordered.m` | 手法の実行・評価・保存・表示 |
| causal/ | `MMGN_FE_ordered.m`（`MMGN_FE_ordered_fit.m`）, `TraceNorm_FE_ordered.m`, `MaxNorm_FE_ordered.m` | 低ランク＋固定効果＋共変量の ordered probit |
| causal/ | `EB3_ordered.m`, `EB3_ordered_auto.m`, `EB3_ob_onestep.m`, `EB3_ordered_init.m`, `EB3_mean_step.m` | 共変量つきの順序 EB（EB2_ordered に EB3 の事前平均を入れたもの。X = [] なら EB2_ordered と同じ） |
| causal/ | `EB_ATT_draws_ordered.m` | EB の ATT の事後ドロー（信用区間） |
| causal/ | `fe_oprobit.m`, `cum_linear_ordered.m` | 固定効果つき ordered probit、累積指標による線形の補完 |
| causal/ | `ord_loglik.m`, `ord_probs.m`, `ord_mean.m`, `ord_thresholds.m`, `ord_init_thresholds.m`, `ord_start.m`, `ord_split.m` | 補助関数（対数尤度と勾配、閾値のニュートン法など） |

図と表は二値版と同じ `export_causal_results.m` / `export_causal_att.m` で保存します（順序版だけの指標 ATTcum_err, LIK_unobs, RPS_unobs も扱うようにしました）。

### 手法（`causal_methods_ordered.m`）

手法の名前は二値版と同じにしてあるので、図では同じ色で描かれます。

| 名前 | 順序版での中身 |
|---|---|
| Naive | 対照セルのカテゴリの頻度 |
| DiD / DiDX / MCNNM | 1{Y ≥ c} ごとに DiD_impute / MCNNM（線形）。ATT にはクリップ前の和（= Y の TWFE）を使う |
| DiDprobit / DiDprobitX | 二元固定効果つき ordered probit（`fe_oprobit`、リッジ `lambda_DiD` = 1e-2） |
| MMGN / TraceNorm / MaxNorm | ルートの `MMGN_ordered` / `TraceNorm_ordered` / `MaxNorm_ordered`（固定効果なし） |
| MMGN_FE / TraceNorm_FE / MaxNorm_FE | `*_FE_ordered`（ランク 0:max_rank をホールドアウトの対数尤度で選ぶ。0 は DiDprobit） |
| EB1 / EB2 | ルートの `EB1_ordered_auto` / `EB2_ordered_auto`（`mopt.EB_auto = false` なら `EB1_ordered` / `EB2_ordered` を `iter_EB` 回） |
| EB3 | `EB3_ordered_auto`（同上） |

- `*_FE_ordered` の閾値はすべて自由（罰則なし）にして、全体の水準を担わせています。固定効果にはリッジ（`mopt.lambda_FE` = 1）をかけます。θ_2 を固定すると、水準が罰則つきの a_i に入ってしまいます。統合失調症データでは、そのせいで観測の少ない個体の分布が歪みました。
- EB1 / EB2 / EB3 の閾値の扱いは EB1_ordered / EB2_ordered のままです。

### 評価指標（`causal_metrics_ordered.m`）

- **ATT の誤差：** bias, RMSE（ATT）、cumATT（累積 ATT の誤差の絶対値の平均）。
- **予測確率（処置セル）：** KL（`KL_ordered`）、Hellinger（`hellinger_bernoulli_ordered`）、log loss / LIK / accuracy / ECE（`calib_ordered`）、RPS。varying_p_ordered.m と同じ定義です。
- **その他：** cover / len（EB の信用区間）、time、rank、iter（EB の EM 回数 T*）。
- Oracle には真の P0 を使います。

### 動作確認（Octave、小規模）

- 人工データ（p = 150, q = 20, k = 5）とプラセボ検証で、全 15 手法と表の保存まで通しました。
- 統合失調症データの ATT はベンチマーク −0.604 に対して次のとおりです。

| 手法 | ATT |
|---|---|
| EB2 | −0.610 |
| DiD | −0.657 |
| MMGN_FE | −0.687 |
| MMGN | −0.714 |
| EB1 | −0.892 |
| TraceNorm | −1.100 |

- **プラセボ検証の乱数：** 手法の中（`*_auto`, `ord_split`, `MMGN_FE` など）で `rng(seed)` が呼ばれます。そのため、繰り返しの最初に乱数の種を置かないと、2 回目以降の偽の処置群がすべて同じになります。`causal_schizophrenia_ordered.m` では各回の最初に `rng(rep)` を置きました。
