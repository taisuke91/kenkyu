# EB_1bit_matrix_completion ファイルガイド

作成日: 2026-10-01

---

## 0. このプロジェクトは何か（3行まとめ）

- **テーマ**: 「1-bit 行列補完（1-bit matrix completion）」。0/1（好き/嫌い など）しか分からない行列の **欠けている部分を予測** する問題です。
- **提案手法**: **経験ベイズ（Empirical Bayes, EB）** による方法 `EB1` / `EB2`。モンテカルロ EM アルゴリズム（乱数で期待値を近似しながら繰り返し推定する方法）で、行列の列どうしの共分散 `SIGMA` を推定し、各セルが 1 になる確率を予測します。
- **比較実験**: 既存手法 **MMGN / TraceNorm / MaxNorm** と、人工データ（シミュレーション）と実データ（MovieLens, Jester）で性能を比較します。

### 用語ミニ解説

| 用語 | 意味 |
|---|---|
| 1-bit 行列補完 | 0/1 の観測しかない行列で、観測されていない要素を推定すること |
| probit モデル | `P(Y=1) = Φ(M)`（Φ は標準正規分布の累積分布関数 `normcdf`）で 0/1 を生成するモデル |
| 経験ベイズ (EB) | 事前分布のパラメータ（ここでは `mu`, `SIGMA`）をデータから推定するベイズ手法 |
| モンテカルロ EM | EM アルゴリズムの「期待値」部分を乱数サンプリングで近似する方法 |
| Hellinger 距離 / KL ダイバージェンス | 2 つの確率分布の「ずれ」を測る指標。小さいほど予測が正確 |
| ECE | Expected Calibration Error。予測確率が実際の正解率とどれだけ一致しているか |
| MEX ファイル | C 言語で書いて MATLAB から呼べるようにした高速化用バイナリ |

---

## 1. 結論：MATLAB で実行するの？

**はい、MATLAB で実行します。** すべての `.m` ファイルが MATLAB スクリプト/関数です（Python 等は含まれていません）。

### 必要なもの

1. **MATLAB 本体**（R2019a 以降。`readmatrix` を使うため）→ このPCには **MATLAB R2024a** がインストール済みです。
2. **Statistics and Machine Learning Toolbox**（必須）
   - `normcdf`, `normpdf`, `norminv`, `mvnrnd`, `randsample`, `unifrnd` がこのツールボックスの関数です。
   - ⚠️ **確認結果: このPCの MATLAB R2024a には未インストール**（`toolbox/stats` フォルダがありません）。
     MATLAB の「ホーム → アドオン → アドオンの入手」から追加してください（大学ライセンスなら通常無料で追加可能）。
3. Parallel Computing Toolbox（任意）: `varying_rho.m` が `parfor`（並列 for ループ）を使っています。無くても普通の `for` として動きます。

### 実行手順

1. MATLAB を起動する
2. 「現在のフォルダー」をこのプロジェクトのフォルダ（`EB_1bit_matrix_completion-main`）にする
3. コマンドウィンドウで実行する。まずは軽いものから:

```matlab
% 例: 実データ実験（1回だけ実行なので比較的早い）
movielens
% 結果は変数 accuracy_EB1, ECE_EB1 などとしてワークスペースに残る
```

> 注意: `demo1`, `demo2`, `varying_*` は **100 回の繰り返し × 5 手法** を行うため、**数時間〜数日** かかる可能性があります。試すときは先頭の `nmc = 100;` を `nmc = 2;` などに小さくしてから動かすと安全です。
> また、どのスクリプトも **結果をファイルに保存（`save`）したりグラフを描いたりしません**。実行後のワークスペース変数を自分で確認・保存する必要があります。

---

## 2. フォルダ全体の構成

```
EB_1bit_matrix_completion-main/
├── EB1.m, EB2.m                 ← ★提案手法（経験ベイズ）本体
├── MMGN.m, TraceNorm.m, MaxNorm.m ← 比較手法を同じ形で呼ぶための「ラッパー」
├── trandnorm.m                  ← 補助：切断正規分布の乱数
├── hellinger_bernoulli.m, KL_bernoulli.m ← 補助：評価指標
├── demo1.m, demo2.m             ← シミュレーション実験（基本設定）
├── varying_p.m / _rank / _rho / _s ← パラメータを変えるシミュレーション実験
├── movielens.m, jester.m        ← 実データ実験
├── movielens100K                ← データ：MovieLens 100K 評価データ
├── jester-data-1.xls            ← データ：Jester ジョーク評価データ
└── comparison_methods/          ← 比較手法の外部コード一式（他の研究者が作成）
    ├── MMGN/
    ├── Maxnorm/
    └── TraceNorm/
        └── 1BMC-1.2/            ← Davenport らのツールボックス
```

### 呼び出し関係

```
demo1 / demo2 / varying_* / movielens / jester   （実行するスクリプト）
   ├─ EB1 ──┐
   ├─ EB2 ──┴─ trandnorm
   ├─ MMGN ────── comparison_methods/MMGN/MMGN_probit_auto → MMGN_probit
   ├─ TraceNorm ─ comparison_methods/TraceNorm/TraceNorm_auto → 1BMC-1.2/spgSolver, projectKappaTau ...
   ├─ MaxNorm ─── comparison_methods/Maxnorm/MaxNorm_auto_modified → Max_norm_modified → proj
   └─ hellinger_bernoulli, KL_bernoulli（評価）
```

---

## 3. トップフォルダのファイル（研究の本体）

### 3.1 提案手法

| ファイル | 種類 | 内容 |
|---|---|---|
| `EB1.m` | 関数 | **経験ベイズ法その1（平均 0 版）**。`[SIGMA,pred_EB,cnt] = EB1(Y,nmc,max_iter,EPS_SIGMA)`。`Y` は 0/1 行列（未観測は `NaN`）。潜在行列 M の各行が `N(0, SIGMA)` に従うと仮定し、モンテカルロ EM で `SIGMA`（q×q）を推定。出力 `pred_EB` は各セルが 1 である確率の予測。 |
| `EB2.m` | 関数 | **経験ベイズ法その2（平均ありの版）**。`[mu,SIGMA,pred_EB,cnt] = EB2(Y,nmc,max_iter,EPS_mu,EPS_SIGMA)`。各行が `N(mu, SIGMA)` に従うとし、平均ベクトル `mu` も推定する。列ごとに偏り（例：人気の映画）がある場合に有利。 |

**EB1/EB2 の中身（1反復あたり）**
1. 観測が 1 のセルは潜在変数 Z を `(0, ∞)` の切断正規分布から、0 のセルは `(-∞, 0)` から、未観測セルは普通の正規分布からサンプリング（`trandnorm` を使用）
2. Z を条件として M を多変量正規分布 `mvnrnd` からサンプリング
3. これを `nmc` 回繰り返し、`normcdf(M)` の平均を予測確率、`M'*M` の平均を新しい `SIGMA` とする
4. `SIGMA` の変化が小さくなるか `max_iter` 回に達したら終了

### 3.2 比較手法のラッパー

いずれも入力 `(Y, ind_omega, sigma, max_rank)`、出力 `[pred, Mhat, rank]` に統一。0/1 を ±1 に、`NaN` を 0 に変換してから、`comparison_methods/` の本体を呼びます。ランクは 1〜`max_rank` から自動選択。

| ファイル | 内容 |
|---|---|
| `MMGN.m` | MMGN 法（Majorization-Minimization Gauss-Newton, Liu ら 2024）を呼ぶ |
| `TraceNorm.m` | TraceNorm 法（核ノルム制約, Davenport ら 2014）を呼ぶ |
| `MaxNorm.m` | MaxNorm 法（max ノルム制約, Cai & Zhou 2013）を呼ぶ |

### 3.3 補助関数

| ファイル | 内容 |
|---|---|
| `trandnorm.m` | **切断正規分布の乱数生成**。区間 `[a,b]` に制限された正規分布から逆関数法でサンプル。ツールボックス不要の自作実装。 |
| `hellinger_bernoulli.m` | ベルヌーイ分布 2 つの間の（二乗）Hellinger 距離を要素ごとに計算 |
| `KL_bernoulli.m` | ベルヌーイ分布 2 つの間の KL ダイバージェンスを要素ごとに計算 |

### 3.4 シミュレーション実験スクリプト

共通: 真の行列 M（低ランク）を作り → probit モデルで 0/1 行列を生成 → 一部だけ観測 → 各手法で予測 → 真の M と比較。各設定で `nmc = 100` 回繰り返し。
評価指標: 相対二乗誤差 `MSE_*`、Hellinger 距離 `hellinger_*`、未観測部分の Hellinger `hellinger_unobs_*`、KL `KL_*`, `KL_unobs_*`、計算時間 `time_*`。

| ファイル | 変える量 | 固定条件 | 備考 |
|---|---|---|---|
| `demo1.m` | なし（基本設定） | p=1000, q=100, ランク r=5, 観測率 ρ=0.5 | M は平均 0 の低ランク行列 |
| `demo2.m` | なし | demo1 と同じ | **M に列ごとの平均（-3〜3）を加えた版**。EB2 が有利になる設定。demo1 との差はこの 1 行のみ |
| `varying_p.m` | 行数 p = 200, 400, …, 1000 | q=100, r=5, ρ=0.5 | |
| `varying_rank.m` | 真のランク r = 1, 3, …, 15 | p=1000, q=100, ρ=0.5 | ⚠️ 下記の不具合あり |
| `varying_rho.m` | 観測率 ρ = 0.1, 0.3, …, 0.9 | p=1000, q=100, r=5 | `parfor` 使用。⚠️ 下記の不具合あり |
| `varying_s.m` | 信号の強さ s = 0.25, 0.5, …, 2 | p=1000, q=100, r=5, ρ=0.5 | |

### 3.5 実データ実験スクリプト

観測されている評価のうち **半分をランダムに隠し**、隠した部分を予測できるかを調べます（`rng('default')` で乱数固定、1 回のみ実行）。
評価指標: 予測の対数損失 `pred_obs_*` / `pred_unobs_*`、正解率 `accuracy_*`、較正誤差 `ECE_*`（10 区間）。

| ファイル | 使うデータ | 前処理 |
|---|---|---|
| `movielens.m` | `movielens100K` | 評価 4 以上を 1、それ未満を 0。評価数が 5 未満の映画は除外。行=映画, 列=ユーザー |
| `jester.m` | `jester-data-1.xls` | 評価 0 以上を 1、負を 0。`99` は未評価として `NaN` |

### 3.6 データファイル

| ファイル | 内容 |
|---|---|
| `movielens100K` | MovieLens 100K データ（約 1.9MB, 100,000 行のテキスト）。各行が `ユーザーID  映画ID  評価(1〜5)  タイムスタンプ`（タブ区切り） |
| `jester-data-1.xls` | Jester ジョーク評価データ（約 16MB の Excel）。1 列目がそのユーザーの評価数、2 列目以降が 100 個のジョークへの評価（-10〜10、`99`=未評価） |

---

## 4. `comparison_methods/` フォルダ（比較手法・外部コード）

Xiaoqian Liu 氏の MMGN リポジトリ（MIT ライセンス）をベースに、松田孟留氏が一部修正したもの。**研究の本体ではなく「比べる相手」** です。

| ファイル | 内容 |
|---|---|
| `README.txt` | このフォルダの説明。出典・ライセンス・修正点（MaxNorm を真の M なしでも動くように変更） |
| `LICENSE.txt` | MIT ライセンス文 |

### 4.1 `MMGN/`（MMGN 法）

| ファイル | 内容 |
|---|---|
| `README.txt` | 各関数の説明 |
| `MMGN_probit.m` | **probit モデル**でランク R を固定した MMGN 本体 |
| `MMGN_probit_auto.m` | ランク r を検証データで自動選択する版（**`MMGN.m` から呼ばれる**） |
| `MMGN_logist.m` / `MMGN_logist_auto.m` | ロジスティックモデル版（本研究では未使用） |
| `MMLM_probit.m` / `MMLM_probit_auto.m` | リッジ罰則付きの別バリエーション MMLM（未使用） |
| `obj_1bit.m` | 目的関数（負の対数尤度）の計算 |
| `Hellinger_dist.m` | Hellinger 距離（元リポジトリ版） |
| `demo.m` | MMGN 単体のデモ |
| `build_sparse.c` | 疎行列を高速に作る C コード（MEX のソース） |
| `build_sparse.mexw64` / `.so` / `.o` | 上記のコンパイル済みファイル（Windows 64bit 用 / Linux 用 / 中間ファイル）。**Mac 用（`.mexmaca64`）は無い**ので、必要なら MATLAB で `mex build_sparse.c` を実行してコンパイル |

### 4.2 `Maxnorm/`（MaxNorm 法）

| ファイル | 内容 |
|---|---|
| `README.txt` | 説明 |
| `Max_norm.m` | MaxNorm 本体（ランク固定、真の M が必要） |
| `Max_norm_modified.m` | **真の M が無くても動く修正版**（実データ用） |
| `MaxNorm_auto.m` | ランク自動選択版（元版） |
| `MaxNorm_auto_modified.m` | ランク自動選択の修正版（**`MaxNorm.m` から呼ばれる**） |
| `proj.m` | 行ノルムを上限 B 以下に射影する補助関数 |

### 4.3 `TraceNorm/`（TraceNorm 法）

| ファイル | 内容 |
|---|---|
| `README.txt` | 説明 |
| `TraceNorm_auto.m` | ランク自動選択付き TraceNorm（**`TraceNorm.m` から呼ばれる**） |

### 4.4 `TraceNorm/1BMC-1.2/`（Davenport らの 1-Bit Matrix Completion ツールボックス, GPL v3）

| ファイル | 内容 |
|---|---|
| `readme.txt` / `gpl-3.0.txt` | 説明 / GPL ライセンス文 |
| `spgSolver.m` | スペクトル射影勾配法ソルバー（最適化の中核） |
| `projectKappaTau.m` | 核ノルム球と最大値ノルム球への射影 |
| `projNucnorm.m` | 核ノルム球への射影 |
| `logObjectiveGeneral.m` | 負の対数尤度とその勾配 |
| `gausscdf.m` / `gausspdf.m` | 正規分布の CDF / PDF |
| `setOptions.m` | オプション構造体の設定 |
| `demo.m` | ツールボックスのデモ |
| `Experiment.m` / `syntheticSims.m` | 元論文の人工データ実験の再現用 |
| `movielens.m` | 元論文の MovieLens 実験（TFOCS が別途必要。トップの `movielens.m` とは別物） |
| `cache/*.mat`（約 80 個） | 元論文の実験結果キャッシュ。ファイル名 `Exp_観測率_サイズ_ランク_...` は実験条件を表す。本研究では使わない |
| `private/` | 内部用関数（SPGL1 由来）: `oneProjector.m`, `oneProjectorMex.m/.c`, `oneProjectorCore.c/.h`, `heap.c/.h`（ヒープソート）, `lsqr.m`（最小二乗ソルバー）, `ensure.m`（条件チェック）, `oneProjectorMex.mexglx/.mexmaci/.mexw32`（古い OS 向けコンパイル済み。現在の Mac では使われず `.m` 版が代わりに動く） |

---

## 5. 気づいた注意点・不具合（コードは未修正）

| 場所 | 内容 | 影響 |
|---|---|---|
| `varying_rho.m` 1行目 | `addpath(genpath('./comparison-methods'))` と **ハイフン** になっている（正しくは `comparison_methods`） | 比較手法の関数が見つからずエラーになる可能性（他のスクリプトを先に実行してパスが通っていれば動く） |
| `varying_rho.m` 111行目 | `hellinger_unobs_EB0` に代入（正しくは `hellinger_unobs_EB2`） | EB2 の未観測 Hellinger が記録されない。また `parfor` 内では未定義変数でエラーになる可能性 |
| `varying_rank.m` 95行目 | `EB1(Y,0,100,20)` と引数が 1 つ多く、出力名も `pred_EB0` | `EB1` の引数定義と合わずエラー、または `pred_EB1` 未定義エラー |
| `varying_rank.m` 冒頭 | 事前確保している変数名が `MSE_EB`, `MSE_EB0` で、ループ内の `MSE_EB1`, `MSE_EB2` と不一致 | 動作には影響しにくいが、結果配列が二重になる |
| `varying_*.m` | `MSE_LMF` などの LMF 用配列を用意しているが LMF 手法は呼ばれていない | 影響なし（使われない変数） |
| 全スクリプト | 結果の保存・図の作成コードが無い | 実行後に自分で `save('result.mat')` 等が必要 |
| EB1/EB2 | 反復ごとに `[cnt, rel_SIGMA]` を画面表示（セミコロン無し） | 意図的な進捗表示。動作に問題なし |
