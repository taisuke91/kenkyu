---
title: "MMGN の順序版：理論と実装"
subtitle: "1bit 版の MMGN をもとに、M = UV' と閾値 θ を 1 歩ずつ交互に更新する（コードつき）"
date: "2026-10-19"
header-includes:
  - \usepackage{etoolbox}
  - \AtBeginEnvironment{longtable}{\small}
---

# 0. まとめ

- **MMGN は順序版にできます。** 1bit 版（`comparison_methods/MMGN/MMGN_probit.m`）から変わるのは、次の 3 つだけです。
  1. GN で合わせにいく目標（**作業応答** $x$）の式
  2. 目的関数（`obj_1bit` を `obj_ordered` に替える）
  3. 閾値 θ の更新を、各反復の最後に 1 歩だけ足す
- MM の定数 $L=1/\sigma^2$、GN の最小二乗問題、PCG、直線探索（Armijo の条件）は、**1bit 版のまま使えます**。順序版の損失でも 2 階微分が $1/\sigma^2$ 以下になるからです（§2.2）。
- **二重ループにはしません。** 1 回の反復で、$(U,V)$ を GN で 1 歩、θ をニュートン法で 1 歩進めます。TraceNorm で問題になった「片方を固定して、もう片方を最後まで解き切る」ことはしないので、無駄が出ません（§2.5）。
- **新しく作るファイルは 4 つ**です。既存のファイルは変えません（名前も変えません）。
  - `MMGN_ordered.m`（リポジトリ直下。ほかの順序版と同じ呼び出し方のラッパー）
  - `comparison_methods/MMGN_ordered/MMGN_ordered_auto.m`（ランク選択）
  - `comparison_methods/MMGN_ordered/MMGN_probit_ordered.m`（ランク固定の本体）
  - `comparison_methods/MMGN_ordered/newton_theta.m`（θ のニュートン法）
- `movie_test.m` と `jester_ordered.m` には、呼び出しと評価の数行を足します（§3.6）。
- このノートのコードは、既存のコードを読んで書いた案です。MATLAB での実行の確認はしていません。§5 の確かめ方で、小さいサイズで動作を確認してから使ってください。

# 1. 1bit 版 MMGN のおさらい

## 1.1 ファイルの構成

1bit 版は、ほかの手法と同じく 3 層になっています。順序版もこの形にそろえます。

| 層 | 1bit 版（今あるもの） | 順序版（新しく作るもの） |
|----------|-----------|-----------|
| ラッパー（スクリプトから呼ぶ） | `MMGN.m` | `MMGN_ordered.m` |
| ランク選択 | `MMGN_probit_auto.m` | `MMGN_ordered_auto.m` |
| ランク固定の本体 | `MMGN_probit.m` | `MMGN_probit_ordered.m` と `newton_theta.m` |

## 1.2 1 回の反復の中身

MMGN は、$M=UV^\top$（$U$ は $m\times r$、$V$ は $n\times r$）として、観測セル $\Omega$ 上の負の対数尤度 $F(M)=\sum_{\Omega}\ell(M_{ij})$ を最小化します。1 回の反復は、次の 4 段階です（行番号は `MMGN_probit.m`）。

1. **作業応答をつくる**（102 行目）：$x=-\ell'(m)/L$。
2. **GN の最小二乗問題を PCG で解く**（112-118 行目）：$\Delta U V^\top+U\Delta V^\top$ を、$\Omega$ の上で $x$ に最小二乗で合わせます。
3. **直線探索**（132-155 行目）：$U+\alpha\Delta U$、$V+\alpha\Delta V$ で目的関数が十分に減るまで、$\alpha$ を 0.9 倍していきます。
4. **止まる条件**（166-176 行目）：目的関数の相対変化が `tol` 未満なら終了します。

なぜ 1 と 2 で最適化になるのかは、§2.3 で説明します。

# 2. 順序版の理論

## 2.1 損失と導関数

カテゴリは $1,\dots,K$ で、閾値は $\theta_0=-\infty<\theta_1<\dots<\theta_{K-1}<\theta_K=+\infty$ です（コードでは `theta(c+1)` が数式の $\theta_c$ で、`theta(1) = -Inf`、`theta(k+1) = Inf`）。$Y_{ij}=y$ の観測について、区間の上端と下端を次のようにおきます。

$$
u=\theta_y-m,\qquad l=\theta_{y-1}-m,\qquad P=\Phi_\sigma(u)-\Phi_\sigma(l)
$$

$\Phi_\sigma$ と $\phi_\sigma$ は、平均 0、標準偏差 $\sigma$ の正規分布の CDF と密度です（`normcdf(x,0,sigma)` と `normpdf(x,0,sigma)`）。1 つのセルの損失とその微分は、次のとおりです。

$$
\ell(m)=-\log P,\qquad
\ell'(m)=\frac{\phi_\sigma(u)-\phi_\sigma(l)}{P}
$$

$\ell'$ は、`logObjectiveJoint.m` の M の勾配 `(pu - pl) ./ P` と同じ式です。

## 2.2 $L=1/\sigma^2$ のままでよい理由

MM 法で使うのは、「各セルの損失を、今の点 $m_t$ のまわりの 2 次関数で上から押さえる」ことです。

$$
\ell(m)\le \ell(m_t)+\ell'(m_t)(m-m_t)+\frac L2(m-m_t)^2
$$

これは $\ell''\le L$ なら成り立ちます。順序版の損失では、次の式が成り立ちます（研究ノート §3.3）。

$$
\ell''(m)=\frac{1}{\sigma^2}\left(1-\frac{\mathrm{Var}[\varepsilon\mid l<\varepsilon\le u]}{\sigma^2}\right),\qquad \varepsilon\sim N(0,\sigma^2)
$$

正規分布をどんな区間で切っても、分散は元の $\sigma^2$ 以下です。そのため $0\le\ell''\le1/\sigma^2$ となり、**1bit 版と同じ $L=1/\sigma^2$**（`MMGN_probit.m:88`）がそのまま使えます。左側の $0\le\ell''$ は、損失が $m$ について凸であること（Pratt, 1981）を表しています。

## 2.3 作業応答 $x$ と、二値に戻ることの確認

上の 2 次関数を $\Omega$ 全体で足すと、定数を除いて次の形になります。

$$
\sum_{\Omega}\Bigl[\ell'(m_t)(m-m_t)+\frac L2(m-m_t)^2\Bigr]
=\frac L2\sum_{\Omega}\bigl(m-m_t-x\bigr)^2+\text{定数},\qquad
x=-\frac{\ell'(m_t)}{L}
$$

つまり、「$M$ の変化分を、$\Omega$ の上で $x$ に最小二乗で合わせる」問題になります。ここで $M$ の変化分を $\Delta U V^\top+U\Delta V^\top$ と線形化したものが GN の最小二乗問題で、この部分は 1bit 版とまったく同じです。順序版の作業応答は次のとおりです。

$$
x=\sigma^2\,\frac{\phi_\sigma(l)-\phi_\sigma(u)}{P}
$$

**二値に戻ることの確認**：$K=2$、$\theta=(-\infty,0,\infty)$ とします。

- $Y=2$（1bit の $+1$）：$u=\infty$、$l=-m$、$P=\Phi_\sigma(m)$ なので、$x=\sigma^2\phi_\sigma(m)/\Phi_\sigma(m)$。
- $Y=1$（1bit の $-1$）：$u=-m$、$l=-\infty$、$P=\Phi_\sigma(-m)$ なので、$x=-\sigma^2\phi_\sigma(m)/\Phi_\sigma(-m)$。

まとめると $x=\frac1L\,y\,\phi_\sigma(m)/\Phi_\sigma(ym)$（$y=\pm1$）で、`MMGN_probit.m:102` の式と一致します。

**直線探索もそのまま使える理由**：`MMGN_probit.m:140` の `dec = -L*sum(x.*g)` は、$-Lx=\ell'$ なので $\sum_\Omega\ell'(m)\,g$、つまり「目的関数の、探索方向への微分」です。この意味は順序版でも変わらないので、147 行目の Armijo の条件 `obj_new > obj_last + beta*alpha*dec` もそのまま使えます。

## 2.4 θ の更新：ニュートン法

$M$ を固定すると、$F(\theta)=-\sum_\Omega\log P$ は θ について**凸**です（Pratt, 1981）。そのうえ、動かす変数は $\theta_1,\dots,\theta_{K-1}$ の $K-1=4$ 個だけです。そこで、2 階微分まで使うニュートン法で更新します。

各観測は、上端の閾値 $\theta_y$ と下端の閾値 $\theta_{y-1}$ の 2 つにだけ効きます。$\phi_\sigma'(x)=-\frac{x}{\sigma^2}\phi_\sigma(x)$ を使うと、1 つの観測の寄与は次のとおりです。

$$
\frac{\partial F}{\partial\theta_y}\mathrel{+}=-\frac{\phi_\sigma(u)}{P},\qquad
\frac{\partial F}{\partial\theta_{y-1}}\mathrel{+}=\frac{\phi_\sigma(l)}{P}
$$

$$
\frac{\partial^2F}{\partial\theta_y^2}\mathrel{+}=\frac{\frac{u}{\sigma^2}\phi_\sigma(u)\,P+\phi_\sigma(u)^2}{P^2},\qquad
\frac{\partial^2F}{\partial\theta_{y-1}^2}\mathrel{+}=\frac{\phi_\sigma(l)^2-\frac{l}{\sigma^2}\phi_\sigma(l)\,P}{P^2},\qquad
\frac{\partial^2F}{\partial\theta_y\,\partial\theta_{y-1}}\mathrel{+}=-\frac{\phi_\sigma(u)\phi_\sigma(l)}{P^2}
$$

- 勾配は、`logObjectiveJoint.m` の θ の勾配と同じ式です（`accumarray` で閾値ごとに足し込みます）。
- ヘッセ行列は、隣どうしの閾値だけがつながる**三重対角行列**で、凸なので半正定値です。
- 更新は $\Delta=-H^{-1}\nabla F$ で、ステップ幅 $t$ を「順番が崩れない」「Armijo の条件を満たす」まで半分にしていきます。
- 端の $u=+\infty$、$l=-\infty$ では、MATLAB だと `Inf*0 = NaN` になるので、$u\phi_\sigma(u)$ と $l\phi_\sigma(l)$ は 0 にします。

**`update_theta.m` を使わない理由**：

1. 中に最大 1000 回の最急降下法のループがあります。MMGN の反復ごとに呼ぶと、TraceNorm と同じ「内側で解き切る」二重ループになります。
2. `@normcdf` を直接使っているので、$\sigma=1$ でしか正しくありません。
3. カテゴリごとのループで計算しています。ニュートン法なら、`accumarray` で 1 回なめるだけで済みます。

## 2.5 1 回の反復の流れと、目的関数が減る理由

```text
入力: Y（1..K、未観測は 0）、Omega、ランク r、sigma、U0・V0・theta の初期値
for t = 1, 2, ..., maxiters
  (1) 作業応答:  m = (U V')_Omega、u = theta_y - m、l = theta_{y-1} - m
                 x = sigma^2 * (phi_s(l) - phi_s(u)) ./ P
  (2) GN:        Omega 上の最小二乗  min || dU V' + U dV' - X ||^2  を PCG で解く
  (3) 直線探索:  U + a*dU、V + a*dV で、Armijo の条件を満たすまで a を 0.9 倍
  (4) θ:         M を固定して、ニュートン法を 1 歩（thetaSteps 回）
  (5) 終了判定:  目的関数の相対変化 < tol なら終わり
end
```

- (3) でも (4) でも、Armijo の条件によって目的関数は減ります（増えません）。目的関数は 0 以上なので、目的関数の値は収束します。$(U,V)$ については凸ではないので、1bit 版と同じく、行き着く先は停留点です。
- (3) は θ を固定したまま行い、(4) は $M$ を固定したまま行います。このように、変数のまとまりを 1 つずつ動かす方法を**ブロック座標降下法**といいます。

**なぜ二重ループにしないのか**：TraceNorm の旧版で無駄だったのは、「交互に更新すること」そのものではなく、**片方を固定して、もう片方を毎回最後まで解き切っていたこと**でした。θ の最適な値は $M$ によって変わるので、$M$ がまだ動いているうちに θ を正確に求めても、その多くは次の反復で捨てられます。MMGN の順序版は、どちらも 1 歩ずつしか進めないので、この無駄が出ません。

| | M の更新（1 反復あたり） | θ の更新（1 反復あたり） | 内側のループ |
|---------|-----------|-----------|------|
| TraceNorm（旧版） | SPG を 30 歩 | `update_theta`（最大 1000 回） | あり（二重） |
| TraceNorm（同時最適化） | SPG を 1 歩 | 同じ SPG の 1 歩 | なし |
| **MMGN 順序版** | **GN を 1 歩** | **ニュートン法を 1 歩** | **なし** |

**θ も GN の最小二乗に入れて同時に動かさない理由**：MM 法の 2 次関数による押さえは、各セルの $m$ について $L=1/\sigma^2$ という定数で成り立つものです。θ は、カテゴリ $c$ と $c+1$ の観測すべてに効くので、同じように定数で押さえると、その定数は観測の数に比例して非常に大きくなり、θ がほとんど動かなくなります。θ は 4 次元しかないので、正確な 2 階微分を使うニュートン法を別に 1 歩行うほうが、簡単で速くなります。

## 2.6 初期値

- **θ の初期値**：$M=0$ としたときの閾値です。学習用データの累積相対度数を $\hat F_c$ とすると、$\theta_c=\sigma\,\Phi^{-1}(\hat F_c)$ です（$\sigma=1$ なら、`TraceNorm_ordered_auto.m:83-96` と同じ）。$\hat F_c$ を $[10^{-3},\,1-10^{-3}]$ に収めて、観測のないカテゴリがあっても $\pm\infty$ にならないようにします（研究ノートの B-15）。
- **$U$ と $V$ の初期値**：観測セルを、$M=0$ のときの潜在変数の平均 $s_c=\mathbb E[Z\mid Y=c]$ に置き換えた行列を SVD します（研究ノートの C-16）。
  $$
  s_c=\sigma^2\,\frac{\phi_\sigma(\theta_{c-1})-\phi_\sigma(\theta_c)}{\Phi_\sigma(\theta_c)-\Phi_\sigma(\theta_{c-1})}
  $$
  1 から 5 の値をそのまま SVD すると、θ（およそ $\pm1.5$）と大きさが合いません。$s_c$ なら同じ尺度になります。二値なら $s=\pm\phi(0)/0.5\approx\pm0.80$ で $\pm1$ に比例するので、1bit 版の初期化（$\pm1$ と 0 の行列の SVD、`MMGN_probit_auto.m:94`）と同じ形です。
- SVD には**学習用データだけ**を使います（研究ノートの C-15）。`MMGN_probit_auto.m:94` は検証用データまで含めた `Y` を SVD していますが、順序版ではこれを直します。

# 3. 実装

## 3.1 作るファイル

| ファイル | 置き場所 | 内容 |
|---------|---------|----------|
| `MMGN_probit_ordered.m` | `comparison_methods/MMGN_ordered/` | ランク固定の本体（§3.2） |
| `newton_theta.m` | `comparison_methods/MMGN_ordered/` | θ のニュートン法（§3.3） |
| `MMGN_ordered_auto.m` | `comparison_methods/MMGN_ordered/` | ランク選択と初期化（§3.4） |
| `MMGN_ordered.m` | リポジトリ直下 | スクリプトから呼ぶラッパー（§3.5） |

- `comparison_methods/MMGN_ordered/` は新しいフォルダです。スクリプトの 1 行目（`addpath(genpath(...))`）で、パスに入ります。
- ほかに、既存の `probInterval.m`（直下）と `obj_ordered.m`（`comparison_methods/Maxnorm_ordered/`）を使います。どちらも変更しません。
- 4 つの名前は、今のリポジトリのどこにも使われていないことを確認済みです。念のため、MATLAB でも `which -all newton_theta` などで確かめてください。

## 3.2 `MMGN_probit_ordered.m`：ランク固定の本体

`MMGN_probit.m` との違いは、次のとおりです。

| `MMGN_probit.m` の行 | 順序版での扱い |
|-------|--------------|
| 1（引数） | `k` と `theta` を加える。真の行列 `M` と `relerr` はなくす（実データには真の M がないため） |
| 51-52、71-75、105-111、166-171 | `solver` は PCG、`stopping` は `'objective'`（目的関数の相対変化）だけにする。LSQR は MEX ファイル `build_sparse` が必要で、Mac 用のもの（`.mexmaca64` など）がない |
| 64-65 | `y` は 1..k のまま。`d` は使わない |
| 68-69、113 | `speye` の行列 `P` は作らず、`X(obs) = x` で同じ行列を作る |
| 83、146、153 | `obj_1bit(d, m, f)` を `obj_ordered(y, k, theta, m, f)` に替える |
| 88 | `L = 1/sigma^2` のまま |
| 102 | 作業応答を順序版の式に替える（§2.3） |
| 140、147 | `dec` と Armijo の条件はそのまま |
| 155 のあと | θ のニュートン法を足す（§2.4） |

```matlab
function [U, V, theta, relchange, obj, alphas, nBacktracks] = ...
    MMGN_probit_ordered(Y, k, ind_omega, sigma, R, U0, V0, theta, varargin)
% MMGN の順序プロビット版（ランク R を固定）。MMGN_probit.m をもとに、作業応答と目的関数を
% 順序版に替え、各反復の最後に閾値 theta をニュートン法で更新する
%
% Y         : 観測値 1..k の行列。未観測は 0（m×n）
% k         : カテゴリの数
% ind_omega : あてはめに使うセルの指示ベクトル（列優先の vec）
% sigma     : ノイズの標準偏差（既知）
% R         : ランク
% U0, V0    : U と V の初期値（m×R、n×R）
% theta     : 閾値の初期値（(k+1)×1。theta(1) = -Inf、theta(k+1) = Inf）
% varargin  : 'tol'、'maxiters'、'alpha0'（MMGN_probit.m と同じ）と、
%             'thetaSteps'（1 反復あたりのニュートン法の回数。既定 1。0 なら θ を動かさない）

%% パラメータ
params = inputParser;
params.addParameter('tol', 1e-4, @isscalar);
params.addParameter('maxiters', 1e2, @(x) isscalar(x) & x > 0);
params.addParameter('alpha0', 1, @isscalar);
params.addParameter('thetaSteps', 1, @(x) isscalar(x) & x >= 0);
params.parse(varargin{:});
tol = params.Results.tol;
maxiters = params.Results.maxiters;
alpha0 = params.Results.alpha0;
thetaSteps = params.Results.thetaSteps;

%%
[m, n] = size(Y);
obs = ind_omega > 0;
y = Y(obs);                          % 観測値 1..k（1bit 版のように ±1 にはしない）

f      = @(x) normcdf(x,0,sigma);
fprime = @(x) normpdf(x,0,sigma);

%% 初期化
Mhat_last = U0*V0';
mhat_last = Mhat_last(obs);
obj_last = obj_ordered(y, k, theta, mhat_last, f);

beta = 0.5;
gamma = 0.9;
L = 1/sigma^2;                       % 順序版でも ℓ'' <= 1/sigma^2 なので、1bit 版と同じ値

obj = nan(maxiters, 1);
relchange = nan(maxiters, 1);
alphas = nan(maxiters, 1);
nBacktracks = nan(maxiters, 1);

%% メインのループ
for iter = 1:maxiters
    %=== (1) 作業応答 x = -ℓ'(m)/L
    u = theta(y+1) - mhat_last;      % 区間の上端
    l = theta(y) - mhat_last;        % 区間の下端
    P = probInterval(u, l, f);       % 区間の確率（裾でも桁落ちしない）
    x = (1/L) * (fprime(l) - fprime(u)) ./ P;

    %=== (2) GN：Omega 上の最小二乗を PCG で解く（MMGN_probit.m と同じ）
    X = zeros(m, n);
    X(obs) = x;
    A1 = X*V0;
    A2 = U0'*X;
    b = [A1(:); A2(:)];
    [eta, ~] = pcg(@afun, b, 1e-2);
    dU = reshape(eta(1:m*R), [m, R]);
    dV = reshape(eta(m*R+1:end), [R, n])';

    %=== (3) 直線探索（Armijo の条件。MMGN_probit.m と同じ）
    alpha = alpha0;
    U1 = U0 + alpha*dU;
    V1 = V0 + alpha*dV;
    G = dU*V0' + U0*dV';
    g = G(obs);
    dec = -L*sum(x.*g);              % 探索方向への微分（-L*x = ℓ'(m) なので）
    nBacktrack = 0;
    Mhat = U1*V1';
    mhat = Mhat(obs);
    obj_new = obj_ordered(y, k, theta, mhat, f);
    while (obj_new > obj_last + beta*alpha*dec) && (nBacktrack <= 100)
        alpha = gamma*alpha;
        U1 = U0 + alpha*dU;
        V1 = V0 + alpha*dV;
        Mhat = U1*V1';
        mhat = Mhat(obs);
        obj_new = obj_ordered(y, k, theta, mhat, f);
        nBacktrack = nBacktrack + 1;
    end

    %=== (4) θ の更新：M を固定して、ニュートン法を thetaSteps 回
    if thetaSteps > 0
        [theta, obj_new] = newton_theta(y, mhat, theta, k, f, fprime, sigma, thetaSteps);
    end

    obj(iter) = obj_new;
    alphas(iter) = alpha;
    nBacktracks(iter) = nBacktrack;

    %=== (5) 目的関数の相対変化が小さければ終わり
    relchange(iter) = abs((obj_last - obj_new) / (obj_last + eps));
    if relchange(iter) < tol
        break;
    end

    U0 = U1;
    V0 = V1;
    mhat_last = mhat;
    obj_last = obj_new;
end

    function yy = afun(v)
        % J'J とベクトル v の積（MMGN_probit.m の afun と同じ。U0、V0 は今の値を使う）
        X1 = reshape(v(1:(m*R)), [m, R]);
        X2 = reshape(v((m*R+1):end), [R, n]);
        AA = X1*V0' + U0*X2;
        A3 = reshape(obs .* AA(:), [m, n]);
        yy = [reshape(A3*V0, [], 1); reshape(U0'*A3, [], 1)];
    end

U = U1;
V = V1;
obj = obj(1:iter);
relchange = relchange(1:iter);
alphas = alphas(1:iter);
nBacktracks = nBacktracks(1:iter);
end
```

- `afun` は、関数の中に入れ子にした関数（**入れ子関数**）です。外側の `U0`、`V0`、`obs`、`m`、`n`、`R` を、そのときの値で使います。元のコードと同じ作りです。
- `afun` の引数の名前を、元の `x` から `v` に変えています。外側の作業応答 `x` と名前が重ならないようにするためです（計算の中身は同じです）。
- `[eta, ~] = pcg(...)` のように 2 つ目の出力を受け取ると、PCG が上限の回数（既定は 20 回）で止まっても警告を出しません。元のコードと同じ動きです。

## 3.3 `newton_theta.m`：θ のニュートン法

```matlab
function [theta, F] = newton_theta(y, m, theta, k, f, fprime, sigma, nsteps)
% M を固定して、閾値 theta(2:k) をニュートン法で nsteps 回更新する
% 目的関数 F = -sum(log P) は θ について凸で、ヘッセ行列は三重対角
% y      : 観測値（1..k の列ベクトル）
% m      : 観測セルの M（列ベクトル。y と同じ並び）
% theta  : (k+1)×1（theta(1) = -Inf、theta(k+1) = Inf）
% f      : ノイズの CDF、fprime : その微分（どちらも sigma つき）
% F      : 更新後の負の対数尤度（obj_ordered と同じ値）
    free = (2:k)';                   % 動かす閾値（両端の ±Inf は動かさない）
    F = [];
    for it = 1:nsteps
        [F, g, H] = objGradHess(y, m, theta, k, f, fprime, sigma);
        gf = g(free);
        step = -(H(free,free) + 1e-10*eye(k-1)) \ gf;   % ニュートン方向（下り方向）
        t = 1;
        accepted = false;
        while t > 1e-10
            cand = theta;
            cand(free) = theta(free) + t*step;
            if all(diff(cand) > 0)   % 順番が崩れないこと
                F_new = objGradHess(y, m, cand, k, f, fprime, sigma);
                if F_new <= F + 1e-4 * t * (gf' * step)  % Armijo の条件
                    accepted = true;
                    break
                end
            end
            t = t/2;
        end
        if ~accepted
            break
        end
        theta = cand;
        F = F_new;
        if max(abs(t*step)) < 1e-8
            break
        end
    end
    if isempty(F)                    % nsteps = 0 のとき
        F = objGradHess(y, m, theta, k, f, fprime, sigma);
    end
end

function [F, g, H] = objGradHess(y, m, theta, k, f, fprime, sigma)
% F = -sum(log P) と、θ についての勾配 g・ヘッセ行列 H（(k+1)×(k+1)。使うのは 2:k）
    u = theta(y+1) - m;              % 区間の上端
    l = theta(y) - m;                % 区間の下端
    P = probInterval(u, l, f);
    F = -sum(log(P));
    if nargout > 1
        pu = fprime(u);              % u = Inf のときは 0
        pl = fprime(l);              % l = -Inf のときは 0
        upu = u .* pu;  upu(isinf(u)) = 0;   % Inf*0 = NaN を避ける
        lpl = l .* pl;  lpl(isinf(l)) = 0;
        % 勾配：上端の閾値には -pu/P、下端の閾値には +pl/P（logObjectiveJoint と同じ）
        g = accumarray(y+1, -pu./P, [k+1 1]) + accumarray(y, pl./P, [k+1 1]);
        % ヘッセ行列：上端どうし、下端どうし、上端と下端の組（§2.4 の式）
        huu = (upu/sigma^2 .* P + pu.^2) ./ P.^2;
        hll = (pl.^2 - lpl/sigma^2 .* P) ./ P.^2;
        hul = -pu .* pl ./ P.^2;
        hdiag = accumarray(y+1, huu, [k+1 1]) + accumarray(y, hll, [k+1 1]);
        hoff  = accumarray(y, hul, [k+1 1]);  % (y, y+1) 成分
        H = diag(hdiag) + diag(hoff(1:k), 1) + diag(hoff(1:k), -1);
    end
end
```

- 1 回のニュートン法で、勾配とヘッセ行列の計算に観測を 1 回、直線探索に 1〜2 回なめるだけです。計算量は $O(|\Omega|)$ で、GN の 1 歩に比べると十分に小さくなります。
- `diff(cand) > 0` は、両端の `-Inf` と `Inf` を含めて「小さい順に並んでいるか」を確かめています（`a - (-Inf) = Inf > 0` なので、両端は必ず通ります）。
- `1e-10*eye(k-1)` は、観測のないカテゴリがあってヘッセ行列が特異（逆行列がない状態）に近いときの保険です。ふだんは結果に影響しません。
- 研究ノート C-18 (d) の `update_theta` のニュートン法版と同じ考え方です。こちらは $\sigma$ を引数で受け取り、MC サンプルのループがない（`nmc = 1` に当たる）形にしています。

## 3.4 `MMGN_ordered_auto.m`：ランク選択と初期化

`MMGN_probit_auto.m` と同じ流れです。観測を 80/20 に分け、ランクの候補ごとに学習用データであてはめて、検証用データの対数尤度がいちばん大きいランクを選びます。最後に、選んだランクで観測すべてにあてはめ直します。

```matlab
function [U, V, rhat, theta, outs] = MMGN_ordered_auto(Y, k, ind_omega, sigma, opts)
% MMGN の順序プロビット版。ランク r を観測の 80/20 の分割で選び（検証用の対数尤度が最大のもの）、
% 選んだ r で観測すべてにあてはめ直す（MMGN_probit_auto.m と同じ流れ）
%
% Y         : 観測値 1..k の行列。未観測は 0
% k         : カテゴリの数
% ind_omega : 観測の指示ベクトル（列優先の vec）
% sigma     : ノイズの標準偏差（既知）
% opts      : rSeq、maxiters、tol、alpha0、thetaSteps、seed、rate（既定値は setDefaults）
%
% U, V      : Mhat = U*V'
% rhat      : 選んだランク
% theta     : 閾値（(k+1)×1。theta(1) = -Inf、theta(k+1) = Inf）
% outs      : CVloglik（ランクの候補ごとの検証用の対数尤度）、obj（最後のあてはめの目的関数の列）
    if ~exist('opts','var')
        opts = [];
    end
    opts = setDefaults(opts);
    rSeq = opts.rSeq;
    numR = length(rSeq);
    mmgnArgs = {'maxiters', opts.maxiters, 'tol', opts.tol, ...
                'alpha0', opts.alpha0, 'thetaSteps', opts.thetaSteps};

    f = @(x) normcdf(x,0,sigma);
    [m, n] = size(Y);

    outs = [];
    outs.CVloglik = nan(numR, 1);

    %% 学習用と検証用に分ける（MMGN_probit_auto.m と同じ）
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n, 1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n, 1);
    ind_test(loc_test) = 1;
    d = Y(ind_test > 0);             % 検証用の観測値

    %% θ の初期値：M = 0 としたときの閾値（学習用データの累積相対度数から）
    cumfreq = cumsum(accumarray(Y(loc_train), 1, [k 1])) / numel(loc_train);
    cumfreq = min(max(cumfreq(1:k-1), 1e-3), 1 - 1e-3);   % ±Inf にしない（B-15）
    theta_init = [-Inf; sigma*norminv(cumfreq); Inf];
    for c = 3:k                      % 同じ値（または逆転）があれば、少し大きくする
        if theta_init(c) <= theta_init(c-1)
            theta_init(c) = theta_init(c-1) + 1e-3;
        end
    end

    %% U と V の初期値：潜在スコア s_c = E[Z | Y = c]（M = 0 のとき）を入れた行列の SVD
    s = sigma^2 * (normpdf(theta_init(1:k),0,sigma) - normpdf(theta_init(2:k+1),0,sigma)) ./ ...
        (normcdf(theta_init(2:k+1),0,sigma) - normcdf(theta_init(1:k),0,sigma));
    Y_score = zeros(m, n);
    Y_score(loc_train) = s(Y(loc_train));   % 学習用だけ。検証用と未観測は 0（C-15、C-16）
    [UU, S, VV] = svd(Y_score, 'econ');

    rhat = rSeq(1);
    mll = -inf;
    U00 = UU(:, 1:rhat)*sqrt(S(1:rhat, 1:rhat));
    V00 = VV(:, 1:rhat)*sqrt(S(1:rhat, 1:rhat));
    theta_best = theta_init;

    %% ランクの候補ごとに、学習用データであてはめて、検証用データで比べる
    for rank_cand = 1:numR
        r = rSeq(rank_cand);
        U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
        V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));
        [U, V, theta] = MMGN_probit_ordered(Y, k, ind_train, sigma, r, U0, V0, ...
                                            theta_init, mmgnArgs{:});
        Mhat = U*V';
        outs.CVloglik(rank_cand) = -obj_ordered(d, k, theta, Mhat(ind_test>0), f);
        if outs.CVloglik(rank_cand) > mll
            rhat = r;
            mll = outs.CVloglik(rank_cand);
            U00 = U;
            V00 = V;
            theta_best = theta;
        end
    end

    %% 選んだ rhat で、観測すべてにあてはめ直す（選んだときの解から続ける）
    [U, V, theta, ~, outs.obj] = MMGN_probit_ordered(Y, k, ind_omega, sigma, rhat, ...
                                                     U00, V00, theta_best, mmgnArgs{:});
end

function opts = setDefaults(opts)
    if ~isfield(opts, 'rSeq'),       opts.rSeq = 1:5;       end
    if ~isfield(opts, 'maxiters'),   opts.maxiters = 100;   end
    if ~isfield(opts, 'tol'),        opts.tol = 1e-4;       end
    if ~isfield(opts, 'alpha0'),     opts.alpha0 = 1;       end
    if ~isfield(opts, 'thetaSteps'), opts.thetaSteps = 1;   end
    if ~isfield(opts, 'seed'),       opts.seed = 2022;      end
    if ~isfield(opts, 'rate'),       opts.rate = 0.8;       end
end
```

- 既定値（`maxiters = 100`、`tol = 1e-4`、`seed = 2022`、`rate = 0.8`）は、`MMGN_probit_auto.m` と同じです。
- 1bit 版にあった `outs.Mcell`（ランクの候補ごとの $\hat M$）は保存しません。Jester（24983×100）でランクの候補が 10 個だと、それだけで約 200MB になるためです。
- `setDefaults` は、このファイルの中だけで使う関数（**ローカル関数**）です。`MMGN_probit_auto.m` の中にある同じ名前の関数とはぶつかりません。

## 3.5 `MMGN_ordered.m`：ラッパー

`MaxNorm_ordered.m` と同じ呼び出し方、同じ返り値の形（予測は $p\times q\times k$ の配列）にします。

```matlab
function [pred_MMGN,Mhat_MMGN,rank_MMGN,theta] = MMGN_ordered(Y,k,ind_omega,sigma,max_rank)
    opts = [];
    opts.rSeq = 1:max_rank;
    X = Y;
    X(isnan(Y)) = 0;
    p = size(Y,1);
    q = size(Y,2);
    [U,V,rank_MMGN,theta] = MMGN_ordered_auto(X,k,ind_omega,sigma,opts);
    Mhat_MMGN = U*V';
    pred_MMGN = zeros(p,q,k);
    for i = 1:k
        pred_MMGN(:,:,i) = probInterval(theta(i+1)-Mhat_MMGN, theta(i)-Mhat_MMGN, ...
                                        @(x) normcdf(x,0,sigma));
    end
end
```

## 3.6 `movie_test.m` と `jester_ordered.m` に足すもの

**呼び出し**（`movie_test.m` では 32-35 行目の TraceNorm_ordered のブロックの後、`jester_ordered.m` では 36-39 行目の EB2_ordered のブロックの後）：

```matlab
% MMGN_ordered
t0 = tic;
[pred_MMGN_ordered,Mhat_MMGN_ordered,rank_MMGN_ordered,theta_MMGN_ordered] = ...
    MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
time_MMGN_ordered = toc(t0);
```

**評価**：EB1_ordered の行と同じ形の行を、それぞれの並びに足します（行番号は `movie_test.m`）。

```matlab
% 48-51 行目の並び
pred_loss_MMGN_ordered = zeros(p,q);

% 58-59 行目の並び（for のループの中）
pred_loss_MMGN_ordered(i,j) = -log(pred_MMGN_ordered(i,j,Y0(i,j)));

% 68-71 行目の並び
pred_obs_MMGN_ordered = mean(pred_loss_MMGN_ordered(obs==1));
pred_unobs_MMGN_ordered = mean(pred_loss_MMGN_ordered(obs==0 & obs0==1));

% 78-81 行目の並び
[~, yhat_MMGN_ordred] = max(pred_MMGN_ordered, [], 3);
accuracy_MMGN_ordered = mean(yhat_MMGN_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));

% 84-87 行目の並び
result_MMGN_ordered = zeros(5,5);

% 97-101 行目の並び（for のループの中）
temp = pred_MMGN_ordered(:,:,j);
result_MMGN_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));
```

```matlab
% 108-115 行目の並び
calib_MMGN = zeros(4,nbin);
cnt_MMGN = zeros(4,nbin);

% 140-153 行目の並び（for のループの中）
F = cumsum(pred_MMGN_ordered(i,j,:));
for k = 1:4
    bin = min(nbin, max(1,ceil(F(k)*nbin)));
    answer = double(Y0(i,j) <= k);
    calib_MMGN(k,bin) = calib_MMGN(k,bin) + F(k) - answer;
    cnt_MMGN(k,bin) = cnt_MMGN(k,bin) + 1;
end

% 160-163 行目の並び
ECE_MMGN = sum(abs(calib_MMGN),2) ./ sum(cnt_MMGN,2);
ECE_MMGN_mean = mean(ECE_MMGN);
```

**ついでに直すところ（今の `movie_test.m`）**：160 行目と 162 行目の分母が `sum(cnt,2)` のままですが、`cnt` という変数は今はありません（手法ごとに `cnt_EB1`、`cnt_EB2` に分けたため）。このままだとエラーで止まるので、それぞれ `sum(cnt_EB1,2)`、`sum(cnt_EB2,2)` にしてください。コメントアウトされている 156 行目と 158 行目も、`cnt_Max`、`cnt_Trace` にしておくと、戻したときにそのまま動きます。

`jester_ordered.m` の ECE（79-84 行目）はまだ途中なので（研究ノートの A-5）、`movie_test.m` の 106-163 行目と同じ形で書くのがおすすめです。

# 4. 計算量：TraceNorm との比べ方

| | 1 回の反復の主な計算 | SVD |
|---------|------------------|------|
| MMGN 順序版 | PCG（最大 20 回）の中の行列の積 $O(mnr)$、直線探索の $UV^\top$、θ の $O(\lvert\Omega\rvert)$ | 初期化の 1 回だけ |
| TraceNorm 順序版 | 射影のたびのフル SVD $O(mn\min(m,n))$ | 毎回 |

- **MovieLens**（$1349\times943$、`max_rank = 2`）：MMGN の 1 回の反復は、PCG が 20 回まで回っても約 $3\times10^8$ 回の演算です。TraceNorm の SVD 1 回（約 $10^{10}$ 回）より 1〜2 桁小さくなります。
- **Jester**（$24983\times100$、`max_rank = 10`）：$\min(m,n)=100$ と小さいので SVD が軽く（約 $10^9$ 回）、$r=10$ では MMGN の 1 回の反復（PCG が 20 回まで回ると約 $3\times10^9$ 回）と同じくらいか、MMGN のほうが重くなることもあります。差がつくのは**反復の回数**です。MMGN の上限は 100 回（既定値）です。TraceNorm は、`TraceNorm_ordered.m:3` の `options.iterations = 1e4` が、そのまま SVD の回数の上限になります。
- **TraceNorm の反復の上限について**：同時最適化にしたので、`options.iterations` は「1 回の `spgSolver` で何歩まで進めるか」の意味になりました。`1e4` のままだと、ランクの候補 1 つにつき最大 1 万回の SVD になります。TraceNorm のノート §3.6 のとおり、300 くらいから試すのがおすすめです。

# 5. 確かめ方（小さいサイズで、数秒で終わります）

**(1) 作業応答 $x$ が正しいか**（差分による確認と、二値との一致）：

```matlab
sigma = 1;  L = 1/sigma^2;  k = 5;
f = @(x) normcdf(x,0,sigma);  fp = @(x) normpdf(x,0,sigma);
theta = [-Inf; -1.5; -0.5; 0.5; 1.5; Inf];
y = randi(k, 20, 1);  m = randn(20, 1);
P = probInterval(theta(y+1) - m, theta(y) - m, f);
x = (1/L) * (fp(theta(y) - m) - fp(theta(y+1) - m)) ./ P;
h = 1e-6;  xnum = zeros(size(m));
for j = 1:numel(m)
    e = zeros(size(m));  e(j) = h;
    xnum(j) = -(obj_ordered(y,k,theta,m+e,f) - obj_ordered(y,k,theta,m-e,f)) / (2*h) / L;
end
max(abs(x - xnum))           % 1e-6 程度以下なら正しい

% 二値（k = 2、theta = [-Inf; 0; Inf]）で、MMGN_probit.m:102 の式と一致するか
theta2 = [-Inf; 0; Inf];  y2 = randi(2, 20, 1);  ypm = 2*y2 - 3;   % 1 → -1、2 → +1
P2 = probInterval(theta2(y2+1) - m, theta2(y2) - m, f);
x_ord = (1/L) * (fp(theta2(y2) - m) - fp(theta2(y2+1) - m)) ./ P2;
x_bin = (1/L) * ypm .* fp(m) ./ f(ypm .* m);
max(abs(x_ord - x_bin))      % 1e-12 程度
```

**(2) `newton_theta` が θ の最適解に着くか**（収束後の勾配がほぼ 0 か。(1) の `k`、`f`、`fp`、`sigma`、`h` をそのまま使います）：

```matlab
n0 = 2000;  m = randn(n0, 1);
y = discretize(m + randn(n0, 1), [-Inf -1.5 -0.5 0.5 1.5 Inf]);
theta0 = [-Inf; -1; 0; 1; 2; Inf];
[th, F] = newton_theta(y, m, theta0, k, f, fp, sigma, 50);
gnum = zeros(k-1, 1);
for c = 2:k
    e = zeros(k+1, 1);  e(c) = h;
    gnum(c-1) = (obj_ordered(y,k,th+e,m,f) - obj_ordered(y,k,th-e,m,f)) / (2*h);
end
max(abs(gnum))               % 1e-4 程度以下なら最適
th(2:k)'                     % 真の値 [-1.5 -0.5 0.5 1.5] に近い
abs(F - obj_ordered(y,k,th,m,f))   % ほぼ 0（同じ値を返しているか）

% σ = 1 なら、今の update_theta と同じ答えになるはず
th_old = update_theta(y, m, theta0, k, true(n0,1), 1, n0);
max(abs(th_old(2:k) - th(2:k)))    % 1e-3 程度以下
```

**(3) $k=2$ で θ を動かさないとき、1bit 版の `MMGN_probit` と同じ結果になるか**：

```matlab
rng(1);
m0 = 60;  n0 = 40;  R = 2;
Ypm = sign(randn(m0,R)*randn(R,n0) + randn(m0,n0));   % ±1
ind = double(rand(m0*n0,1) < 0.5);
Ypm(ind==0) = 0;                     % 1bit 版の形式（未観測は 0）
Y12 = (Ypm + 3)/2;  Y12(ind==0) = 0; % 順序版の形式（-1 → 1、+1 → 2、未観測は 0）
[UU,S,VV] = svd(Ypm);
U0 = UU(:,1:R)*sqrt(S(1:R,1:R));  V0 = VV(:,1:R)*sqrt(S(1:R,1:R));
[Ub, Vb] = MMGN_probit(Ypm, ind, 1, R, U0, V0, zeros(m0,n0));
[Uo, Vo] = MMGN_probit_ordered(Y12, 2, ind, 1, R, U0, V0, [-Inf; 0; Inf], 'thetaSteps', 0);
norm(Ub*Vb' - Uo*Vo', 'fro') / norm(Ub*Vb', 'fro')    % 1e-6 程度以下なら一致
```

- `MMGN_probit` には真の行列として `zeros` を渡しているので、中の `relerr` は `Inf` になりますが、結果には影響しません。
- 確率の計算の丸め誤差の違い（`probInterval` と `1 - f`）で、まれに止まる反復が 1 回ずれることがあります。その場合でも、差は小さいはずです。

**(4) 小さい人工データで全体を通す**（目的関数が単調に減るか、ランクと θ が妥当か）：

```matlab
rng(2);
p0 = 200;  q0 = 150;  r0 = 3;
Mtrue = randn(p0,r0) * randn(r0,q0) / sqrt(r0);
Y0s = discretize(Mtrue + randn(p0,q0), [-Inf -1.5 -0.5 0.5 1.5 Inf]);
obs_s = rand(p0,q0) < 0.3;
Xs = Y0s;  Xs(~obs_s) = 0;
tic;
[U, V, rhat, theta_s, outs] = MMGN_ordered_auto(Xs, 5, double(obs_s(:)), 1, struct('rSeq', 1:6));
toc
rhat                          % 3 前後
theta_s(2:5)'                 % [-1.5 -0.5 0.5 1.5] に近い
outs.CVloglik'                % r = 3 あたりで最大になる
all(diff(outs.obj) <= 1e-10 * abs(outs.obj(1:end-1)))   % 1（単調に減っている）
```

最後に、`MMGN_ordered` を通して `sum(pred, 3)` がすべて 1 になること（確率の合計）も確かめてください。

# 6. 注意点

1. **$\sigma$ について**：今のスクリプトは `sigma = 1` です。このノートのコードは $\sigma$ を引数で受け取るので、ほかの値でも正しく動きます（`update_theta.m` は $\sigma=1$ 専用なので、MMGN では使いません）。
2. **裾での桁あふれ**：$|θ-m|/\sigma$ が 37 くらいを超えると、`normcdf` と `normpdf` が 0 になります。そのとき $P$ は `probInterval` の下限 $10^{-300}$ になり、作業応答 $x$ は 0 になります（1bit 版では `0/0 = NaN` になる場面です）。$\sigma=1$ の評価データでは起きにくいですが、起きた場合は、片側が無限の区間について $\phi(x)/\Phi(x)$ を `sqrt(2/pi) ./ erfcx(-x/sqrt(2))` で計算すると安定します（研究ノート §3.6）。
3. **観測のないカテゴリ**：あるカテゴリの観測が 1 つもないと、そのカテゴリの区間は縮んでいき、ヘッセ行列が特異に近くなります。`newton_theta` は、そのときステップが受け入れられずに止まるだけで、壊れはしません。MovieLens と Jester では起きません。
4. **点推定であること**：MMGN は $\hat M$ をそのまま代入するので、予測が鋭くなりすぎる（ある 1 つのカテゴリに確率が集中する）ことがあります。端のカテゴリ（1 と 5）は片側が無限の区間なので、外れたときの交差エントロピーが大きくなりやすいです。EB との比較では、交差エントロピーと ECE（累積確率 $P(Y\le k)$ ごと）の両方を見てください。
5. **位置の決まり方**：$M$ に定数を足して θ も同じだけずらすと、尤度は変わりません。ただし $M$ はランク $r$ に制約されているので、定数を足すとランクが 1 増えてしまい、実際にはゆるく決まります。予測確率には影響しません。
6. **さらに速くしたいとき（任意）**：`afun` の中の `X1*V0'` と `U0*X2` は $m\times n$ の密な行列をつくります。観測の割合が小さい MovieLens（学習用は約 3%）では、観測セルだけを計算すると $O(|\Omega|r)$ になり、大きく速くなります。コードは次のとおりです。

**観測セルだけを計算する `afun`**（`MMGN_probit_ordered.m` の `afun` と置き換える）：

```matlab
[I, J] = find(reshape(obs, m, n));   % ループの前に 1 回だけ（obs と同じ並び）

    function yy = afun(v)
        X1 = reshape(v(1:(m*R)), [m, R]);
        X2 = reshape(v((m*R+1):end), [R, n]);
        aa = sum(X1(I,:) .* V0(J,:), 2) + sum(U0(I,:) .* X2(:,J)', 2);   % 観測セルだけ
        A3 = sparse(I, J, aa, m, n);
        yy = [reshape(A3*V0, [], 1); reshape(U0'*A3, [], 1)];
    end
```

この場合は、§5 の (3) で、密な版と同じ結果になることを確かめてから使ってください。

# 付録：用語の解説

| 用語 | 説明 |
|------------|------------------------------|
| MM 法（Majorization–Minimization） | 目的関数を上から押さえる簡単な関数（ここでは 2 次関数）をつくり、それを最小化することをくり返す方法。毎回、目的関数が減る |
| ガウス・ニュートン法（GN） | $UV^\top$ のような非線形な式を 1 次の式で近似し（線形化）、最小二乗問題として解く方法 |
| 作業応答 | MM 法でつくった 2 次関数の中で、GN が合わせにいく目標の値 $x=-\ell'(m)/L$ |
| PCG（前処理つき共役勾配法） | 大きな連立方程式（ここでは正規方程式）を、行列とベクトルの積だけで解く方法。MATLAB の `pcg` |
| Armijo の条件 | 「目的関数が、傾きから予想される量の一定の割合以上減ったか」を確かめる条件。満たすまでステップを小さくする（直線探索） |
| ニュートン法 | 1 階微分（勾配）と 2 階微分（ヘッセ行列）を使って、2 次関数で近似した最小点へ進む方法。解の近くではとても速く収束する |
| ヘッセ行列 | 2 階微分を並べた行列。凸な関数では半正定値になる |
| 三重対角行列 | 対角とその両隣だけが 0 でない行列。ここでは、隣どうしの閾値だけがつながっていることを表す |
| ブロック座標降下法 | 変数をいくつかのまとまりに分け、1 つずつ順番に動かす方法。ここでは $(U,V)$ と θ |
| 潜在スコア | $Y=c$ のときの潜在変数 $Z$ の平均 $\mathbb E[Z\mid Y=c]$。1〜5 の値の代わりに初期化に使う |
| 入れ子関数 | 関数の中に書いた関数。外側の関数の変数をそのまま使える（`afun`） |
| ローカル関数 | ファイルの中だけで使える関数（`objGradHess`、`setDefaults`）。ほかのファイルの同じ名前の関数とはぶつからない |

# 参考文献

- Liu, X., Han, X., Chi, E. C. & Nadler, B. (2025). A majorization–minimization Gauss–Newton method for 1-bit matrix completion. *J. Comput. Graph. Statist.* コード：https://github.com/Xiaoqian-Liu/MMGN
- McCullagh, P. (1980). Regression models for ordinal data. *JRSS B*, 42, 109–142.
- Nocedal, J. & Wright, S. J. (2006). *Numerical Optimization* (2nd ed.). Springer.
- Pratt, J. W. (1981). Concavity of the log likelihood. *JASA*, 76, 103–106.
- 研究ノート：`ORDINAL_RESEARCH_NOTE.html`（§3、B-15、C-15、C-16、C-18 (d)）
- TraceNorm のノート：`TRACENORM_JOINT_NOTE.pdf`（§3.6）
