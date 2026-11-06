---
title: "TraceNorm 順序版の高速化：M と θ の同時最適化"
subtitle: "今の交互最適化の無駄と、spgSolver を 1 回呼ぶだけで解く実装（コードつき）"
date: "2026-10-19"
header-includes:
  - \usepackage{etoolbox}
  - \AtBeginEnvironment{longtable}{\small}
---

# 0. まとめ

- **今の実装**（`TraceNorm_ordered_auto.m`）は、「θ を固定して M を `spgSolver` で最適化する（30 歩で打ち切り）→ M を固定して θ を最適化する」を、最大 50 回くり返す**二重ループ**です。
- **無駄の中心**は 2 つです。
  - 途中の θ（すぐに変わる値）に合わせて、M を毎回 30 歩ずつ磨いていること
  - `spgSolver` を呼び直すたびに、準備の射影（SVD 2 回）とステップ幅の情報がリセットされること
- **改善案**：M と θ を 1 つのベクトル $x=[\mathrm{vec}(M);\ \theta]$ にまとめ、`spgSolver` を**ランクの候補 1 つにつき 1 回だけ**呼びます。目的関数は M と θ の両方の勾配を返し、射影は「M は核ノルムの球へ、θ は順序制約へ」を同時に行います。
- この最適化問題は M と θ について**凸**なので（§2.2）、同時に動かしても、行き着く最適解は今の交互最適化と同じです。変わるのは計算の速さだけです。
- **変更するもの**：新しいファイル 3 つ（`logObjectiveJoint.m`、`projJoint.m`、`pava.m`）と、`TraceNorm_ordered_auto.m` の 2 か所の書き換え、`TraceNorm_ordered.m` のオプション 1 行です。既存のファイル名は変えません。
- このノートのコードは、既存のコードを読んで書いた案です。MATLAB での実行の確認はしていません。§4 の確かめ方で、小さいサイズで動作を確認してから使ってください。

# 1. 今の実装と、どこが無駄か

## 1.1 今の構造

`TraceNorm_ordered_auto.m` のランク選択の部分（104-126 行目）は、次の形です。最後の再推定（157-175 行目）も同じ形です。

```matlab
    Mhat = X0(:);
    obj_old = inf;
    for loopOfOptimization = 1:50                         % 外側のループ（最大 50 回）
        Mset  = Mhat(omega_train);
        theta = update_theta(Y, Mset, theta, k, omega_train, 1, nobs_train);   % ① θ を最適化

        funObj  = @(x) logObjectiveOrdered(x, y, loc_train, theta, f, fprime);
        Mold = Mhat;
        [Mhat,~] = spgSolver(funObj, funProj, Mhat, options);                  % ② M を最適化（30 歩）
        ...
        obj = logObjectiveOrdered(Mhat, y, loc_train, theta, f, fprime);
        if abs(obj_old - obj) < 1e-6 * abs(obj)                                % ③ 変化が小さければ終了
            break;
        end
        obj_old = obj;
    end
```

- ① の `update_theta` の中にもループ（Armijo の最急降下、最大 1000 回）があります。
- ② の `spgSolver` の中にもループ（SPG、`TraceNorm_ordered.m:3` で 30 回まで）があり、1 歩ごとに核ノルムの球への射影（フル SVD）をします。
- つまり「外側 50 回 × 内側（θ のループ ＋ M のループ）」の**二重ループ**です。

## 1.2 無駄の内訳

| # | 無駄 | 中身 | ランクの候補 1 つあたりの SVD |
|-|----|--------|---|
| ① | 途中の θ に合わせて M を磨く | θ は ② の直後にまた変わるので、その θ に対する M の最適値に近づけても、多くは次の回で捨てられる。特に最初のうちは θ が最終値から遠い | 最大 50 × 30 = 1500 回 |
| ② | 呼び直しのたびの準備 | `spgSolver` は呼ばれるたびに、最初に射影を 2 回する（`spgSolver.m` の 137 行目 `x = project(x0)` と 147 行目） | 最大 50 × 2 = 100 回 |
| ③ | ステップ幅のリセット | `spgSolver` は、前の 2 点の勾配からステップ幅を決める（BB ステップ、308-317 行目）。呼び直すたびに、この情報が 1 からやり直しになる | 収束が遅くなる |
| ④ | 外側の止まる条件が満たされにくい | 内側の SPG が 30 歩で打ち切られるので、目的関数がゆっくり下がり続け、③ の相対変化 $10^{-6}$ を満たしにくい。結果として 50 回まで回りやすい | ①②を 50 回分にする |

合計すると、ランクの候補 1 つあたり**最大で約 1600 回の SVD**（直線探索で増える分を除く）になります。`max_rank = 2` なら 3 回分（候補 2 つと再推定）、`max_rank = 10` なら 11 回分です。

**補足**：M は毎回最初からやり直しているわけではありません。`spgSolver` には前の回の `Mhat` を初期値として渡しているので（104、114 行目）、前回の続きから始まります。無駄は「最初からやり直し」ではなく、上の ①〜④ です。

# 2. 改善の考え方：M と θ を同時に最適化する

## 2.1 解きたい問題

学習用の観測 $\Omega$（ランク選択では `loc_train`、再推定では `omega`）について、次の問題を解いています。

$$
\min_{M,\ \theta}\ F(M,\theta)=-\sum_{(i,j)\in\Omega}\log\Bigl[\Phi\Bigl(\frac{\theta_{Y_{ij}}-M_{ij}}{\sigma}\Bigr)-\Phi\Bigl(\frac{\theta_{Y_{ij}-1}-M_{ij}}{\sigma}\Bigr)\Bigr]
\quad\text{subject to}\quad \|M\|_*\le \text{radius},\ \ \theta_1<\theta_2<\dots<\theta_{K-1}
$$

今の実装は、これを「M についての最小化」と「θ についての最小化」に分けて交互に解いています。改善案では、M と θ を**同時に**動かします。

## 2.2 この問題は凸なので、同時に動かしても答えは同じ

$F$ は、M と θ を合わせた変数について**凸関数**です。理由は次のとおりです。

- 1 つのセルの確率は、$Z=M_{ij}+\varepsilon$（$\varepsilon\sim N(0,\sigma^2)$）が区間に入る確率として、次のように書けます。
  $$
  \Phi\Bigl(\frac{b-m}{\sigma}\Bigr)-\Phi\Bigl(\frac{a-m}{\sigma}\Bigr)=\int \mathbf 1\{a<z\le b\}\,\phi_\sigma(z-m)\,dz
  $$
- 被積分関数は、$(a,b,m,z)$ について対数凹です（凸集合の指示関数と、正規分布の密度の積なので）。対数凹な関数を一部の変数（ここでは $z$）について積分しても対数凹のままです（Prékopa の定理）。そのため、確率は $(a,b,m)$ について対数凹で、$-\log$ をとると凸になります。
- $a=\theta_{Y_{ij}-1}$、$b=\theta_{Y_{ij}}$ は θ の成分そのものなので、各セルの損失は $(M,\theta)$ について凸です。その和である $F$ も凸です（順序プロビット回帰について Pratt (1981) が示した結果と同じです）。
- 制約の集合（核ノルムの球と、閾値の順序の集合）も凸です。

**凸な問題の局所的な最適解は、全体の最適解です。** そのため、今の交互最適化も、改善案の同時最適化も、十分に収束させれば**同じ最適解**に行き着きます。違うのは、そこまでにかかる計算だけです。

## 2.3 SPG で同時に動かす：変数と射影をまとめる

`spgSolver` は「勾配で進む → 制約の集合に射影する」をくり返すソルバーです（スペクトル射影勾配法）。M と θ を 1 つのベクトルにまとめれば、そのまま使えます。

- **変数**：$x=[\mathrm{vec}(M);\ \xi]$。$\xi$ は両端（$\pm\infty$）以外の閾値で、§2.4 のスケールをかけたものです。長さは $pq+(K-1)$ です。
- **目的関数**：$F$ と、その勾配 $\nabla_x F=[\nabla_M F;\ \nabla_\xi F]$ を返します（§3.2）。
- **射影**：制約の集合は「核ノルムの球 × 順序の集合」という**直積**なので、M の部分と θ の部分を**別々に射影すればよい**です（§3.3）。M の部分は今の `projNucnorm` をそのまま使い、θ の部分は順序制約への射影（PAVA、§2.5）を使います。

これで、ランクの候補 1 つにつき `spgSolver` を 1 回呼ぶだけになります。外側の 50 回のループと、`update_theta` の呼び出しはなくなります。1 歩ごとの SVD は今と同じ 1 回で、ステップ幅（BB ステップ）の情報も最後まで引き継がれます。

## 2.4 θ のスケール（前処理）

M の成分と θ の成分では、目的関数の「曲がり具合」（2 階微分）の大きさが大きく違います。

- **M の各成分** $M_{ij}$ は、1 つの観測にしか効きません。2 階微分は $1/\sigma^2$ 以下です（研究ノート §3.3 の補題）。
- **閾値 $\theta_c$** は、カテゴリ $c$ と $c+1$ の**すべての観測**に効きます。2 階微分は、それらの観測の数 $n_c$ に比例して、最大で $n_c/\sigma^2$ になります。MovieLens の学習用データでは $n_c$ は数千〜数万です。

SPG はすべての成分に 1 つのステップ幅を使うので、このままだと、ステップ幅が θ に合わせて小さくなり M が進まないか、M に合わせて θ が行き過ぎるかのどちらかになり、収束が遅くなります。

そこで、$\theta=s\,\xi$（$s>0$ は定数）と書き直し、SPG には $\xi$ を動かしてもらいます。$\xi$ についての 2 階微分は $s^2$ 倍になるので、

$$
s=\frac{1}{\sqrt{n_{\mathrm{obs}}}}\qquad(n_{\mathrm{obs}}\text{ は学習用の観測の数})
$$

とすれば、$\xi$ の 2 階微分は $s^2 n_c/\sigma^2=(n_c/n_{\mathrm{obs}})/\sigma^2\le 1/\sigma^2$ となり、M の成分と同じくらいの大きさにそろいます。$s>0$ なので、$\xi$ の順序と θ の順序は同じです。勾配は連鎖律で $\nabla_\xi F=s\,\nabla_\theta F$ になります。

## 2.5 順序制約への射影（PAVA）

$\xi_1\le\xi_2\le\dots\le\xi_{K-1}$ を満たす点のうち、今の点に（ユークリッド距離で）いちばん近い点は、**単調回帰**で求まります。PAVA（Pool Adjacent Violators Algorithm）は、前から順に見て「隣どうしで順番が逆転していたら、その 2 つのかたまりを平均でまとめる」ことをくり返す方法です。$K-1=4$ 個なら一瞬で終わります。

- MATLAB の `sort` は並べ替えるだけで、射影（いちばん近い点）にはならないので、代わりには使えません。
- 隣どうしがちょうど等しくなると、間にあるカテゴリの確率が 0 になります。そこで「間隔を $\delta$ 以上あける」形にします。$t_c=\xi_c-c\,\delta$ と置き直すと、条件「$\xi_{c+1}-\xi_c\ge\delta$」は「$t_{c+1}\ge t_c$」になるので、$t$ に普通の PAVA をかけてから $c\,\delta$ を足し戻せば、間隔つきの順序制約への正確な射影になります。

# 3. 実装

## 3.1 変更するファイル

リポジトリ直下の `TraceNorm_ordered.m` 以外は、どれも `comparison_methods/TraceNorm_ordered/` にあるファイルです。

| ファイル | 種類 | 内容 |
|---------|---|----------|
| `logObjectiveJoint.m` | 新規 | M と θ をまとめた目的関数と勾配（§3.2） |
| `projJoint.m` | 新規 | 「核ノルムの球 × 順序制約」への射影（§3.3） |
| `pava.m` | 新規 | 間隔つきの順序制約への射影（§3.4） |
| `TraceNorm_ordered_auto.m` | 書き換え | ランク選択（98-126 行目）と再推定（150-175 行目）の二重ループを、`spgSolver` 1 回に置き換える（§3.5） |
| `TraceNorm_ordered.m`（直下） | 1 行 | 反復の上限を見直す（§3.6） |

- 新しいファイルは、どれも `TraceNorm_ordered/` に置けば、`addpath(genpath('./comparison_methods'))` で見つかります。
- `pava` という名前の関数がほかにないかは、MATLAB で `which -all pava` を実行して確かめてください。
- `logObjectiveOrdered.m`、`update_theta.m`、`projNucnorm.m`、`spgSolver.m` は変更しません。1bit 版の TraceNorm にも影響しません。

## 3.2 `logObjectiveJoint.m`：M と θ をまとめた目的関数

```matlab
function [F, G] = logObjectiveJoint(x, y, idx, k, pq, s, f, fprime)
% M と θ をまとめたベクトル x についての、負の対数尤度 F とその勾配 G（spgSolver 用）
%   x      : [vec(M); xi]。xi は両端以外の閾値を s で割ったもの（theta(2:k) = s*xi）
%   y      : Y(:)（観測セルの値は 1..k）
%   idx    : 尤度に使うセルの線形インデックス（ランク選択では loc_train、再推定では omega）
%   k      : カテゴリの数
%   pq     : M の要素の数（d1*d2）
%   s      : θ のスケール（§2.4。例：1/sqrt(numel(idx))）
%   f      : ノイズの CDF（例：@(x) normcdf(x,0,sigma)）
%   fprime : その微分（例：@(x) normpdf(x,0,sigma)）
    theta = [-Inf; s * x(pq+1:end); Inf];   % theta(1) = -Inf、theta(k+1) = Inf
    m = x(idx);                             % 観測セルの M（idx は M の部分だけを指す）
    yobs = y(idx);
    u = theta(yobs+1) - m;                  % 区間の上端
    l = theta(yobs) - m;                    % 区間の下端
    P = probInterval(u, l, f);              % 区間の確率（裾でも桁落ちしない）
    F = -sum(log(P));
    if nargout > 1
        pu = fprime(u);                     % u = Inf のときは 0
        pl = fprime(l);                     % l = -Inf のときは 0
        G = zeros(size(x));
        G(idx) = (pu - pl) ./ P;            % M についての勾配（logObjectiveOrdered と同じ式）
        % θ についての勾配：上端の閾値には -pu/P、下端の閾値には +pl/P を足し込む
        gtheta = accumarray(yobs+1, -pu ./ P, [k+1 1]) ...
               + accumarray(yobs,    pl ./ P, [k+1 1]);
        G(pq+1:end) = s * gtheta(2:k);      % xi についての勾配（連鎖律で s 倍）
    end
end
```

- **M の部分**は、今の `logObjectiveOrdered.m`（40-51 行目）と同じ計算です。
- **θ の部分**は、各観測について「上端の閾値の勾配 $-\phi(u)/P$」と「下端の閾値の勾配 $+\phi(l)/P$」を、`accumarray` で閾値ごとに足し合わせています。符号は `Max_norm_ordered_modified.m:79-80` の θ の勾配と同じです。
- `gtheta(1)` と `gtheta(k+1)` は ±∞ の端の分で、`fprime(±Inf) = 0` なのでいつも 0 です。使うのは `gtheta(2:k)` だけです。
- `accumarray` には列ベクトルが必要です。`y = Y(:)` と、`loc_train`・`omega`（どちらも `find` や `randsample` で作った列ベクトル）はそのまま列ベクトルなので、問題ありません。

## 3.3 `projJoint.m`：直積集合への射影

```matlab
function [x, projData] = projJoint(x, d1, d2, radius, delta_xi, projTol, projData)
% x = [vec(M); xi] を「核ノルムの球 × 間隔つきの順序制約」に射影する
% 直積集合なので、M の部分と xi の部分を別々に射影すればよい
    pq = d1*d2;
    x(1:pq) = projNucnorm(x(1:pq), d1, d2, radius, projTol, projData);   % M：核ノルムの球へ
    x(pq+1:end) = pava(x(pq+1:end), delta_xi);                           % xi：順序制約へ
end
```

- `spgSolver` は射影の関数を `funProj(x, projTol, projData)` の形で呼び、出力を 1 つまたは 2 つ受け取ります（`spgSolver.m:441, 444`）。`projData` は使っていないので、そのまま返します。
- M の部分は、今と同じ `TraceNorm/1BMC-1.2/projNucnorm.m`（6 引数）を呼びます。

## 3.4 `pava.m`：間隔つきの順序制約への射影

```matlab
function t = pava(t, delta)
% t(1) <= t(2) - delta <= t(3) - 2*delta <= ... を満たす点のうち、t にいちばん近い点
% （間隔 delta つきの単調回帰。Pool Adjacent Violators Algorithm）
    if nargin < 2
        delta = 0;
    end
    n = numel(t);
    shift = delta * (0:n-1)';            % 間隔の分を引いておくと、普通の単調回帰になる
    v = t(:) - shift;
    val = zeros(n,1);                    % かたまりごとの値（平均）
    cnt = zeros(n,1);                    % かたまりごとの要素の数
    m = 0;                               % かたまりの数
    for i = 1:n
        m = m + 1;
        val(m) = v(i);
        cnt(m) = 1;
        % 直前のかたまりより小さければ、平均でまとめる（逆転がなくなるまで）
        while m > 1 && val(m-1) > val(m)
            val(m-1) = (cnt(m-1)*val(m-1) + cnt(m)*val(m)) / (cnt(m-1) + cnt(m));
            cnt(m-1) = cnt(m-1) + cnt(m);
            m = m - 1;
        end
    end
    t = repelem(val(1:m), cnt(1:m)) + shift;   % かたまりの値を元の長さに戻し、間隔を足し戻す
end
```

**例**：`pava([3; 1; 2])` は `[2; 2; 2]`、`pava([-1; 0; 2])` はそのまま `[-1; 0; 2]` になります。

## 3.5 `TraceNorm_ordered_auto.m` の書き換え

### (1) ランク選択：98-126 行目

θ の初期値を作る部分（83-96 行目）はそのまま使います。その後ろの 98-126 行目（`% some settings for the spg solver` から、外側のループの `end` まで）を、次のコードに置き換えます。

```matlab
    % some settings for the spg solver
    radius  = alpha * sqrt(d1*d2*r); %半径
    pq = d1*d2;
    s_theta = 1/sqrt(nobs_train);            % θ のスケール（§2.4）
    delta_xi = 1e-6 / s_theta;               % 閾値どうしの最小の間隔（θ の単位で 1e-6）
    funObj  = @(x) logObjectiveJoint(x, y, loc_train, k, pq, s_theta, f, fprime);
    funProj = @(x,projTol,projData) projJoint(x, d1, d2, radius, delta_xi, projTol, projData);

    % M と θ をまとめた初期値から、spgSolver を 1 回だけ呼んで同時に最適化する
    x0 = [X0(:); theta(2:k) / s_theta];
    xhat = spgSolver(funObj, funProj, x0, options);
    Mhat = xhat(1:pq);
    theta = [-Inf; s_theta * xhat(pq+1:end); Inf];
```

128 行目以降（ランク $r$ への打ち切り SVD、検証用データの対数尤度、最良のランクの記録）は、`Mhat` と `theta` をそのまま使うので変更しません。

### (2) 再推定：150-175 行目

150-175 行目（`%% Now use rhat to reestimate the model` から、外側のループの `end` まで）を、次のコードに置き換えます。

```matlab
%% Now use rhat to reestimate the model（M と θ を同時に最適化）
radius  = alpha * sqrt(d1*d2*rhat);
pq = d1*d2;
s_theta = 1/sqrt(nobs_all);
delta_xi = 1e-6 / s_theta;
funObj  = @(x) logObjectiveJoint(x, y, omega, k, pq, s_theta, f, fprime);
funProj = @(x,projTol,projData) projJoint(x, d1, d2, radius, delta_xi, projTol, projData);

x0 = [XX0(:); theta_best(2:k) / s_theta];
xhat = spgSolver(funObj, funProj, x0, options);
Mhat = xhat(1:pq);
theta = [-Inf; s_theta * xhat(pq+1:end); Inf];
```

177 行目以降（`Mhat = reshape(Mhat,d1,d2);`、`theta_all = theta;`、打ち切り SVD）は変更しません。

**消えるもの**：外側の `for loopOfOptimization = 1:50` のループ（2 か所）、`update_theta` の呼び出し（108 行目と 168 行目）、`obj_old`・`Mold` と途中経過の `fprintf`。

## 3.6 `TraceNorm_ordered.m`：反復の上限

`spgSolver` は 1 回しか呼ばないので、`options.iterations`（3 行目）は「1 回の最適化で SPG を最大何歩進めるか」になります。今の上限（外側 50 × 内側 30 = 1500 歩）より少なくても、ステップ幅の情報が引き継がれるので、同じ程度の精度に早く届く見込みです。

```matlab
    options.iterations = 300; %M と θ を同時に最適化する 1 回の SPG の上限（目安）
```

- 300 は目安です。§4 の (3) で、上限を変えたときの目的関数の値の変わり方を見て決めてください。
- 研究ノートの B-11（`spgSolver` に、目的関数の変化で止める `fTol` を足す）を入れると、上限に達する前に収束したところで止まるようになり、さらに無駄が減ります。

## 3.7 SVD の回数の比較（ランクの候補 1 つあたり）

| | 今の二重ループ | 改善案（同時最適化） |
|---|---|---|
| `spgSolver` の呼び出し | 最大 50 回 | 1 回 |
| 準備の射影（SVD） | 最大 50 × 2 = 100 回 | 2 回 |
| SPG の歩みの射影（SVD） | 最大 50 × 30 = 1500 回 | `options.iterations` 回（例：300） |
| `update_theta` | 最大 50 回（それぞれ Armijo 最大 1000 回） | 0 回 |
| ステップ幅（BB）の情報 | 毎回リセット | 最後まで引き継ぐ |

直線探索で射影が増える分（`spgLineCurvy`）は、どちらにも加わります。

# 4. 確かめ方（小さいサイズで、数秒で終わります）

**(1) 勾配が正しいか**（差分による勾配チェック）：小さい問題で、`logObjectiveJoint` の勾配と、目的関数の差分から求めた勾配を比べます。

```matlab
% 小さい問題で、勾配が正しいかを差分で確かめる
d1 = 6; d2 = 5; k = 5; pq = d1*d2;
Y = randi(k, d1, d2);  y = Y(:);  idx = (1:pq)';
f = @(x) normcdf(x);  fp = @(x) normpdf(x);  s = 0.3;
x = [randn(pq,1); [-1.5; -0.5; 0.5; 1.5] / s];
[F, G] = logObjectiveJoint(x, y, idx, k, pq, s, f, fp);
h = 1e-6;
Gnum = zeros(size(x));
for j = 1:numel(x)
    e = zeros(size(x));  e(j) = h;
    Gnum(j) = (logObjectiveJoint(x+e, y, idx, k, pq, s, f, fp) ...
             - logObjectiveJoint(x-e, y, idx, k, pq, s, f, fp)) / (2*h);
end
max(abs(G - Gnum))      % 1e-6 程度以下なら正しい
```

**(2) 射影が正しいか**：

- `pava([3;1;2])` が `[2;2;2]` になり、すでに順番どおりのベクトルはそのまま返ること。
- `pava(randn(4,1), 0.1)` の結果で、隣どうしの差 `diff(t)` がすべて 0.1 以上になること。
- `projJoint` の後の M の部分の核ノルム `sum(svd(reshape(x(1:pq),d1,d2)))` が、`radius` 以下になること。

**(3) 今の実装と結果が一致するか**：映画やユーザーの一部だけを使った小さいデータで、今の実装と改善案を同じ設定で回し、次を比べます。

- 最後の目的関数の値（`logObjectiveJoint` の `F`）：§2.2 のとおり同じ最適解を目指すので、改善案のほうが同じか小さくなるはず
- 検証用データの対数尤度（`outs.CVloglik`）と、選ばれたランク `rhat`
- 推定された θ（順番が保たれていること）
- 計算時間と SVD の回数：`[xhat, info] = spgSolver(...)` とすると、`info.nProjections`（射影の回数、つまり SVD の回数。直線探索の分も含む）、`info.timeProject`（射影にかかった時間）、`info.iter`（SPG の反復回数）、`info.statMsg`（止まった理由）が得られます。今の実装では、`spgSolver` を呼ぶたびの `info.nProjections` を足し合わせて比べます。

# 5. 注意点

1. **観測のないカテゴリ**：θ の初期値が `-Inf` や `Inf` になると、`x0` に無限大が入り、計算が壊れます（研究ノートの B-15）。MovieLens と Jester では起きませんが、データを変えるときは、θ の初期値の累積相対度数を $[\varepsilon,1-\varepsilon]$ に収めてください。
2. **ランクの打ち切り**：最適化の後に、打ち切り SVD でランク $r$ にする処理（128-131 行目、180-181 行目）は今と同じです。この部分は元の TraceNorm（Davenport ら、Liu ら）の作りをそのまま引き継いでいます。
3. **初期値**：M の初期値（`X0`）は、今と同じく 1〜5 のままの `Y_train` の SVD から作っています。θ（±1.5 程度）と大きさが合わない点（研究ノートの C-16）は、改善案でも同じです。潜在スコアによる初期化に変えると、収束がさらに早くなる見込みです。
4. **既存の関数の名前**：新しいファイルを `TraceNorm_ordered/` に置いたら、`which -all logObjectiveJoint`、`which -all projJoint`、`which -all pava` で、同じ名前の関数がほかにないことを確かめてください（研究ノートの B-9 のような、名前の重なりを防ぐため）。

# 付録：用語の解説

| 用語 | 説明 |
|---|-------|
| 交互最適化（ブロック座標降下法） | 変数をいくつかのまとまりに分け、ほかを固定して 1 つずつ順番に最適化する方法。今の実装は M と θ を交互に最適化している |
| SPG（スペクトル射影勾配法） | 勾配の方向に進んで制約の集合に射影することをくり返す方法。ステップ幅は直前の 2 点から決める（BB ステップ） |
| 射影 | 制約の集合の中で、与えられた点にいちばん近い点を求めること |
| 直積集合 | 「M の制約」と「θ の制約」のように、変数のまとまりごとに別々の制約を並べた集合。射影もまとまりごとに別々にできる |
| 凸関数・凸な問題 | 山が 1 つしかない（谷が 1 つしかない）関数と、その最小化問題。局所的な最適解がそのまま全体の最適解になる |
| 対数凹 | 対数をとると凹になる関数。正規分布の密度などがこの性質を持つ |
| Prékopa の定理 | 対数凹な関数を一部の変数について積分しても、残りの変数について対数凹のままであるという定理 |
| 前処理（スケーリング） | 変数の単位を変えて、目的関数の曲がり具合を成分どうしでそろえること。1 つのステップ幅で全成分が同じように進むようになる |
| 単調回帰・PAVA | 順番の制約（小さい順）を満たす点のうち、いちばん近い点を求める方法。逆転している隣どうしを平均でまとめる |
| 勾配チェック | プログラムで計算した勾配を、目的関数の差分 $(F(x+h)-F(x-h))/2h$ と比べて、正しいかを確かめること |

# 参考文献

- Birgin, E. G., Martínez, J. M. & Raydan, M. (2000). Nonmonotone spectral projected gradient methods on convex sets. *SIAM J. Optim.*, 10, 1196–1211.
- Davenport, M. A., Plan, Y., van den Berg, E. & Wootters, M. (2014). 1-bit matrix completion. *Information and Inference*, 3, 189–223.
- Pratt, J. W. (1981). Concavity of the log likelihood. *JASA*, 76, 103–106.
- Prékopa, A. (1973). On logarithmic concave measures and functions. *Acta Sci. Math. (Szeged)*, 34, 335–343.
- 研究ノート：`ORDINAL_RESEARCH_NOTE.html`（§4、B-11、B-15、C-16）
