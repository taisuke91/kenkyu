function [U, V, theta, alpha, beta, relchange, obj, alphas, nBacktracks] = ...
    MMGN_probit_ordered_FE(Y, k, ind_omega, sigma, R, U0, V0, theta, alpha, beta, varargin)
% MMGN 順序版に二元固定効果を加えたもの（ランク R を固定）。MMGN_probit_ordered.m をもとに、
%   M = U*V' + alpha*1' + 1*beta'
% として、各反復で
%   (1) 作業応答 x = G（G = dlogP/dM、sigma = 1）
%   (2) GN：U, V の最小二乗を PCG で解く（MMGN_probit_ordered と同じ）
%   (3) 直線探索（Armijo の条件。MMGN_probit_ordered と同じ）
%   (4) U*V' の行平均・列平均を alpha, beta に移す（fe_double_center）
%   (5) alpha, beta をニュートン法で 1 回ずつ更新（newton_alpha, newton_beta。beta_1 = 0）
%   (6) theta をニュートン法で thetaSteps 回更新（newton_theta。theta(2) は固定）
% を行う。罰則はない。R = 0 なら U*V' = 0 で、did_ordered と同じモデルになる。
%
% 罰則がないので、観測がすべて k / すべて 1 の個体・時点は最尤推定値が ±Inf になる。
% fe_separation で除いてから推定し、alpha, beta = ±Inf（観測なしは NaN）として戻す
% （U, V の対応する行は 0）。
%
% --INPUTS--
% Y         : 観測値 1..k の行列（m×n）。未観測は 0
% k         : カテゴリの数
% ind_omega : あてはめに使うセルの指示ベクトル（列優先でベクトル化）
% sigma     : ノイズの標準偏差。1 を想定（MMGN_ordered_FE で尺度をそろえて呼ぶ）
% R         : ランク（0 でもよい）
% U0, V0    : U と V の初期値（m×R、n×R）
% theta     : 閾値の初期値 (k+1)×1。theta(1) = -Inf、theta(k+1) = Inf
% alpha     : 個体効果の初期値（m×1）、beta : 時点効果の初期値（n×1）（有限でない値は 0 にする）
% varargin  : 'tol'、'maxiters'、'alpha0'、'thetaSteps'（MMGN_probit_ordered と同じ）
%
% --OUTPUTS--
% U, V        : 低ランク部分 L = U*V'（二重中心化済み）
% theta       : 推定した閾値 (k+1)×1
% alpha, beta : 固定効果（±Inf / NaN を含むことがある）
% relchange, obj, alphas, nBacktracks : MMGN_probit_ordered と同じ
%
% 必要なファイル：newton_theta.m、probInterval.m、causal/ の oprobit_grad_hess.m, newton_alpha.m,
%                 newton_beta.m, fe_separation.m, fe_double_center.m

%% パラメータ
params = inputParser;
params.addParameter('tol', 1e-4, @isscalar);
params.addParameter('maxiters', 1e2, @(x) isscalar(x) & x > 0);
params.addParameter('alpha0', 1, @isscalar);
params.addParameter('thetaSteps', 1, @(x) isscalar(x) & x >= 0);
params.parse(varargin{:});
tol        = params.Results.tol;
maxiters   = params.Results.maxiters;
alpha0     = params.Results.alpha0;
thetaSteps = params.Results.thetaSteps;

%% 使うセルだけの行列（未使用は NaN）と、推定から除く個体・時点
[m, n] = size(Y);
Yn = nan(m, n);
Yn(ind_omega > 0) = Y(ind_omega > 0);
[rows, cols, alpha_fix, beta_fix] = fe_separation(Yn, k);
Ys = Yn(rows, cols);               % 推定に使う部分
[ms, ns] = size(Ys);
obs = ~isnan(Ys(:));
y = Ys(obs);
theta = theta(:);
f      = @(x) normcdf(x);
fprime = @(x) normpdf(x);

if R > 0
    U0 = U0(rows, 1:R);
    V0 = V0(cols, 1:R);
else
    U0 = zeros(ms, 0);
    V0 = zeros(ns, 0);
end
a = alpha(rows);  a(~isfinite(a)) = 0;
b = beta(cols);   b(~isfinite(b)) = 0;
b = b - b(1);                      % beta_1 = 0

%% 初期化
beta_ls  = 0.5;                    % Armijo の定数（MMGN_probit_ordered の beta）
gamma = 0.9;
obj_last = negloglik(Ys, U0*V0' + a + b', theta);

obj         = nan(maxiters, 1);
relchange   = nan(maxiters, 1);
alphas      = nan(maxiters, 1);
nBacktracks = nan(maxiters, 1);
U1 = U0;  V1 = V0;

%% メインのループ
for iter = 1:maxiters
    O = a + b';                    % 固定効果の部分（U, V の更新では固定）
    s = 0;  nBacktrack = 0;
    if R > 0
        %=== (1) 作業応答 x = G（sigma = 1 なので L = 1）
        [~, G] = oprobit_grad_hess(Ys, U0*V0' + O, theta);
        x = G(obs);

        %=== (2) GN：Omega 上の最小二乗を PCG で解く
        A1 = G*V0;
        A2 = U0'*G;
        rhs = [A1(:); A2(:)];
        afun = @(v) jtj(v, U0, V0, obs, ms, ns, R);
        [eta, ~] = pcg(afun, rhs, 1e-2);
        dU = reshape(eta(1:ms*R), [ms, R]);
        dV = reshape(eta(ms*R+1:end), [R, ns])';

        %=== (3) 直線探索（Armijo の条件）
        s = alpha0;
        D = dU*V0' + U0*dV';
        dec = -sum(x .* D(obs));   % 探索方向への微分
        U1 = U0 + s*dU;
        V1 = V0 + s*dV;
        obj_new = negloglik(Ys, U1*V1' + O, theta);
        while (obj_new > obj_last + beta_ls*s*dec) && (nBacktrack <= 100)
            s = gamma*s;
            U1 = U0 + s*dU;
            V1 = V0 + s*dV;
            obj_new = negloglik(Ys, U1*V1' + O, theta);
            nBacktrack = nBacktrack + 1;
        end
        if obj_new > obj_last      % 下がらなければ U, V は動かさない
            U1 = U0;  V1 = V0;
        end

        %=== (4) 二重中心化：U*V' の行平均・列平均を alpha, beta に移す
        Lc = U1*V1';
        [~, a, b, U1, V1] = fe_double_center(Lc, a, b, U1, V1);
    end

    %=== (5) alpha, beta の更新：ニュートン法を 1 回ずつ
    Lc = U1*V1';
    a = newton_alpha(Ys, theta, a, b, Lc);
    b = newton_beta(Ys, theta, a, b, Lc);

    %=== (6) theta の更新：M を固定して、ニュートン法を thetaSteps 回（theta(2) は固定）
    M = Lc + a + b';
    if thetaSteps > 0
        [theta, obj_new] = newton_theta(y, M(obs), theta, k, f, fprime, 1, thetaSteps, 2);
    else
        obj_new = negloglik(Ys, M, theta);
    end

    obj(iter)         = obj_new;
    alphas(iter)      = s;
    nBacktracks(iter) = nBacktrack;

    %=== (7) 目的関数の相対変化が小さければ終わり
    relchange(iter) = abs((obj_last - obj_new) / (obj_last + eps));
    U0 = U1;
    V0 = V1;
    obj_last = obj_new;
    if relchange(iter) < tol
        break;
    end
end

%% 全体に戻す（除いた個体・時点は U, V の行を 0、alpha, beta を ±Inf / NaN に）
U = zeros(m, R);
U(rows, :) = U1;
V = zeros(n, R);
V(cols, :) = V1;

alpha = alpha_fix;
alpha(rows) = a;
beta  = beta_fix;
beta(cols)  = b;

obj         = obj(1:iter);
relchange   = relchange(1:iter);
alphas      = alphas(1:iter);
nBacktracks = nBacktracks(1:iter);
end


function yy = jtj(v, U0, V0, obs, m, n, R)
% J'J とベクトル v の積（MMGN_probit_ordered の afun と同じ）
Z1 = reshape(v(1:(m*R)), [m, R]);
Z2 = reshape(v((m*R+1):end), [R, n]);
ZZ = Z1*V0' + U0*Z2;
Z3 = reshape(obs .* ZZ(:), [m, n]);
yy = [reshape(Z3*V0, [], 1); reshape(U0'*Z3, [], 1)];
end


function F = negloglik(Y, M, theta)
% 負の対数尤度 -sum log P(Y = y)（Y の NaN のセルは除く）
ll = oprobit_grad_hess(Y, M, theta);
F = -sum(ll(:));
end
