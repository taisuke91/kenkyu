function [U, V, theta, relchange, obj, alphas, nBacktracks] = ...
    MMGN_probit_ordered(Y, k, ind_omega, sigma, R, U0, V0, theta, varargin)
% MMGN の順序プロビット版（ランク R を固定）。MMGN_probit.m をもとに、
% 作業応答と目的関数を順序版に替え、各反復の最後に閾値 theta をニュートン法で更新する。
%
% --INPUTS--
% Y         : 観測値 1..k の行列（m×n）。未観測は 0
% k         : カテゴリの数
% ind_omega : あてはめに使うセルの指示ベクトル（列優先でベクトル化）
% sigma     : ノイズの標準偏差（既知）
% R         : ランク
% U0, V0    : U と V の初期値（m×R、n×R）
% theta     : 閾値の初期値 (k+1)×1。theta(1) = -Inf、theta(k+1) = Inf
% varargin  : 'tol'、'maxiters'、'alpha0'（MMGN_probit.m と同じ）と
%             'thetaSteps'（1 反復あたりのニュートン法の回数。既定 1。0 なら theta を動かさない）
%
% --OUTPUTS--
% U, V        : Mhat = U*V'
% theta       : 推定した閾値 (k+1)×1
% relchange   : 目的関数の相対変化の列
% obj         : 目的関数（負の対数尤度）の列
% alphas      : GN のステップ幅の列
% nBacktracks : 直線探索で縮めた回数の列
%
% 必要なファイル：newton_theta.m、probInterval.m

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

%%
[m, n] = size(Y);
obs   = ind_omega(:) > 0;          % 使うセル（論理ベクトル、長さ m*n）
y     = Y(obs);                    % 観測値 1..k（1bit 版のように ±1 にはしない）
theta = theta(:);

f      = @(x) normcdf(x, 0, sigma);
fprime = @(x) normpdf(x, 0, sigma);

%% 初期化
Mhat_last = U0*V0';
mhat_last = Mhat_last(obs);
obj_last  = nllOrdered(y, theta, mhat_last, f);

beta  = 0.5;
gamma = 0.9;
L     = 1/sigma^2;                 % 順序版でも l'' <= 1/sigma^2 なので、1bit 版と同じ値

obj         = nan(maxiters, 1);
relchange   = nan(maxiters, 1);
alphas      = nan(maxiters, 1);
nBacktracks = nan(maxiters, 1);

U1 = U0;  V1 = V0;                 % maxiters の前に抜けても U, V が決まるように

%% メインのループ
for iter = 1:maxiters
    %=== (1) 作業応答 x = -l'(m)/L
    u = theta(y+1) - mhat_last;    % 区間の上端
    l = theta(y)   - mhat_last;    % 区間の下端
    P = probInterval(u, l, f);     % 区間の確率（裾でも桁落ちしない）
    x = (1/L) * (fprime(l) - fprime(u)) ./ P;

    %=== (2) GN：Omega 上の最小二乗を PCG で解く（MMGN_probit.m と同じ）
    Xw = zeros(m, n);
    Xw(obs) = x;
    A1 = Xw*V0;
    A2 = U0'*Xw;
    b  = [A1(:); A2(:)];
    [eta, ~] = pcg(@afun, b, 1e-2);
    dU = reshape(eta(1:m*R), [m, R]);
    dV = reshape(eta(m*R+1:end), [R, n])';

    %=== (3) 直線探索（Armijo の条件。MMGN_probit.m と同じ）
    alpha = alpha0;
    U1 = U0 + alpha*dU;
    V1 = V0 + alpha*dV;
    G  = dU*V0' + U0*dV';
    g  = G(obs);
    dec = -L*sum(x.*g);            % 探索方向への微分（-L*x = l'(m) なので）

    nBacktrack = 0;
    Mhat = U1*V1';
    mhat = Mhat(obs);
    obj_new = nllOrdered(y, theta, mhat, f);
    while (obj_new > obj_last + beta*alpha*dec) && (nBacktrack <= 100)
        alpha = gamma*alpha;
        U1 = U0 + alpha*dU;
        V1 = V0 + alpha*dV;
        Mhat = U1*V1';
        mhat = Mhat(obs);
        obj_new = nllOrdered(y, theta, mhat, f);
        nBacktrack = nBacktrack + 1;
    end

    %=== (4) theta の更新：M を固定して、ニュートン法を thetaSteps 回
    if thetaSteps > 0
        [theta, obj_new] = newton_theta(y, mhat, theta, k, f, fprime, sigma, thetaSteps);
    end

    obj(iter)         = obj_new;
    alphas(iter)      = alpha;
    nBacktracks(iter) = nBacktrack;

    %=== (5) 目的関数の相対変化が小さければ終わり
    relchange(iter) = abs((obj_last - obj_new) / (obj_last + eps));
    if relchange(iter) < tol
        break;
    end

    U0 = U1;
    V0 = V1;
    mhat_last = mhat;
    obj_last  = obj_new;
end

    function yy = afun(v)
        % J'J とベクトル v の積（MMGN_probit.m の afun と同じ。U0、V0 は今の値を使う）
        Z1 = reshape(v(1:(m*R)), [m, R]);
        Z2 = reshape(v((m*R+1):end), [R, n]);
        ZZ = Z1*V0' + U0*Z2;
        Z3 = reshape(obs .* ZZ(:), [m, n]);
        yy = [reshape(Z3*V0, [], 1); reshape(U0'*Z3, [], 1)];
    end

U = U1;
V = V1;
obj         = obj(1:iter);
relchange   = relchange(1:iter);
alphas      = alphas(1:iter);
nBacktracks = nBacktracks(1:iter);
end


function F = nllOrdered(y, theta, m, f)
% 負の対数尤度 -sum log P(Y = y)（probInterval を使うので、勾配と同じ計算になる）
F = -sum(log(probInterval(theta(y+1) - m, theta(y) - m, f)));
end
