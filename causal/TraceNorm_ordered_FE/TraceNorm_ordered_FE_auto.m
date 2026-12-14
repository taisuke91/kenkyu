function [Mhat_all, rhat, theta_all, err, outs, alpha_all, beta_all, L_all] = ...
    TraceNorm_ordered_FE_auto(Y, k, ind_omega, f, fprime, rSeq, rate, seed, M, options)
% TraceNorm 順序版＋二元固定効果（ランク r をデータから選ぶ）。TraceNorm_ordered_auto.m と同じ流れ。
%   M = L + alpha*1' + 1*beta',  ||L||_* <= radius = alpha_bd*sqrt(d1*d2*r)
% 固定効果は核ノルムの制約の外（罰則なし）。r ごとに、学習用データで次を繰り返す（最大 50 回）。
%   (1) L の更新：spgSolver ＋ projNucnorm（固定効果をずらし量として足した logObjectiveOrdered）
%   (2) L の行平均・列平均を alpha, beta に移す（fe_double_center）
%   (3) alpha, beta をニュートン法で 1 回ずつ（newton_alpha, newton_beta。beta_1 = 0）
%   (4) theta をニュートン法で 1 回（newton_theta。theta(2) は固定）
% その後 SVD でランク r に切り詰め、二重中心化して、L を固定したまま (3)(4) を 20 回。
% r = 0 なら L = 0 で、did_ordered と同じモデルになる。
%
% --INPUTS-----------------------------------------------------------------------
% Y: observed ordinal data matrix (1..k), unobserved entries are coded as zero
% ind_omega: the indicator vector of observations (column-major vectorization)
% f, fprime: CDF of the noise and its derivative（sigma = 1 を想定）
% rSeq: a grid of values for the estimated rank（0 を含めてよい）
% rate: the percentage of data to be used as the training set (default: 0.8)
% seed: set seed to generate reproducible outputs
% M: 核ノルムの半径を決める行列（radius = max(abs(M(:)))*sqrt(d1*d2*r)。TraceNorm_ordered と同じ）
% options: Options for spgSolver
%
% --OUTPUTS-----------------------------------------------------------------------
% Mhat_all: L + alpha + beta'（±Inf / NaN を含むことがある）
% rhat: the selected rank
% theta_all: 閾値 (k+1)×1
% err: NaN（固定効果つきでは真の M との比較はしない）
% outs: Mcell, CVloglik（ランクの候補ごと）
% alpha_all, beta_all, L_all: 固定効果と低ランク部分

alpha_bd = max(abs(M(:)));          % 核ノルムの半径の係数（TraceNorm_ordered と同じ）
numR = length(rSeq);
outs = [];
outs.Mcell = cell(numR, 1);
outs.CVloglik = nan(numR, 1);
err = NaN;

[d1, d2] = size(Y);

%% Generate the training data set（TraceNorm_ordered_auto と同じ）
rng(seed);
omega = find(ind_omega);
loc_train = randsample(omega, ceil(rate*length(omega)));
loc_test =  setdiff(omega, loc_train);
ind_train = zeros(d1*d2, 1);
ind_train(loc_train) = 1;
ind_test = zeros(d1*d2, 1);
ind_test(loc_test) = 1;

%% 固定効果だけの初期値（学習用データで did_ordered）と、L の初期値（勾配の上位の特異ベクトル）
Ytr = nan(d1, d2);
Ytr(loc_train) = Y(loc_train);
[theta0, a0, b0] = did_ordered(Ytr, k);
M0 = a0 + b0';
Ytmp = Ytr;
Ytmp(~isfinite(M0)) = NaN;
M0(~isfinite(M0)) = 0;
[~, G0] = oprobit_grad_hess(Ytmp, M0, theta0);
[UU, S, VV] = svd(G0, 'econ');

%% main loop to estimate r
rhat = rSeq(1);
mll = -inf;
for rank_cand = 1:numR
    r = rSeq(rank_cand);
    L0 = UU(:, 1:r)*S(1:r, 1:r)*VV(:, 1:r)';
    [L, th, a, b] = fit_fixed_rank(Y, k, ind_train, r, L0, theta0, a0, b0, alpha_bd, options, f, fprime);
    Mhat = L + a + b';
    outs.Mcell{rank_cand,1} = Mhat;

    % compute the prediction error on the testing set（±Inf / NaN の個体・時点は除く）
    ok = (ind_test > 0) & isfinite(Mhat(:));
    d = Y(ok);
    outs.CVloglik(rank_cand, 1) = -obj_ordered(d, k, th, Mhat(ok), f);
    fprintf('r=%d  CV loglik/件 = %.4f\n', r, outs.CVloglik(rank_cand)/numel(d));

    if outs.CVloglik(rank_cand, 1) > mll
        rhat = r;
        mll = outs.CVloglik(rank_cand, 1);
        L_best = L;  a_best = a;  b_best = b;  theta_best = th;
    end
end

%% Now use rhat to reestimate the model（観測すべてで、選んだときの解から続ける）
[L_all, theta_all, alpha_all, beta_all] = fit_fixed_rank(Y, k, ind_omega, rhat, L_best, ...
                                              theta_best, a_best, b_best, alpha_bd, options, f, fprime);
Mhat_all = L_all + alpha_all + beta_all';
end


function [L, theta, alpha, beta] = fit_fixed_rank(Y, k, ind, r, L0, theta, alpha, beta, alpha_bd, options, f, fprime)
% ランク r を固定して、L, alpha, beta, theta を推定する（ind のセルだけ使う）
[d1, d2] = size(Y);
Yn = nan(d1, d2);
Yn(ind > 0) = Y(ind > 0);
[rows, cols, alpha_fix, beta_fix] = fe_separation(Yn, k);
Ys = Yn(rows, cols);
[ps, qs] = size(Ys);
obs = ~isnan(Ys(:));
loc = find(obs);
yv = zeros(ps*qs, 1);
yv(obs) = Ys(obs);
a = alpha(rows);  a(~isfinite(a)) = 0;
b = beta(cols);   b(~isfinite(b)) = 0;
b = b - b(1);
Ls = L0(rows, cols);

if r > 0
    radius = alpha_bd * sqrt(ps*qs*r);   % 半径
    funProj = @(x,projTol,projData) projNucnorm(x, ps, qs, radius, projTol, projData);
    obj_old = inf;
    for loopOfOptimization = 1:50
        % (1) L の更新：固定効果をずらし量として足した目的関数を spgSolver で
        off = reshape(a + b', [], 1);
        funObj = @(x) logObjectiveOrdered(x + off, yv, loc, theta, f, fprime);
        x = spgSolver(funObj, funProj, Ls(:), options);
        Ls = reshape(x, ps, qs);
        % (2) 二重中心化
        [Ls, a, b] = fe_double_center(Ls, a, b);
        % (3)(4) alpha, beta, theta をニュートン法で 1 回ずつ
        [a, b, theta, obj] = fe_newton(Ys, obs, k, theta, a, b, Ls);
        if abs(obj_old - obj) < 1e-6 * abs(obj)
            break;
        end
        obj_old = obj;
    end
    % trunc SVD to guarantee rank r
    [U, S2, V] = svd(Ls, 'econ');
    Ls = U(:,1:r)*S2(1:r,1:r)*V(:,1:r)';
    [Ls, a, b] = fe_double_center(Ls, a, b);
else
    Ls = zeros(ps, qs);
end
% L を固定して alpha, beta, theta を 20 回（TraceNorm_ordered の newton_theta 20 回にあたる）
for it = 1:20
    [a, b, theta] = fe_newton(Ys, obs, k, theta, a, b, Ls);
end

L = zeros(d1, d2);  L(rows, cols) = Ls;
alpha = alpha_fix;  alpha(rows) = a;
beta  = beta_fix;   beta(cols)  = b;
end


function [a, b, theta, obj] = fe_newton(Ys, obs, k, theta, a, b, Ls)
a = newton_alpha(Ys, theta, a, b, Ls);
b = newton_beta(Ys, theta, a, b, Ls);
Mv = Ls + a + b';
[theta, obj] = newton_theta(Ys(obs), Mv(obs), theta, k, @normcdf, @normpdf, 1, 1, 2);
end
