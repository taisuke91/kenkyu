function [Mhat_Max, rhat, theta, err, outs, alpha_fe, beta_fe, L_Max] = ...
    MaxNorm_ordered_FE_auto_modified(Y, k, ind_omega, f, fprime, opts)
% Max-norm 順序版＋二元固定効果（ランクを自動で選ぶ）。MaxNorm_ordered_auto_modified.m と同じ流れ。
%   M = L + alpha*1' + 1*beta',  L = U*V'（U, V の各行の 2 乗ノルム <= opts.alpha*sqrt(r)）
% 固定効果はノルムの制約の外（罰則なし）。ランクの候補に r = 0（= did_ordered）を含めてよい。
%
% Inputs
%   Y         : observed ordinal matrix (1..k); unobserved entries should be 0
%   ind_omega : observation mask (0/1)
%   f, fprime : sigma = 1 の正規分布の CDF と密度
%   M         : 使わない（元との互換のため。[] でよい）
%   opts      : rSeq [0:5], maxiters [1000], tol [1e-4], stopping, seed [2022], rate [0.8],
%               alpha（ノルムの上限の係数。必須）, tauSeq
%
% Outputs
%   Mhat_Max  : L + alpha + beta'（±Inf / NaN を含むことがある）
%   rhat      : selected rank
%   theta     : 閾値 (k+1)×1
%   err       : NaN
%   outs      : CVloglik, Mcell など
%   alpha_fe, beta_fe, L_Max : 固定効果と低ランク部分

    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    opts = setDefaults(opts);
    maxiters = opts.maxiters;
    tol      = opts.tol;
    stopping = opts.stopping;
    rSeq     = opts.rSeq;
    numR     = numel(rSeq);
    alpha    = opts.alpha;
    tauSeq   = opts.tauSeq;
    if isempty(alpha) || ~isscalar(alpha) || alpha <= 0
        error('For real data, set opts.alpha to a positive scalar.');
    end
    err = NaN;

    outs = struct();
    outs.Mcell      = cell(numR,1);
    outs.CVloglik   = nan(numR,1);
    outs.selected_r = nan(numR,1);

    [d1,d2] = size(Y);
    y = Y(:); %Yを1行のベクトルに

    % 学習用と検証用に分ける（元と同じ）
    rng(opts.seed);
    omega = find(ind_omega);
    ntrain = ceil(opts.rate * numel(omega));
    loc_train = randsample(omega, ntrain);
    loc_test  = setdiff(omega, loc_train);

    ind_train = zeros(d1*d2,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(d1*d2,1);
    ind_test(loc_test) = 1;

    rhat = rSeq(1); %再良rankをとりあえず設定
    bestCV = -inf;

    % 固定効果だけの初期値（学習用データで did_ordered）と、U, V の初期値（勾配の上位の特異ベクトル）
    Y_zero = nan(d1, d2);
    Y_zero(loc_train) = Y(loc_train);
    [theta0, a0, b0] = did_ordered(Y_zero, k);
    M0 = a0 + b0'; %M = L + a + b'
    Ytmp = Y_zero;
    Ytmp(~isfinite(M0)) = NaN;
    M0(~isfinite(M0)) = 0;
    [~, G0] = oprobit_grad_hess(Ytmp, M0, theta0); %各セルの勾配 G0 = dlogP/dM
    [UU, S, VV] = svd(G0, 'econ');


    for rank_can = 1:numR
        r = rSeq(rank_can);
        if r == 0
            % ランク 0：固定効果だけ（did_ordered と同じ）
            [th_r, a_r, b_r] = did_ordered(Y_zero, k);
            L_r = zeros(d1, d2);
            U_r = zeros(d1, 1);
            V_r = zeros(d2, 1);
        else
            rr = min(r+1, size(S,1));
            U0 = UU(:,1:rr) * sqrt(S(1:rr,1:rr));
            V0 = VV(:,1:rr) * sqrt(S(1:rr,1:rr));
            [L_tmp, th_tmp, a_r, b_r] = Max_norm_ordered_FE_modified( ...
                Y, k, ind_train, theta0, f, fprime, r, alpha, U0, V0, a0, b0, [], ...
                'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
            
            %ランクrにしてLを固定して alpha, beta, theta を 20 回
            [L_r, th_r, a_r, b_r] = truncate_refine(Y, k, ind_train, r, L_tmp, th_tmp, a_r, b_r);
            [U, S2, V] = svd(L_r, 'econ');
            rr2 = min(rr, size(S2,1));
            U_r = U(:,1:rr2) * sqrt(S2(1:rr2,1:rr2));
            V_r = V(:,1:rr2) * sqrt(S2(1:rr2,1:rr2));
        end
        Mhat_r = L_r + a_r + b_r';
        outs.Mcell{rank_can} = Mhat_r;
        outs.selected_r(rank_can) = r;
        ok = (ind_test > 0) & isfinite(Mhat_r(:));    % ±Inf / NaN の個体・時点は除く
        outs.CVloglik(rank_can) = -obj_ordered(Y(ok), k, th_r, Mhat_r(ok), f);
        fprintf('r=%d  CV loglik/件 = %.4f\n', r, outs.CVloglik(rank_can)/nnz(ok));

        if outs.CVloglik(rank_can) > bestCV
            bestCV = outs.CVloglik(rank_can);
            rhat = r;
            bestU = U_r;
            bestV = V_r;
            bestTheta = th_r;
            bestA = a_r;
            bestB = b_r;
        end
    end

    % Refit using all observed entries
    if rhat == 0
        Yall = nan(d1, d2);
        Yall(omega) = Y(omega);
        [theta, alpha_fe, beta_fe] = did_ordered(Yall, k);
        L_Max = zeros(d1, d2);
    else
        [L_tmp, th_tmp, a_r, b_r] = Max_norm_ordered_FE_modified( ...
            Y, k, ind_omega, bestTheta, f, fprime, rhat, alpha, bestU, bestV, bestA, bestB, [], ...
            'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
        [L_Max, theta, alpha_fe, beta_fe] = truncate_refine(Y, k, ind_omega, rhat, L_tmp, th_tmp, a_r, b_r);
    end
    Mhat_Max = L_Max + alpha_fe + beta_fe';
end


function [L, theta, a, b] = truncate_refine(Y, k, ind, r, L, theta, a, b)
%ランクrにして、L を固定したまま alpha, beta, theta を更新する
[d1, d2] = size(Y);
Yn = nan(d1, d2);
Yn(ind > 0) = Y(ind > 0);
[rows, cols] = fe_separation(Yn, k);
Ys = Yn(rows, cols);
obs = ~isnan(Ys);
Ls = L(rows, cols);
[U, S, V] = svd(Ls, 'econ');
Ls = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
as = a(rows);  bs = b(cols);
[Ls, as, bs] = fe_double_center(Ls, as, bs);
for it = 1:20
    as = newton_alpha(Ys, theta, as, bs, Ls);
    bs = newton_beta(Ys, theta, as, bs, Ls);
    Mv = Ls + as + bs';
    theta = newton_theta(Ys(obs), Mv(obs), theta, k, @normcdf, @normpdf, 1, 1, 2);
end
L = zeros(d1, d2);  L(rows, cols) = Ls;
a(rows) = as;  b(cols) = bs;
end


function opts = setDefaults(opts)
    if ~isfield(opts,'rSeq'),      opts.rSeq = 0:5; end
    if ~isfield(opts,'maxiters'),  opts.maxiters = 1000; end
    if ~isfield(opts,'tol'),       opts.tol = 1e-4; end
    if ~isfield(opts,'stopping'),  opts.stopping = 'objective'; end
    if ~isfield(opts,'seed'),      opts.seed = 2022; end
    if ~isfield(opts,'rate'),      opts.rate = 0.8; end
    if ~isfield(opts,'alpha'),     opts.alpha = []; end
    if ~isfield(opts,'tauSeq'),    opts.tauSeq = []; end
end
