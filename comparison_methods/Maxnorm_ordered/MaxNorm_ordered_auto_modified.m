function [Mhat_Max, rhat, theta, err, outs] = MaxNorm_ordered_auto_modified(Y, k, ind_omega, f, fprime, M, opts)
% Max-norm 1-bit matrix completion with automatic rank selection.
% This version works even when M = [].
%
% Inputs
%   Y         : observed binary matrix; unobserved entries should be 0
%   ind_omega : observation mask, same size as Y (0/1)
%   f         : CDF link, e.g. @(x) normcdf(x,0,sigma)
%   fprime    : derivative of f, e.g. @(x) normpdf(x,0,sigma)
%   M         : true matrix for simulation only; use [] for real data
%   opts      : struct with fields:
%                 rSeq, maxiters, tol, stopping, seed, rate, alpha,
%                 tauSeq (optional)
%
% Outputs
%   Mhat_Max  : estimated matrix
%   rhat      : selected rank
%   err       : relative Frobenius error if M is supplied, else NaN
%   outs      : struct with CVloglik, CVrelerr, Mcell, final_obj, etc.

    if nargin < 7 || isempty(opts)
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

    use_truth = ~isempty(M);

    outs = struct(); %空の構造体を作る
    outs.Mcell      = cell(numR,1); %5×1のセル配列(第2引数書かないと正方行列になる)
    outs.CVrelerr   = nan(numR,1); %nanが5個並んだベクトル(第2引数書かないと正方行列になる)
    outs.CVloglik   = nan(numR,1);
    outs.selected_r = nan(numR,1);

    [d1,d2] = size(Y);
    %Yは1~5, 0(unobserved)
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

    ytest = Y(ind_test > 0);

    rhat = rSeq(1); %再良rankをとりあえず設定
    bestCV = -inf;
    bestInitU = [];
    bestInitV = [];

    missing_entry = setdiff(1:d1*d2, loc_train); %観測されていない要素
    y_train = y;
    y_train(missing_entry) = 0;
    Y_train = reshape(y_train, d1, d2); %行列に

    [UU,S,VV] = svd(Y_train, 'econ');

    theta = zeros(k+1,1);
    y_obs = Y(loc_train);
    theta(1) = -inf;
    theta(k+1) = inf;
    cumfreq = cumsum(accumarray(y_obs,1,[k 1]))/ntrain;   % 累積相対度数
    theta(2:k) = norminv(cumfreq(1:k-1));

    % 同じ値（または逆転）があれば、前の値より少し大きくする
    delta = 1e-3;
    for c = 3:k                      % theta(2) は基準、theta(3) から確認
        if theta(c) <= theta(c-1)
            theta(c) = theta(c-1) + delta;
        end
    end

    sigma_f = 1 / (sqrt(2*pi) * fprime(0));
    for rank_can = 1:numR
        r = rSeq(rank_can); %rank候補
        rr = min(r+1, size(S,1));
        U0 = UU(:,1:rr) * sqrt(S(1:rr,1:rr));
        V0 = VV(:,1:rr) * sqrt(S(1:rr,1:rr)); %U_0 * V_0 ≒ Y_train


        [Mhat_tmp, theta, ~, ~, tau_used, info] = Max_norm_ordered_modified( ...
            Y_train, k, ind_train, theta, f, fprime, r, alpha, U0, V0, M, ...
            'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
        %rank=r+1の推定行列がわかる(U0, V0から作成されている)
        
        [U,S2,V] = svd(Mhat_tmp, 'econ');
        rr2 = min(r, size(S2,1));
        Mhat_r = U(:,1:rr2) * S2(1:rr2,1:rr2) * V(:,1:rr2)'; %先ほどはrank=r+1だった
        theta_r = newton_theta(Y(loc_train), Mhat_r(loc_train), theta, k, f, fprime, sigma_f, 20);
        outs.Mcell{rank_can} = Mhat_r;
        outs.selected_r(rank_can) = r;
        outs.CVloglik(rank_can) = - obj_ordered(ytest, k, theta_r, Mhat_r(ind_test > 0), f);

        if use_truth
            outs.CVrelerr(rank_can) = (norm(Mhat_r - M, 'fro') / norm(M, 'fro'))^2; %真のMがある場合、相対誤差を記録
        end

        if outs.CVloglik(rank_can) > bestCV
            bestCV = outs.CVloglik(rank_can);
            rhat = r;
            rr3 = min(rhat+1, size(S2,1));
            bestInitU = U(:,1:rr3) * sqrt(S2(1:rr3,1:rr3));
            bestInitV = V(:,1:rr3) * sqrt(S2(1:rr3,1:rr3));
            bestTheta = theta;
            outs.best_tau_cv = tau_used;
            outs.best_info_cv = info;
        end
    end

    % Refit using all observed entries
    missing_entry = setdiff(1:d1*d2, omega); %観測されていない要素
    y_all = y;
    y_all(missing_entry) = 0;
    Y_all = reshape(y_all, d1, d2);

    if isempty(bestInitU) || isempty(bestInitV) %すべてのrで検証用の対数尤度が −Inf や NaN になる場合
        [UU,S,VV] = svd(Y_all, 'econ');
        rr = min(rhat+1, size(S,1));
        bestInitU = UU(:,1:rr) * sqrt(S(1:rr,1:rr));
        bestInitV = VV(:,1:rr) * sqrt(S(1:rr,1:rr));
    end

    [Mhat_tmp, theta, relerr_seq, niterations, tau_used, info] = Max_norm_ordered_modified( ...
        Y_all, k, ind_omega, bestTheta, f, fprime, rhat, alpha, bestInitU, bestInitV, M, ...
        'maxiters', maxiters, 'tol', tol, 'stopping', stopping, 'tauSeq', tauSeq);
    %ここでは全てのデータを用いて計算する。rankはtrainデータとtestデータで計算

    [U,S,V] = svd(Mhat_tmp, 'econ');
    rr = min(rhat, size(S,1));
    Mhat_Max = U(:,1:rr) * S(1:rr,1:rr) * V(:,1:rr)';
    
    theta = newton_theta(Y(omega),Mhat_Max(omega), theta, k, f, fprime, sigma_f, 20);


    if use_truth
        err = (norm(Mhat_Max - M, 'fro') / norm(M, 'fro'))^2;
    else
        err = NaN;
    end

    outs.errSeq      = relerr_seq;
    outs.niterations = niterations;
    outs.final_tau   = tau_used;
    outs.final_obj   = info.best_obj;
    outs.final_relchg = info.best_relchg;
end

function opts = setDefaults(opts)
    if ~isfield(opts,'rSeq'),      opts.rSeq = 1:5; end
    if ~isfield(opts,'maxiters'),  opts.maxiters = 1000; end
    if ~isfield(opts,'tol'),       opts.tol = 1e-4; end
    if ~isfield(opts,'stopping'),  opts.stopping = 'objective'; end
    if ~isfield(opts,'seed'),      opts.seed = 2022; end
    if ~isfield(opts,'rate'),      opts.rate = 0.8; end
    if ~isfield(opts,'alpha'),     opts.alpha = []; end
    if ~isfield(opts,'tauSeq'),    opts.tauSeq = []; end
end