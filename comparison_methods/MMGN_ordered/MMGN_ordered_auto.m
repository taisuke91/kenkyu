function [U, V, rhat, theta, outs] = MMGN_ordered_auto(Y, k, ind_omega, sigma, opts)
% MMGN の順序プロビット版。ランク r を観測の 80/20 の分割で選び（検証用の対数尤度が最大のもの）、
% 選んだ r で観測すべてにあてはめ直す（MMGN_probit_auto.m と同じ流れ）。
%
% --INPUTS--
% Y         : 観測値 1..k の行列。未観測は 0
% k         : カテゴリの数
% ind_omega : 観測の指示ベクトル（列優先でベクトル化）
% sigma     : ノイズの標準偏差（既知）
% opts      : rSeq、maxiters、tol、alpha0、thetaSteps、seed、rate、verbose（既定値は setDefaults）
%
% --OUTPUTS--
% U, V  : Mhat = U*V'
% rhat  : 選んだランク
% theta : 閾値 (k+1)×1。theta(1) = -Inf、theta(k+1) = Inf
% outs  : CVloglik（ランクの候補ごとの検証用の対数尤度の合計）、
%         CVloglikPer（同じものを 1 件あたりにしたもの）、CVtheta、CViters、
%         obj（最後のあてはめの目的関数の列）

if ~exist('opts', 'var')
    opts = [];
end
opts = setDefaults(opts);
rSeq = opts.rSeq;
numR = length(rSeq);
mmgnArgs = {'maxiters', opts.maxiters, 'tol', opts.tol, ...
            'alpha0', opts.alpha0, 'thetaSteps', opts.thetaSteps};

f = @(x) normcdf(x, 0, sigma);
[m, n] = size(Y);

outs = [];
outs.CVloglik    = nan(numR, 1);
outs.CVloglikPer = nan(numR, 1);
outs.CVtheta     = cell(numR, 1);
outs.CViters     = nan(numR, 1);

%% 学習用と検証用に分ける（MMGN_probit_auto.m と同じ）
rng(opts.seed);
omega     = find(ind_omega);
loc_train = randsample(omega, ceil(opts.rate*length(omega)));
loc_test  = setdiff(omega, loc_train);
ind_train = zeros(m*n, 1);
ind_train(loc_train) = 1;
ind_test  = zeros(m*n, 1);
ind_test(loc_test) = 1;
d = Y(ind_test > 0);               % 検証用の観測値

%% theta の初期値：M = 0 としたときの閾値（学習用データの累積相対度数から）
cumfreq = cumsum(accumarray(Y(loc_train), 1, [k 1])) / numel(loc_train);
cumfreq = min(max(cumfreq(1:k-1), 1e-3), 1 - 1e-3);   % ±Inf にしない
theta_init = [-Inf; sigma*norminv(cumfreq); Inf];
for c = 3:k                        % 同じ値（または逆転）があれば、少し大きくする
    if theta_init(c) <= theta_init(c-1)
        theta_init(c) = theta_init(c-1) + 1e-3;
    end
end

%% U と V の初期値：潜在スコア s_c = E[Z | Y = c]（M = 0 のとき）を入れた行列の SVD
s = sigma^2 * (normpdf(theta_init(1:k), 0, sigma) - normpdf(theta_init(2:k+1), 0, sigma)) ./ ...
    (normcdf(theta_init(2:k+1), 0, sigma) - normcdf(theta_init(1:k), 0, sigma));
Y_score = zeros(m, n);
Y_score(loc_train) = s(Y(loc_train));   % 学習用だけ。検証用と未観測は 0
rmax = min([max(rSeq), m, n]);
[UU, S, VV] = svds(Y_score, rmax);      % 上位 rmax 個だけ（フル SVD より速い）

%best estimate in terms of the rank (temporary)
rhat = rSeq(1);
mll  = -inf;
U00  = UU(:, 1:rhat)*sqrt(S(1:rhat, 1:rhat));
V00  = VV(:, 1:rhat)*sqrt(S(1:rhat, 1:rhat));
theta_best = theta_init;

%% ランクの候補ごとに、学習用データであてはめて、検証用データで比べる
for rank_cand = 1:numR
    r  = rSeq(rank_cand);
    U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
    V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));
    [U, V, theta, relch] = MMGN_probit_ordered(Y, k, ind_train, sigma, r, U0, V0, ...
                                               theta_init, mmgnArgs{:});
    Mhat = U*V';
    outs.CVloglik(rank_cand)    = -nllOrdered(d, theta, Mhat(ind_test > 0), f);
    outs.CVloglikPer(rank_cand) = outs.CVloglik(rank_cand) / numel(d);
    outs.CVtheta{rank_cand}     = theta;
    outs.CViters(rank_cand)     = numel(relch);
    if opts.verbose
        fprintf('r = %d : 反復 %d 回, CV loglik/件 = %.4f, theta = [%s]\n', r, numel(relch), ...
                outs.CVloglikPer(rank_cand), sprintf(' %.3f', theta(2:k)));
    end
    if outs.CVloglik(rank_cand) > mll
        rhat = r;
        mll  = outs.CVloglik(rank_cand);
        U00  = U;
        V00  = V;
        theta_best = theta;
    end
end

%% 選んだ rhat で、観測すべてにあてはめ直す（選んだときの解から続ける）
[U, V, theta, ~, outs.obj] = MMGN_probit_ordered(Y, k, ind_omega, sigma, rhat, ...
                                                 U00, V00, theta_best, mmgnArgs{:});
if opts.verbose
    fprintf('選んだランク rhat = %d（最後のあてはめは %d 回）\n', rhat, numel(outs.obj));
end
end


function opts = setDefaults(opts)
if ~isfield(opts, 'rSeq'),       opts.rSeq = 1:5;       end
if ~isfield(opts, 'maxiters'),   opts.maxiters = 100;   end
if ~isfield(opts, 'tol'),        opts.tol = 1e-4;       end
if ~isfield(opts, 'alpha0'),     opts.alpha0 = 1;       end
if ~isfield(opts, 'thetaSteps'), opts.thetaSteps = 1;   end
if ~isfield(opts, 'seed'),       opts.seed = 2022;      end
if ~isfield(opts, 'rate'),       opts.rate = 0.8;       end
if ~isfield(opts, 'verbose'),    opts.verbose = true;   end
end

function F = nllOrdered(y, theta, m, f)
    % 負の対数尤度 -sum log P(Y = y)
    F = -sum(log(probInterval(theta(y+1) - m, theta(y) - m, f)));
end