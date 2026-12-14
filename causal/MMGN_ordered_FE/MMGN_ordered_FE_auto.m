function [U, V, rhat, theta, outs, alpha, beta] = MMGN_ordered_FE_auto(Y, k, ind_omega, sigma, opts)
% MMGN 順序版＋二元固定効果。ランク r を観測の 80/20 の分割で選び（検証用の対数尤度が最大のもの）、
% 選んだ r で観測すべてにあてはめ直す（MMGN_ordered_auto.m と同じ流れ）。r = 0 も候補に入る（= DiD）。
%
% --INPUTS--
% Y         : 観測値 1..k の行列。未観測は 0
% k         : カテゴリの数
% ind_omega : 観測の指示ベクトル（列優先でベクトル化）
% sigma     : ノイズの標準偏差。1 を想定
% opts      : rSeq、maxiters、tol、alpha0、thetaSteps、seed、rate、verbose（既定値は setDefaults）
%
% --OUTPUTS--
% U, V        : 低ランク部分 L = U*V'（二重中心化済み）
% rhat        : 選んだランク
% theta       : 閾値 (k+1)×1。theta(1) = -Inf、theta(k+1) = Inf
% outs        : CVloglik、CVloglikPer、CVtheta、CViters（ランクの候補ごと）、obj（最後のあてはめ）
% alpha, beta : 固定効果。Mhat = U*V' + alpha + beta'（±Inf / NaN を含むことがある）

if ~exist('opts', 'var')
    opts = [];
end
opts = setDefaults(opts);
rSeq = opts.rSeq;
numR = length(rSeq);
mmgnArgs = {'maxiters', opts.maxiters, 'tol', opts.tol, ...
            'alpha0', opts.alpha0, 'thetaSteps', opts.thetaSteps};
f = @(x) normcdf(x);
[m, n] = size(Y);

outs = [];
outs.CVloglik    = nan(numR, 1);
outs.CVloglikPer = nan(numR, 1);
outs.CVtheta     = cell(numR, 1);
outs.CViters     = nan(numR, 1);

%% 学習用と検証用に分ける（MMGN_ordered_auto.m と同じ）
rng(opts.seed);
omega     = find(ind_omega);
loc_train = randsample(omega, ceil(opts.rate*length(omega)));
loc_test  = setdiff(omega, loc_train);
ind_train = zeros(m*n, 1);
ind_train(loc_train) = 1;
ind_test  = zeros(m*n, 1);
ind_test(loc_test) = 1;

%% 固定効果だけの初期値（学習用データで did_ordered）
Ytr = nan(m, n);
Ytr(loc_train) = Y(loc_train);
[theta_init, a0, b0] = did_ordered(Ytr, k);

%% U と V の初期値：固定効果だけのときの勾配 G（dlogP/dM）の上位の特異ベクトル
M0 = a0 + b0';
Ytmp = Ytr;
Ytmp(~isfinite(M0)) = NaN;         % alpha, beta が ±Inf / NaN の個体・時点は使わない
M0(~isfinite(M0)) = 0;
[~, G0] = oprobit_grad_hess(Ytmp, M0, theta_init);
rmax = max(1, min([max(rSeq), m, n]));
[UU, S, VV] = svds(G0, rmax);

%% ランクの候補ごとに、学習用データであてはめて、検証用データで比べる
rhat = rSeq(1);
mll  = -inf;
for rank_cand = 1:numR
    r  = rSeq(rank_cand);
    U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
    V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));
    [Ur, Vr, th, ar, br, relch] = MMGN_probit_ordered_FE(Y, k, ind_train, sigma, r, U0, V0, ...
                                                         theta_init, a0, b0, mmgnArgs{:});
    Mhat = Ur*Vr' + ar + br';
    ok = (ind_test > 0) & isfinite(Mhat(:));      % ±Inf / NaN の個体・時点はどの r でも同じなので除く
    d = Y(ok);
    outs.CVloglik(rank_cand)    = -obj_ordered(d, k, th, Mhat(ok), f);
    outs.CVloglikPer(rank_cand) = outs.CVloglik(rank_cand) / numel(d);
    outs.CVtheta{rank_cand}     = th;
    outs.CViters(rank_cand)     = numel(relch);
    if opts.verbose
        fprintf('r = %d : 反復 %d 回, CV loglik/件 = %.4f, theta = [%s]\n', r, numel(relch), ...
                outs.CVloglikPer(rank_cand), sprintf(' %.3f', th(2:k)));
    end
    if outs.CVloglik(rank_cand) > mll
        rhat = r;
        mll  = outs.CVloglik(rank_cand);
        U00 = Ur;  V00 = Vr;  a00 = ar;  b00 = br;
        theta_best = th;
    end
end

%% 選んだ rhat で、観測すべてにあてはめ直す（選んだときの解から続ける）
[U, V, theta, alpha, beta, ~, outs.obj] = MMGN_probit_ordered_FE(Y, k, ind_omega, sigma, rhat, ...
                                              U00, V00, theta_best, a00, b00, mmgnArgs{:});
if opts.verbose
    fprintf('選んだランク rhat = %d（最後のあてはめは %d 回）\n', rhat, numel(outs.obj));
end
end


function opts = setDefaults(opts)
if ~isfield(opts, 'rSeq'),       opts.rSeq = 0:5;       end
if ~isfield(opts, 'maxiters'),   opts.maxiters = 100;   end
if ~isfield(opts, 'tol'),        opts.tol = 1e-4;       end
if ~isfield(opts, 'alpha0'),     opts.alpha0 = 1;       end
if ~isfield(opts, 'thetaSteps'), opts.thetaSteps = 1;   end
if ~isfield(opts, 'seed'),       opts.seed = 2022;      end
if ~isfield(opts, 'rate'),       opts.rate = 0.8;       end
if ~isfield(opts, 'verbose'),    opts.verbose = true;   end
end
