function [SIGMA_pred,pred_EB, cnt_pred, theta_pred, M_pred, outs] = EB1_ordered_auto(Y, nmc, max_iter, k, opts)
% MMGN の順序プロビット版。ランク r を観測の 80/20 の分割で選び（検証用の対数尤度が最大のもの）、
% 選んだ r で観測すべてにあてはめ直す（MMGN_probit_auto.m と同じ流れ）。
%
% --INPUTS--
% Y         : 観測値 1..k の行列。未観測は 0
% nmc
% k         : カテゴリの数
% ind_omega : 観測の指示ベクトル（列優先でベクトル化）
% sigma     : ノイズの標準偏差（既知）
% opts      : rSeq、maxiters、tol、alpha0、thetaSteps、seed、rate、verbose（既定値は setDefaults）
%
% --OUTPUTS--
% SIGMA_pred
% pred_EB
% cnt_pred
% theta : 閾値 (k+1)×1。theta(1) = -Inf、theta(k+1) = Inf
% M_pred
% outs  : CVloglik（ランクの候補ごとの検証用の対数尤度の合計）、
%         CVloglikPer（同じものを 1 件あたりにしたもの）、CVtheta、c

if ~exist('opts', 'var')
    opts = [];
end
opts = setDefaults(opts);

[p, q] = size(Y);
burnin = 0;
burnin_pred = 20;

outs = [];
outs.CVloglik    = nan(max_iter, 1); %0からmax_iter-1まで
outs.CVloglikPer = nan(max_iter, 1); %0からmax_iter-1まで
outs.CVtheta     = nan(max_iter, k-1);

%% 学習用と検証用に分ける（MMGN_probit_auto.m と同じ）
rng(opts.seed);
omega     = find(~isnan(Y));
loc_train = randsample(omega, ceil(opts.rate*length(omega)));
loc_test  = setdiff(omega, loc_train);
ind_train = zeros(p*q, 1);
ind_train(loc_train) = 1;
ind_test  = zeros(p*q, 1);
ind_test(loc_test) = 1;
y_train = Y(ind_train > 0);
y_test = Y(ind_test > 0);               % 検証用の観測値
nobs = numel(loc_train);

%% theta の初期値：M = 0 としたときの閾値（学習用データの累積相対度数から）
SIGMA = eye(q);
theta = zeros(k+1,1);
theta(1) = -inf;
theta(k+1) = inf;
cumfreq = cumsum(accumarray(Y(loc_train), 1, [k 1]))/nobs;   % 累積相対度数
theta(2:k) = norminv(cumfreq(1:k-1));

% 同じ値（または逆転）があれば、前の値より少し大きくする
delta = 1e-3;
for c = 3:k                      % theta(2) は基準、theta(3) から確認
    if theta(c) <= theta(c-1)
        theta(c) = theta(c-1) + delta;
    end
end
theta = sqrt(2)*theta;

% スケールを固定する閾値：0 から一番遠い閾値を選ぶ（EB1_ordered と同じ決め方）
% （0 の閾値を固定しても、c*0 = 0 なのでスケールは決まらない）
[theta_absmax, j_fix] = max(abs(theta(2:k)));
j_fix = j_fix + 1;                       % theta の番号に直す（theta(1) = -Inf の分）
if theta_absmax < 1e-6
    warning('EB1_ordered_auto: 有限の閾値がすべて 0 なので、閾値ではスケールを固定できません');
end

%best estimate in terms of the number of iterations of EM (temporary)

mll  = -inf;

%% EMの回数の候補ごとに、学習用データであてはめて、検証用データで比べる

M = zeros(p,q);

for cnt = 1:max_iter
    cnt_test = cnt - 1;

    theta_prev = theta;

    [SIGMA, theta, Mtestset, M] = EB1_ob_onestep(Y,ind_train, ind_test, k, M, SIGMA, theta, nmc, burnin, j_fix);


    outs.CVloglik(cnt)    = loglikehood(y_test, theta_prev, Mtestset);
    outs.CVloglikPer(cnt) = outs.CVloglik(cnt) / numel(y_test);
    outs.CVtheta(cnt, :)  = theta_prev(2:k)';

    if opts.verbose
        fprintf('更新 = %d : CV loglik/件 = %.4f, theta = [%s]\n', cnt_test, outs.CVloglikPer(cnt), sprintf(' %.3f', theta_prev(2:k)));
    end
    if outs.CVloglik(cnt) > mll
        cnt_pred = cnt_test;
        mll  = outs.CVloglik(cnt);
        SIGMA_best = SIGMA;
        theta_best = theta;
    end
    if cnt_test >= cnt_pred + opts.patience
        break;
    end
end

nrun = cnt;
outs.nupdate     = (0:nrun-1)';
outs.CVloglik    = outs.CVloglik(1:nrun);
outs.CVloglikPer = outs.CVloglikPer(1:nrun);
outs.CVtheta     = outs.CVtheta(1:nrun, :);

%% 選んだ cnt で、観測すべてにあてはめ直す（初期値取り直す）
 % 固定する閾値の番号 j_fix も検証と同じものを渡す（EPS は既定値と同じ 0）
 [SIGMA_pred, pred_EB, cnt, theta_pred, M_pred] = EB1_ordered(Y,nmc,cnt_pred,k,0,0,j_fix);
end



function opts = setDefaults(opts)
if ~isfield(opts, 'seed'),       opts.seed = 2022;      end
if ~isfield(opts, 'rate'),       opts.rate = 0.8;       end
if ~isfield(opts, 'patience'),   opts.patience = 3;     end
if ~isfield(opts, 'verbose'),    opts.verbose = true;   end
end


function F = loglikehood(y, theta, Mset)
    u = theta(y+1) - Mset;                % 区間の上端
    l = theta(y)   - Mset;                % 区間の下端
    P = probInterval(u, l, @normcdf);
    F = sum(log(mean(P, 2)));
end