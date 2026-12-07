addpath(genpath('./comparison_methods'));

nmc = 100;
p = 1000;
q = 100;
r = 5;
max_rank = 10;
rho = 0.5;
sigma = 1;
ss = 0.25:0.25:2; %0.25から2まで

MSE_MMGN = zeros(length(ss),nmc);
MSE_Trace = zeros(length(ss),nmc);
MSE_Max = zeros(length(ss),nmc);
MSE_EB1 = zeros(length(ss),nmc);
MSE_EB2 = zeros(length(ss),nmc);
hellinger_MMGN = zeros(length(ss),nmc);
hellinger_Trace = zeros(length(ss),nmc);
hellinger_Max = zeros(length(ss),nmc);
hellinger_EB1 = zeros(length(ss),nmc);
hellinger_EB2 = zeros(length(ss),nmc);
hellinger_unobs_MMGN = zeros(length(ss),nmc);
hellinger_unobs_Trace = zeros(length(ss),nmc);
hellinger_unobs_Max = zeros(length(ss),nmc);
hellinger_unobs_EB1 = zeros(length(ss),nmc);
hellinger_unobs_EB2 = zeros(length(ss),nmc);
KL_MMGN = zeros(length(ss),nmc);
KL_Trace = zeros(length(ss),nmc);
KL_Max = zeros(length(ss),nmc);
KL_EB1 = zeros(length(ss),nmc);
KL_EB2 = zeros(length(ss),nmc);
KL_unobs_MMGN = zeros(length(ss),nmc);
KL_unobs_Trace = zeros(length(ss),nmc);
KL_unobs_Max = zeros(length(ss),nmc);
KL_unobs_EB1 = zeros(length(ss),nmc);
KL_unobs_EB2 = zeros(length(ss),nmc);
time_MMGN = zeros(length(ss),nmc);
time_Trace = zeros(length(ss),nmc);
time_Max = zeros(length(ss),nmc);
time_EB1 = zeros(length(ss),nmc);
time_EB2 = zeros(length(ss),nmc);
% ECE・交差エントロピー（未観測セル）。名前を「指標_手法」にしておくと export_sim_results が読む
ECE_unobs_MMGN = zeros(length(ss),nmc);
ECE_unobs_Trace = zeros(length(ss),nmc);
ECE_unobs_Max = zeros(length(ss),nmc);
ECE_unobs_EB1 = zeros(length(ss),nmc);
ECE_unobs_EB2 = zeros(length(ss),nmc);
ECE_unobs_TrueProb = zeros(length(ss),nmc);
ECEtrue_unobs_MMGN = zeros(length(ss),nmc);
ECEtrue_unobs_Trace = zeros(length(ss),nmc);
ECEtrue_unobs_Max = zeros(length(ss),nmc);
ECEtrue_unobs_EB1 = zeros(length(ss),nmc);
ECEtrue_unobs_EB2 = zeros(length(ss),nmc);
CE_unobs_MMGN = zeros(length(ss),nmc);
CE_unobs_Trace = zeros(length(ss),nmc);
CE_unobs_Max = zeros(length(ss),nmc);
CE_unobs_EB1 = zeros(length(ss),nmc);
CE_unobs_EB2 = zeros(length(ss),nmc);
CE_unobs_TrueProb = zeros(length(ss),nmc);
% LIK：正解のカテゴリの予測確率の平均（未観測セル。大きいほど良い）
LIK_unobs_MMGN = zeros(length(ss),nmc);
LIK_unobs_Trace = zeros(length(ss),nmc);
LIK_unobs_Max = zeros(length(ss),nmc);
LIK_unobs_EB1 = zeros(length(ss),nmc);
LIK_unobs_EB2 = zeros(length(ss),nmc);
LIK_unobs_TrueProb = zeros(length(ss),nmc);
% Accuracy：予測確率が最大のカテゴリが正解と一致した割合（未観測セル。大きいほど良い）
accuracy_unobs_Max = zeros(length(ss),nmc);
accuracy_unobs_Trace = zeros(length(ss),nmc);
accuracy_unobs_MMGN = zeros(length(ss),nmc);
accuracy_unobs_EB1 = zeros(length(ss),nmc);
accuracy_unobs_EB2 = zeros(length(ss),nmc);
accuracy_unobs_TrueProb = zeros(length(ss),nmc);
% 選ばれたランク（MMGN・TraceNorm・MaxNorm）と、検証で選んだ EM の回数 T*（EB1・EB2）
% EM の回数は 0 になることがあるので、zeros ではなく nan で用意する
% （export_sim_results は「0 = まだ回していない」とみなして捨てるため）
rank_MMGN  = nan(length(ss),nmc);
rank_Trace = nan(length(ss),nmc);
rank_Max   = nan(length(ss),nmc);
iter_EB1   = nan(length(ss),nmc);
iter_EB2   = nan(length(ss),nmc);
nbin = 10;   % ECE のビンの数（MovieLens と同じ）


for is=1:length(ss)
    s = ss(is);
    theta = [-Inf; sqrt(sigma^2 + s^2*r/9) * norminv((1:5-1)'/5); Inf];
    parfor mc=1:nmc
        rng(mc);
        fprintf('s = %.2f, mc = %d\n', s, mc);
        M = s*(2*rand(p,r)-1)*(2*rand(r,q)-1);
        Y0 = discretize(M+sigma*randn(p,q), theta);
        omega = randsample(p*q, floor(rho*p*q));
        ind_omega = zeros(p*q,1);
        ind_omega(omega) = 1;
        y = Y0(:);
        y(ind_omega==0) = NaN;
        Y = reshape(y,[p,q]);
        obs = double(~isnan(Y));
        Ptrue = zeros(p,q,5);
        for c = 1:5
            Ptrue(:,:,c) = normcdf(theta(c+1)-M, 0, sigma) - normcdf(theta(c)-M, 0, sigma);
        end
        C = calib_ordered(Ptrue, Y0, ~obs, nbin);
        ECE_unobs_TrueProb(is,mc) = C.ECE_mean;   % ラベルのばらつきだけで生じる ECE の下限
        CE_unobs_TrueProb(is,mc) = C.CE;          % 交差エントロピーの下限
        LIK_unobs_TrueProb(is,mc) = C.LIK;         % 真の確率で予測したときの LIK（参考。LIK の上限ではない）
        accuracy_unobs_TrueProb(is,mc) = C.acc;    % 真の確率の最頻値で予測したときの Accuracy（ベイズ最適なので、期待値では上限）

        % MMGN
        t0 = tic;
        [pred_MMGN,Mhat_MMGN,rhat_MMGN, theta_MMGN] = MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
        time_MMGN(is,mc) = toc(t0);
        rank_MMGN(is,mc) = rhat_MMGN;   % 選ばれたランク
        shift = mean(theta_MMGN(2:5)) - mean(theta(2:5));
        MSE_MMGN(is,mc) = norm(Mhat_MMGN-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_MMGN);
        hellinger_MMGN(is,mc) = mean(h, 'all');
        hellinger_unobs_MMGN(is,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_MMGN);
        KL_MMGN(is,mc) = mean(KL, 'all');
        KL_unobs_MMGN(is,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_MMGN, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_MMGN(is,mc) = C.ECE_mean;
        ECEtrue_unobs_MMGN(is,mc) = C.ECEtrue_mean;
        CE_unobs_MMGN(is,mc) = C.CE;
        LIK_unobs_MMGN(is,mc) = C.LIK;
        accuracy_unobs_MMGN(is,mc) = C.acc;

        % TraceNorm
        t0 = tic;
        [pred_Trace,Mhat_Trace,rhat_Trace, theta_Trace] = TraceNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Trace(is,mc) = toc(t0);
        rank_Trace(is,mc) = rhat_Trace;   % 選ばれたランク
        shift = mean(theta_Trace(2:5)) - mean(theta(2:5));
        MSE_Trace(is,mc) = norm(Mhat_Trace-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_Trace);
        hellinger_Trace(is,mc) = mean(h, 'all');
        hellinger_unobs_Trace(is,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_Trace);
        KL_Trace(is,mc) = mean(KL, 'all');
        KL_unobs_Trace(is,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_Trace, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_Trace(is,mc) = C.ECE_mean;
        ECEtrue_unobs_Trace(is,mc) = C.ECEtrue_mean;
        CE_unobs_Trace(is,mc) = C.CE;
        LIK_unobs_Trace(is,mc) = C.LIK;
        accuracy_unobs_Trace(is,mc) = C.acc;

        % MaxNorm
        t0 = tic;
        [pred_Max,Mhat_Max,rhat_Max, theta_Max] = MaxNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Max(is,mc) = toc(t0);
        rank_Max(is,mc) = rhat_Max;   % 選ばれたランク
        shift = mean(theta_Max(2:5)) - mean(theta(2:5));
        MSE_Max(is,mc) = norm(Mhat_Max-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_Max);
        hellinger_Max(is,mc) = mean(h, 'all');
        hellinger_unobs_Max(is,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_Max);
        KL_Max(is,mc) = mean(KL, 'all');
        KL_unobs_Max(is,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_Max, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_Max(is,mc) = C.ECE_mean;
        ECEtrue_unobs_Max(is,mc) = C.ECEtrue_mean;
        CE_unobs_Max(is,mc) = C.CE;
        LIK_unobs_Max(is,mc) = C.LIK;
        accuracy_unobs_Max(is,mc) = C.acc;

        % EB1
        t0 = tic;
        [SIGMA1,pred_EB1,cnt1, theta_EB1, Mhat_EB1] = EB1_ordered_auto(Y,100,30,5);
        time_EB1(is,mc) = toc(t0);
        iter_EB1(is,mc) = cnt1;   % 検証で選んだ EM の回数 T*（0 もありうる）
        shift = mean(theta_EB1(2:5)) - mean(theta(2:5));
        MSE_EB1(is,mc) = norm(Mhat_EB1-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_EB1);
        hellinger_EB1(is,mc) = mean(h, 'all');
        hellinger_unobs_EB1(is,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_EB1);
        KL_EB1(is,mc) = mean(KL, 'all');
        KL_unobs_EB1(is,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_EB1, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_EB1(is,mc) = C.ECE_mean;
        ECEtrue_unobs_EB1(is,mc) = C.ECEtrue_mean;
        CE_unobs_EB1(is,mc) = C.CE;
        LIK_unobs_EB1(is,mc) = C.LIK;
        accuracy_unobs_EB1(is,mc) = C.acc;

        % EB2
        t0 = tic;
        [mu2,SIGMA2,pred_EB2,cnt2, theta_EB2, Mhat_EB2] = EB2_ordered_auto(Y,100,30,5);
        time_EB2(is,mc) = toc(t0);
        iter_EB2(is,mc) = cnt2;   % 検証で選んだ EM の回数 T*（0 もありうる）
        shift = mean(theta_EB2(2:5)) - mean(theta(2:5));
        MSE_EB2(is,mc) = norm(Mhat_EB2-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_EB2);
        hellinger_EB2(is,mc) = mean(h, 'all');
        hellinger_unobs_EB2(is,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_EB2);
        KL_EB2(is,mc) = mean(KL, 'all');
        KL_unobs_EB2(is,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_EB2, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_EB2(is,mc) = C.ECE_mean;
        ECEtrue_unobs_EB2(is,mc) = C.ECEtrue_mean;
        CE_unobs_EB2(is,mc) = C.CE;
        LIK_unobs_EB2(is,mc) = C.LIK;
        accuracy_unobs_EB2(is,mc) = C.acc;
    end
end

export_sim_results(ss, 's', 'varying_s_ordered', 'tableAt', 1);