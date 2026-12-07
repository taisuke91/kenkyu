addpath(genpath('./comparison_methods'));

nmc = 100;
p = 1000;
q = 100;
r = 5;
max_rank = 10;
rhos = 0.1:0.2:0.9; %0.1から0.9まで
sigma = 1;
s = 1;

MSE_MMGN = zeros(length(rhos),nmc); %length(rhos) = 5
MSE_Max = zeros(length(rhos),nmc);
MSE_Trace = zeros(length(rhos),nmc);
MSE_EB1 = zeros(length(rhos),nmc);
MSE_EB2 = zeros(length(rhos),nmc);
hellinger_MMGN = zeros(length(rhos),nmc);
hellinger_Trace = zeros(length(rhos),nmc);
hellinger_Max = zeros(length(rhos),nmc);
hellinger_EB1 = zeros(length(rhos),nmc);
hellinger_EB2 = zeros(length(rhos),nmc);
hellinger_unobs_MMGN = zeros(length(rhos),nmc);
hellinger_unobs_Trace = zeros(length(rhos),nmc);
hellinger_unobs_Max = zeros(length(rhos),nmc);
hellinger_unobs_LMF = zeros(length(rhos),nmc);
hellinger_unobs_EB1 = zeros(length(rhos),nmc);
hellinger_unobs_EB2 = zeros(length(rhos),nmc);
KL_MMGN = zeros(length(rhos),nmc);
KL_Trace = zeros(length(rhos),nmc);
KL_Max = zeros(length(rhos),nmc);
KL_EB1 = zeros(length(rhos),nmc);
KL_EB2 = zeros(length(rhos),nmc);
KL_unobs_MMGN = zeros(length(rhos),nmc);
KL_unobs_Trace = zeros(length(rhos),nmc);
KL_unobs_Max = zeros(length(rhos),nmc);
KL_unobs_EB1 = zeros(length(rhos),nmc);
KL_unobs_EB2 = zeros(length(rhos),nmc);
time_MMGN = zeros(length(rhos),nmc);
time_Trace = zeros(length(rhos),nmc);
time_Max = zeros(length(rhos),nmc);
time_EB1 = zeros(length(rhos),nmc);
time_EB2 = zeros(length(rhos),nmc);
% ECE・交差エントロピー（未観測セル）。名前を「指標_手法」にしておくと export_sim_results が読む
ECE_unobs_MMGN = zeros(length(rhos),nmc);
ECE_unobs_Trace = zeros(length(rhos),nmc);
ECE_unobs_Max = zeros(length(rhos),nmc);
ECE_unobs_EB1 = zeros(length(rhos),nmc);
ECE_unobs_EB2 = zeros(length(rhos),nmc);
ECE_unobs_TrueProb = zeros(length(rhos),nmc);
ECEtrue_unobs_MMGN = zeros(length(rhos),nmc);
ECEtrue_unobs_Trace = zeros(length(rhos),nmc);
ECEtrue_unobs_Max = zeros(length(rhos),nmc);
ECEtrue_unobs_EB1 = zeros(length(rhos),nmc);
ECEtrue_unobs_EB2 = zeros(length(rhos),nmc);
CE_unobs_MMGN = zeros(length(rhos),nmc);
CE_unobs_Trace = zeros(length(rhos),nmc);
CE_unobs_Max = zeros(length(rhos),nmc);
CE_unobs_EB1 = zeros(length(rhos),nmc);
CE_unobs_EB2 = zeros(length(rhos),nmc);
CE_unobs_TrueProb = zeros(length(rhos),nmc);
% LIK：正解のカテゴリの予測確率の平均（未観測セル。大きいほど良い）
LIK_unobs_MMGN = zeros(length(rhos),nmc);
LIK_unobs_Trace = zeros(length(rhos),nmc);
LIK_unobs_Max = zeros(length(rhos),nmc);
LIK_unobs_EB1 = zeros(length(rhos),nmc);
LIK_unobs_EB2 = zeros(length(rhos),nmc);
LIK_unobs_TrueProb = zeros(length(rhos),nmc);
% Accuracy：予測確率が最大のカテゴリが正解と一致した割合（未観測セル。大きいほど良い）
accuracy_unobs_Max = zeros(length(rhos),nmc);
accuracy_unobs_Trace = zeros(length(rhos),nmc);
accuracy_unobs_MMGN = zeros(length(rhos),nmc);
accuracy_unobs_EB1 = zeros(length(rhos),nmc);
accuracy_unobs_EB2 = zeros(length(rhos),nmc);
accuracy_unobs_TrueProb = zeros(length(rhos),nmc);
% 選ばれたランク（MMGN・TraceNorm・MaxNorm）と、検証で選んだ EM の回数 T*（EB1・EB2）
% EM の回数は 0 になることがあるので、zeros ではなく nan で用意する
% （export_sim_results は「0 = まだ回していない」とみなして捨てるため）
rank_MMGN  = nan(length(rhos),nmc);
rank_Trace = nan(length(rhos),nmc);
rank_Max   = nan(length(rhos),nmc);
iter_EB1   = nan(length(rhos),nmc);
iter_EB2   = nan(length(rhos),nmc);
nbin = 10;   % ECE のビンの数（MovieLens と同じ）

theta = [-Inf; sqrt(sigma^2 + s^2*r/9) * norminv((1:5-1)'/5); Inf];
for ir=1:length(rhos)
    rho = rhos(ir);
    parfor mc=1:nmc
        fprintf('rho = %.1f, mc = %d\n', rho, mc);
        rng(mc);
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
        ECE_unobs_TrueProb(ir,mc) = C.ECE_mean;   % ラベルのばらつきだけで生じる ECE の下限
        CE_unobs_TrueProb(ir,mc) = C.CE;          % 交差エントロピーの下限
        LIK_unobs_TrueProb(ir,mc) = C.LIK;         % 真の確率で予測したときの LIK（参考。LIK の上限ではない）
        accuracy_unobs_TrueProb(ir,mc) = C.acc;    % 真の確率の最頻値で予測したときの Accuracy（ベイズ最適なので、期待値では上限）

        % MMGN
        t0 = tic;
        [pred_MMGN,Mhat_MMGN,rhat_MMGN, theta_MMGN] = MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
        time_MMGN(ir,mc) = toc(t0);
        rank_MMGN(ir,mc) = rhat_MMGN;   % 選ばれたランク
        shift = mean(theta_MMGN(2:5)) - mean(theta(2:5));
        MSE_MMGN(ir,mc) = norm(Mhat_MMGN-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_MMGN);
        hellinger_MMGN(ir,mc) = mean(h, 'all');
        hellinger_unobs_MMGN(ir,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_MMGN);
        KL_MMGN(ir,mc) = mean(KL, 'all');
        KL_unobs_MMGN(ir,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_MMGN, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_MMGN(ir,mc) = C.ECE_mean;
        ECEtrue_unobs_MMGN(ir,mc) = C.ECEtrue_mean;
        CE_unobs_MMGN(ir,mc) = C.CE;
        LIK_unobs_MMGN(ir,mc) = C.LIK;
        accuracy_unobs_MMGN(ir,mc) = C.acc;

        % TraceNorm
        t0 = tic;
        [pred_Trace,Mhat_Trace,rhat_Trace, theta_Trace] = TraceNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Trace(ir,mc) = toc(t0);
        rank_Trace(ir,mc) = rhat_Trace;   % 選ばれたランク
        shift = mean(theta_Trace(2:5)) - mean(theta(2:5));
        MSE_Trace(ir,mc) = norm(Mhat_Trace-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_Trace);
        hellinger_Trace(ir,mc) = mean(h, 'all');
        hellinger_unobs_Trace(ir,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_Trace);
        KL_Trace(ir,mc) = mean(KL, 'all');
        KL_unobs_Trace(ir,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_Trace, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_Trace(ir,mc) = C.ECE_mean;
        ECEtrue_unobs_Trace(ir,mc) = C.ECEtrue_mean;
        CE_unobs_Trace(ir,mc) = C.CE;
        LIK_unobs_Trace(ir,mc) = C.LIK;
        accuracy_unobs_Trace(ir,mc) = C.acc;

        % MaxNorm
        t0 = tic;
        [pred_Max,Mhat_Max,rhat_Max, theta_Max] = MaxNorm_ordered(Y,5,ind_omega,sigma,max_rank);
        time_Max(ir,mc) = toc(t0);
        rank_Max(ir,mc) = rhat_Max;   % 選ばれたランク
        shift = mean(theta_Max(2:5)) - mean(theta(2:5));
        MSE_Max(ir,mc) = norm(Mhat_Max-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_Max);
        hellinger_Max(ir,mc) = mean(h, 'all');
        hellinger_unobs_Max(ir,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_Max);
        KL_Max(ir,mc) = mean(KL, 'all');
        KL_unobs_Max(ir,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_Max, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_Max(ir,mc) = C.ECE_mean;
        ECEtrue_unobs_Max(ir,mc) = C.ECEtrue_mean;
        CE_unobs_Max(ir,mc) = C.CE;
        LIK_unobs_Max(ir,mc) = C.LIK;
        accuracy_unobs_Max(ir,mc) = C.acc;

        % EB1
        t0 = tic;
        [SIGMA1,pred_EB1,cnt1, theta_EB1, Mhat_EB1] = EB1_ordered_auto(Y,100,30,5);
        time_EB1(ir,mc) = toc(t0);
        iter_EB1(ir,mc) = cnt1;   % 検証で選んだ EM の回数 T*（0 もありうる）
        shift = mean(theta_EB1(2:5)) - mean(theta(2:5));
        MSE_EB1(ir,mc) = norm(Mhat_EB1-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_EB1);
        hellinger_EB1(ir,mc) = mean(h, 'all');
        hellinger_unobs_EB1(ir,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_EB1);
        KL_EB1(ir,mc) = mean(KL, 'all');
        KL_unobs_EB1(ir,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_EB1, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_EB1(ir,mc) = C.ECE_mean;
        ECEtrue_unobs_EB1(ir,mc) = C.ECEtrue_mean;
        CE_unobs_EB1(ir,mc) = C.CE;
        LIK_unobs_EB1(ir,mc) = C.LIK;
        accuracy_unobs_EB1(ir,mc) = C.acc;

        % EB2
        t0 = tic;
        [mu2,SIGMA2,pred_EB2,cnt2, theta_EB2, Mhat_EB2] = EB2_ordered_auto(Y,100,30,5);
        time_EB2(ir,mc) = toc(t0);
        iter_EB2(ir,mc) = cnt2;   % 検証で選んだ EM の回数 T*（0 もありうる）
        shift = mean(theta_EB2(2:5)) - mean(theta(2:5));
        MSE_EB2(ir,mc) = norm(Mhat_EB2-shift-M,'fro')^2/norm(M,'fro')^2;
        h = hellinger_bernoulli_ordered(Ptrue, pred_EB2);
        hellinger_EB2(ir,mc) = mean(h, 'all');
        hellinger_unobs_EB2(ir,mc) = mean(h(~obs), 'all');
        KL = KL_ordered(Ptrue, pred_EB2);
        KL_EB2(ir,mc) = mean(KL, 'all');
        KL_unobs_EB2(ir,mc) = mean(KL(~obs), 'all');
        C = calib_ordered(pred_EB2, Y0, ~obs, nbin, Ptrue);
        ECE_unobs_EB2(ir,mc) = C.ECE_mean;
        ECEtrue_unobs_EB2(ir,mc) = C.ECEtrue_mean;
        CE_unobs_EB2(ir,mc) = C.CE;
        LIK_unobs_EB2(ir,mc) = C.LIK;
        accuracy_unobs_EB2(ir,mc) = C.acc;
    end
end

export_sim_results(rhos, 'rho', 'varying_rho_ordered', 'tableAt', 0.5);