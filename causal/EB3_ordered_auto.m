function [B_pred,SIGMA_pred,pred_EB,cnt_pred,theta_pred,M_pred,MU_pred,outs] = EB3_ordered_auto(Y,X,nmc,max_iter,k,opts)
%
% EB3_ordered with the number of EM iterations chosen as in
% EB2_ordered_auto: the observations are split 80/20, one EM iteration at
% a time is run on the training cells (EB3_ob_onestep), the held-out
% log-likelihood is recorded for 0, 1, 2, ... iterations, and the loop
% stops when it has not improved for opts.patience iterations. EB3_ordered
% is then refitted on all observations with the selected number T*.
%
% Input:
%   Y, X, nmc, k:  as in EB3_ordered
%   max_iter:      maximum number of EM iterations tried
%   opts:          seed [2022], rate [0.8], patience [3], verbose [true]
%
% Output: as in EB3_ordered (cnt_pred = T*), and
%   outs:  CVloglik, CVloglikPer, CVtheta, nupdate (as in EB2_ordered_auto)
%
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'seed'),     opts.seed = 2022; end
    if ~isfield(opts,'rate'),     opts.rate = 0.8; end
    if ~isfield(opts,'patience'), opts.patience = 3; end
    if ~isfield(opts,'verbose'),  opts.verbose = true; end
    [p,q] = size(Y);
    burnin = 0;

    outs = struct();
    outs.CVloglik    = nan(max_iter,1);
    outs.CVloglikPer = nan(max_iter,1);
    outs.CVtheta     = nan(max_iter,k-1);

    %% 学習用と検証用に分ける（EB2_ordered_auto と同じ）
    rng(opts.seed);
    omega     = find(~isnan(Y));
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test  = setdiff(omega, loc_train);
    ind_train = zeros(p*q,1);
    ind_train(loc_train) = 1;
    ind_test  = zeros(p*q,1);
    ind_test(loc_test) = 1;
    y_test = Y(ind_test > 0);

    [theta,MU,SIGMA] = EB3_ordered_init(Y,X,k,loc_train);
    M = MU;
    mll = -inf;
    cnt_pred = 0;
    cnt = 0;
    for cnt = 1:max_iter
        cnt_test = cnt-1;
        theta_prev = theta;
        [MU,SIGMA,theta,Mtestset,M] = EB3_ob_onestep(Y,X,ind_train,ind_test,k,M,MU,SIGMA,theta,nmc,burnin);
        outs.CVloglik(cnt)    = loglikehood(y_test, theta_prev, Mtestset);
        outs.CVloglikPer(cnt) = outs.CVloglik(cnt)/numel(y_test);
        outs.CVtheta(cnt,:)   = theta_prev(2:k)';
        if opts.verbose
            fprintf('更新 = %d : CV loglik/件 = %.4f, theta = [%s]\n', cnt_test, ...
                    outs.CVloglikPer(cnt), sprintf(' %.3f', theta_prev(2:k)));
        end
        if outs.CVloglik(cnt) > mll
            cnt_pred = cnt_test;
            mll = outs.CVloglik(cnt);
        end
        if cnt_test >= cnt_pred+opts.patience
            break;
        end
    end
    nrun = cnt;
    outs.nupdate     = (0:nrun-1)';
    outs.CVloglik    = outs.CVloglik(1:nrun);
    outs.CVloglikPer = outs.CVloglikPer(1:nrun);
    outs.CVtheta     = outs.CVtheta(1:nrun,:);

    %% 選んだ回数で、観測すべてにあてはめ直す（初期値は取り直す）
    [B_pred,SIGMA_pred,pred_EB,~,theta_pred,M_pred,MU_pred] = EB3_ordered(Y,X,nmc,cnt_pred,k);
end

function F = loglikehood(y, theta, Mset)
    u = theta(y+1) - Mset;
    l = theta(y)   - Mset;
    P = probInterval(u, l, @normcdf);
    F = sum(log(mean(P, 2)));
end
