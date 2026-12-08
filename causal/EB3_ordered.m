function [B,SIGMA,pred_EB,cnt,theta,M_pred,MU] = EB3_ordered(Y,X,nmc,max_iter,k)
%
% Empirical Bayes ordinal matrix completion with covariates: EB2_ordered
% with the prior mean of the i-th row depending on the covariates as in
% EB3 (see EB3_mean_step):
%   m_i ~ N_q(MU_i, SIGMA),  Z_it = m_it + e_it,  e_it ~ N(0,1),
%   Y_it = c  iff  theta(c) < Z_it <= theta(c+1).
% Everything else (initial values, Gibbs sampler, Newton step for the
% thresholds with theta(2), theta(3) fixed, final prediction) is the same
% as in EB2_ordered, so that X = [] gives EB2_ordered.
%
% Input:
%   Y:          ordered (1-k) data matrix (p times q), unobserved = NaN
%   X:          covariates ([], p x d, or p x q x d)
%   nmc:        Monte Carlo sample size
%   max_iter:   number of EM iterations (0 is allowed: initial values)
%   k:          number of categories
%
% Output:
%   B:        coefficients of the prior mean (see EB3_mean_step)
%   SIGMA:    estimate of SIGMA (q times q)
%   pred_EB:  predictive probabilities (p times q times k)
%   cnt:      number of EM iterations
%   theta:    thresholds ((k+1) times 1, theta(1) = -Inf, theta(k+1) = Inf)
%   M_pred:   posterior mean of M (p times q)
%   MU:       prior mean of the rows (p times q), used by EB_ATT_draws_ordered
%
    burnin = 0;
    burnin_pred = 20;
    [p,q] = size(Y);
    omega = ~isnan(Y);
    y_omega = Y(omega);
    [theta,MU,SIGMA,B] = EB3_ordered_init(Y,X,k);

    Z = zeros(p,q);
    M = MU;
    % θ の更新には約20本のサンプルだけ使う（EB2_ordered と同じ）
    thin = max(1, floor(nmc/20));
    n_theta = floor(nmc/thin);
    cnt = 0;
    for cnt=1:max_iter
        tmp = MU/SIGMA;
        covM = (SIGMA+eye(q))\SIGMA;
        covM = (covM+covM')/2;
        momM = zeros(p,q);
        mom2 = zeros(q,q);
        Mset = zeros(nnz(omega),n_theta);
        for mc=1:burnin+nmc
            for i=1:k
                Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));
            end
            Z(~omega) = M(~omega)+randn(nnz(~omega), 1);
            M = mvnrnd((tmp+Z)*covM,covM);
            if mc > burnin
                momM = momM+M/nmc;
                mom2 = mom2+M'*M/p/nmc;
                isamp = mc-burnin;
                if mod(isamp, thin) == 0
                    Mset(:, isamp/thin) = M(omega);
                end
            end
        end
        SIGMA_prev = SIGMA;
        [B,MU] = EB3_mean_step(X,momM,SIGMA_prev);
        SIGMA = mom2-(MU'*momM+momM'*MU-MU'*MU)/p;
        SIGMA = (SIGMA+SIGMA')/2;
        theta = newton_theta(y_omega, Mset, theta, k, @normcdf, @normpdf, 1, 1, 2:min(3,k));
        fprintf('iteration = %d: theta = [%s]\n', cnt, sprintf(' %.3f', theta(2:k)));
    end

    %% 最終的な MU, SIGMA, theta で予測確率と M の事後平均を計算する（EB2_ordered と同じ）
    tmp = MU/SIGMA;
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    pred_EB = zeros(p,q,k);
    M_pred = zeros(p,q);
    for mc = 1:burnin_pred+nmc
        for i = 1:k
            Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));
        end
        Z(~omega) = M(~omega)+randn(nnz(~omega), 1);
        M = mvnrnd((tmp+Z)*covM,covM);
        if mc > burnin_pred
            M_pred = M_pred + M/nmc;
            for i = 1:k
                pred_EB(:,:,i) = pred_EB(:,:,i) + probInterval(theta(i+1) - M, theta(i) - M, @normcdf)/nmc;
            end
        end
    end
end
