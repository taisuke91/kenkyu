function [ATT_draws,ATTp_draws,pred0] = EB_ATT_draws(Ycf,Yobs,treated,MU,SIGMA,ndraw,burnin)
%
% Posterior draws of the ATT for empirical Bayes estimators (EB1/EB2/EB3).
% Runs the same Gibbs sampler as EB1/EB2/EB3 with the hyperparameters
% fixed at their EB estimates, and computes for each draw k
%   ATT_draws(k)  = mean over treated cells of ( Y_it - Y0_it^(k) ),
%                   Y0_it^(k) = 1{ m_it^(k) + e_it > 0 }  (posterior predictive)
%   ATTp_draws(k) = mean over treated cells of ( Y_it - Phi(m_it^(k)) )
% Quantiles of ATT_draws give a credible interval for the sample ATT.
%
% Input:
%   Ycf:      data matrix given to the EB method (treated cells = NaN)
%   Yobs:     observed outcomes (treated cells contain Y1)
%   treated:  logical (p times q), cells used for the ATT
%   MU:       prior mean matrix (p times q):
%               EB1: zeros(p,q), EB2: ones(p,1)*mu', EB3: [ones(p,1) X]*B
%   SIGMA:    EB estimate of SIGMA (q times q)
%   ndraw:    number of posterior draws
%   burnin:   number of burn-in iterations
%
% Output:
%   ATT_draws:  posterior draws of the sample ATT (ndraw times 1)
%   ATTp_draws: posterior draws of mean(Y - Phi(m)) (ndraw times 1)
%   pred0:      posterior mean of Phi(m) (p times q)
%
    if nargin < 7
        burnin = 50;
    end
    p = size(Ycf,1);
    q = size(Ycf,2);
    SIGMA = (SIGMA+SIGMA')/2;
    tmp = MU/SIGMA;
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    ytr = Yobs(treated);
    ntr = nnz(treated);
    % 連鎖は事前平均 MU から始める（EB2.m の M = ones(p,1)*mu' と同じ。EB1 では MU = 0）
    Z = zeros(p,q);
    M = MU;
    ATT_draws = zeros(ndraw,1);
    ATTp_draws = zeros(ndraw,1);
    pred0 = zeros(p,q);
    for it=1:burnin+ndraw
        Z(Ycf==1) = trandnorm(M(Ycf==1), 1, 0, inf);
        Z(Ycf==0) = trandnorm(M(Ycf==0), 1, -inf, 0);
        Z(isnan(Ycf)) = M(isnan(Ycf))+randn(nnz(isnan(Ycf)), 1);
        M = mvnrnd((tmp+Z)*covM,covM);
        if it > burnin
            k = it-burnin;
            mtr = M(treated);
            Y0draw = double(mtr+randn(ntr,1)>0);
            ATT_draws(k) = mean(ytr-Y0draw);
            ATTp_draws(k) = mean(ytr-normcdf(mtr));
            pred0 = pred0+normcdf(M)/ndraw;
        end
    end
end
