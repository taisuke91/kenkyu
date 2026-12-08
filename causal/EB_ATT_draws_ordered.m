function [ATT_draws,cum_draws] = EB_ATT_draws_ordered(Ycf,Yobs,treated,MU,SIGMA,theta,ndraw,burnin)
%
% Posterior draws of the ATT for the ordinal empirical Bayes estimators
% (EB1_ordered, EB2_ordered, EB3_ordered; ordinal version of EB_ATT_draws).
% Runs the same Gibbs sampler with the hyperparameters fixed at their EB
% estimates, and computes for each draw j
%   Y0^(j) = category of m^(j) + e      (posterior predictive)
%   ATT_draws(j)    = mean over treated cells of ( Y - Y0^(j) )
%   cum_draws(j,c)  = mean over treated cells of ( 1{Y >= c+1} - 1{Y0^(j) >= c+1} )
% Quantiles of ATT_draws give a credible interval for the sample ATT.
%
% Input:
%   Ycf:      data given to the EB method (treated cells = NaN), 1..k
%   Yobs:     observed categories (treated cells contain Y1)
%   treated:  logical (p times q)
%   MU:       prior mean (p times q): EB1 zeros(p,q), EB2 ones(p,1)*mu', EB3 MU
%   SIGMA:    EB estimate of SIGMA (q times q)
%   theta:    thresholds ((k+1) times 1, with -Inf and Inf at the ends)
%   ndraw, burnin:  number of draws and of burn-in iterations [50]
%
% Output:
%   ATT_draws:  draws of the ATT on the category scale (ndraw times 1)
%   cum_draws:  draws of the cumulative ATTs (ndraw times k-1)
%
    if nargin < 8
        burnin = 50;
    end
    [p,q] = size(Ycf);
    k = numel(theta)-1;
    c = theta(2:k);
    SIGMA = (SIGMA+SIGMA')/2;
    tmp = MU/SIGMA;
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    miss = isnan(Ycf);
    ytr = Yobs(treated);
    ntr = nnz(treated);
    Z = zeros(p,q);
    M = MU;
    ATT_draws = zeros(ndraw,1);
    cum_draws = zeros(ndraw,k-1);
    for it=1:burnin+ndraw
        for i=1:k
            Z(Ycf==i) = trandnorm(M(Ycf==i), 1, theta(i), theta(i+1));
        end
        Z(miss) = M(miss)+randn(nnz(miss), 1);
        M = mvnrnd((tmp+Z)*covM,covM);
        if it > burnin
            j = it-burnin;
            z0 = M(treated)+randn(ntr,1);
            y0 = 1+sum(z0 > c(:)',2);
            ATT_draws(j) = mean(ytr-y0);
            for l=1:k-1
                cum_draws(j,l) = mean((ytr >= l+1)-(y0 >= l+1));
            end
        end
    end
end
