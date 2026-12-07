function [pred,fit] = DiD_probit(Y,X,sigma,lambda)
%
% Nonlinear (probit) difference-in-differences by imputation.
% Fits on the observed (control) cells
%   Pr(Y_it = 1) = Phi( (a_i + b_t + covariate term) / sigma )
% by penalized maximum likelihood (fe_probit) and imputes Pr(Y0 = 1) on
% all cells. This is 1-bit matrix completion restricted to the rank-2
% additive structure (parallel trends on the latent scale). It equals the
% rank-0 case of MMGN_FE / TraceNorm_FE / MaxNorm_FE.
%
% Input:
%   Y:       binary (0-1) data matrix (p times q), NaN = not used
%   X:       covariates ([], p x d, or p x q x d)
%   sigma:   noise level of the probit model [1]
%   lambda:  ridge penalty [1e-2]
%
% Output:
%   pred:    imputed Pr(Y0=1) (p times q)
%   fit:     imputed latent index (p times q)
%
    if nargin < 3 || isempty(sigma)
        sigma = 1;
    end
    if nargin < 4 || isempty(lambda)
        lambda = 1e-2;
    end
    [p,q] = size(Y);
    obs = ~isnan(Y);
    [ii,tt] = find(obs);
    A = fe_design(ii,tt,p,q,X);
    theta = fe_probit(Y(obs),A,[],sigma,lambda);
    [ia,ta] = ndgrid(1:p,1:q);
    fit = reshape(fe_design(ia(:),ta(:),p,q,X)*theta,p,q);
    pred = normcdf(fit,0,sigma);
end
