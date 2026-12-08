function [theta0,c0,Rres] = ord_start(Y,k,ind,A,sigma,lambda)
%
% Starting values for the ordinal low-rank + fixed-effects methods
% (*_FE_ordered): ordered probit with fixed effects / covariates only
% (fe_oprobit) on the cells in ind, and the residual matrix Y - E[Y] on
% those cells (0 elsewhere), whose top singular vectors initialize the
% interactive part (as fe_start does for the binary methods).
%
% Input:
%   Y:       categories (p times q), 1..k, NaN = unobserved
%   k:       number of categories
%   ind:     indicator vector of the cells to use (column-major)
%   A:       design matrix of all cells (fe_design)
%   sigma:   noise level
%   lambda:  ridge penalty on theta
%
% Output:
%   theta0:  fixed effects / covariate coefficients
%   c0:      thresholds c_1..c_{k-1} ((k-1) times 1)
%   Rres:    residual matrix (p times q)
%
    [p,q] = size(Y);
    obs = ind(:) > 0 & ~isnan(Y(:));
    y = Y(obs);
    c0 = ord_init_thresholds(y,k,false);
    [theta0,c0] = fe_oprobit(y,A(obs,:),[],sigma,lambda,[],c0);
    M0 = reshape(A*theta0,p,q);
    E0 = ord_mean(ord_probs(M0,c0,sigma));
    Rres = zeros(p,q);
    Rres(obs) = Y(obs)-E0(obs);
end
