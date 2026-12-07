function [theta0,Rres] = fe_start(Y,ind,A,sigma,lambda)
%
% Starting values for the methods with fixed effects (MMGN_FE,
% TraceNorm_FE, MaxNorm_FE): the probit fixed effects / covariate fit
% without the low-rank part, and the residual matrix used to initialize
% the low-rank part by its SVD.
% The residual is the latent score E[Z - eta | Y] with eta = A*theta0
% (Z = eta + e, e ~ N(0,sigma^2)), as the latent scores s_c = E[Z | Y = c]
% used for the initial values in MMGN_ordered_auto:
%   y = +1:  sigma*phi(eta/sigma)/Phi(eta/sigma),
%   y = -1: -sigma*phi(eta/sigma)/(1-Phi(eta/sigma)).
%
% Input:
%   Y:      binary matrix coded as +1/-1, unobserved entries = 0 (p times q)
%   ind:    indicator vector of the cells used (column-major)
%   A:      design matrix of all cells (fe_design)
%   sigma:  noise level
%   lambda: ridge penalty on theta (fe_probit) [1e-2]
%
% Output:
%   theta0: probit fit of the fixed effects / covariate part
%   Rres:   latent residual E[Z - A*theta0 | Y] on the cells used, 0 elsewhere
%
    if nargin < 5
        lambda = [];
    end
    [p,q] = size(Y);
    obs = ind > 0;
    y01 = (1+Y(obs))/2;
    theta0 = fe_probit(y01,A(obs,:),[],sigma,lambda);
    % 潜在スコア：y*sigma*phi(t)/Phi(y*t)（t = eta/sigma）。
    % phi/Phi は erfcx で計算する（fe_probit と同じ。分布のすそで 0/0 にならない）
    t = (A(obs,:)*theta0)/sigma;
    yo = Y(obs);
    Rres = zeros(p,q);
    Rres(obs) = yo*sigma.*sqrt(2/pi)./erfcx(-yo.*t/sqrt(2));
end
