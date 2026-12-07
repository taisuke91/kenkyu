function [pred,fit] = DiD_impute(Y,X)
%
% Difference-in-differences by imputation (linear probability model).
% Fits on the observed (control) cells by least squares
%   Y_it = a_i + b_t + (covariate term) + e_it     (see fe_design)
% and imputes Y(0) on all cells. This is matrix completion with the
% rank-2 additive structure a_i + b_t (parallel trends; with X:
% conditional parallel trends).
%
% Input:
%   Y:      binary (0-1) data matrix (p times q), NaN = not used
%           (treated cells and unobserved entries)
%   X:      covariates ([], p x d, or p x q x d)
%
% Output:
%   pred:   imputed probabilities clipped to [0,1] (p times q)
%   fit:    imputed values without clipping (p times q)
%
    [p,q] = size(Y);
    obs = ~isnan(Y);
    [ii,tt] = find(obs); %iiはobsの各成分の行番号を入れたvector, ttはobsの各成分の列番号を入れたvector
    y = Y(obs);
    A = fe_design(ii,tt,p,q,X);
    solve = fe_lsq_solver(A,1e-10);
    theta = solve(A'*y);
    [ia,ta] = ndgrid(1:p,1:q);
    fit = reshape(fe_design(ia(:),ta(:),p,q,X)*theta,p,q);
    pred = min(max(fit,0),1);
end
