function solve = fe_lsq_solver(Aobs,ridge)
%
% Least squares solver for the fixed effects / covariate part:
%   solve(b) = (Aobs'*Aobs + ridge*I) \ b
% The sparse Cholesky factor is computed once and reused, so that the
% least squares fit of the fixed effects can be repeated cheaply inside
% iterative algorithms (MMGN_FE, MaxNorm_FE, DiD_impute).
%
% Input:
%   Aobs:   design matrix restricted to the observed cells (sparse)
%   ridge:  small ridge for identification (default 1e-8)
%
% Output:
%   solve:  function handle, solve(b) for a vector (or matrix) b
%
    if nargin < 2
        ridge = 1e-8;
    end
    P = size(Aobs,2);
    H = Aobs'*Aobs+ridge*speye(P);
    H = (H+H')/2;
    [R,flag,S] = chol(H);
    if flag ~= 0
        H = H+1e-6*speye(P);
        [R,~,S] = chol(H);
    end
    solve = @(b) S*(R\(R'\(S'*b)));
end
