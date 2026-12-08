function [pred,Mhat,rnk,theta_cut,theta,L] = MMGN_FE_ordered(Y,k,ind_omega,sigma,max_rank,X,opts)
%
% Ordinal version of MMGN_FE (ordered probit with a low-rank interactive
% part, two-way fixed effects and covariates):
%   Y_it = c  iff  theta_cut(c) < L_it + a_i + b_t + (covariate term) + e_it <= theta_cut(c+1),
%   e_it ~ N(0,sigma^2),  rank(L) <= r,  ridge lambda/2*||theta||^2 on the fixed effects.
% The rank is chosen as in MMGN_FE / MMGN_ordered_auto (80/20 split of the
% observations, held-out log-likelihood, rank grid 0:max_rank; rank 0 =
% DiDprobit of the ordinal version), then the model is refitted on all
% observations. See MMGN_FE_ordered_fit for the algorithm.
% The thresholds are all free (not penalized) and carry the overall level;
% fixing one of them would put the level into the penalized unit effects
% (see fe_oprobit).
%
% Input:
%   Y:          categories (p times q), 1..k, NaN = unobserved
%   k:          number of categories
%   ind_omega:  indicator vector of the observations (column-major)
%   sigma:      noise level
%   max_rank:   maximum rank of the interactive part
%   X:          covariates ([], p x d, or p x q x d; see fe_design)
%   opts:       struct with optional fields rSeq [0:max_rank],
%               maxiters [100], tol [1e-4], seed [2022], rate [0.8],
%               alpha0 [1], lambda [1], verbose [true]
%
% Output (same order as MMGN_ordered for the first four):
%   pred:       predicted probabilities (p times q times k), pred(i,t,c) = P(Y_it = c)
%   Mhat:       estimated index L + A*theta (p times q)
%   rnk:        selected rank
%   theta_cut:  thresholds ((k+1) times 1, theta_cut(1) = -Inf, theta_cut(k+1) = Inf)
%   theta:      fixed effects / covariate coefficients (see fe_design)
%   L:          interactive part (double-centered)
%
    if nargin < 6
        X = [];
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),     opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'maxiters'), opts.maxiters = 100; end
    if ~isfield(opts,'tol'),      opts.tol = 1e-4; end
    if ~isfield(opts,'seed'),     opts.seed = 2022; end
    if ~isfield(opts,'rate'),     opts.rate = 0.8; end
    if ~isfield(opts,'alpha0'),   opts.alpha0 = 1; end
    if ~isfield(opts,'lambda'),   opts.lambda = 1; end
    if ~isfield(opts,'verbose'),  opts.verbose = true; end
    [m,n] = size(Y);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
    [ind_train,ind_test] = ord_split(ind_omega,opts.rate,opts.seed);
    [theta0,c0,Rres] = ord_start(Y,k,ind_train,A,sigma,opts.lambda);
    % 初期値：学習用セルの残差 Y - E[Y] の行列の上位の特異ベクトル（MMGN_FE と同じ考え方）
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);
    te = ind_test > 0;
    nte = nnz(te & ~isnan(Y(:)));

    best = -inf;
    rnk = opts.rSeq(1);
    for j=1:numel(opts.rSeq)
        r = min(opts.rSeq(j),size(S,1));
        U0 = UU(:,1:r)*sqrt(S(1:r,1:r));
        V0 = VV(:,1:r)*sqrt(S(1:r,1:r));
        [U,V,th,cc,objr] = MMGN_FE_ordered_fit(Y,ind_train,sigma,r,U0,V0,theta0,c0,A, ...
                                               opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
        Mh = U*V'+reshape(A*th,m,n);
        ok = te & ~isnan(Y(:));
        ll = sum(ord_loglik(Y(ok),Mh(ok),cc,sigma));
        if opts.verbose
            fprintf('r = %d : 反復 %d 回, CV loglik/件 = %.4f\n', r, numel(objr), ll/max(nte,1));
        end
        if ll > best || j == 1
            best = ll;
            rnk = r;
            Ub = U;
            Vb = V;
            thb = th;
            cb = cc;
        end
    end

    % refit with the selected rank on all observed entries
    [U,V,theta,c,objf] = MMGN_FE_ordered_fit(Y,ind_omega,sigma,rnk,Ub,Vb,thb,cb,A, ...
                                             opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
    if opts.verbose
        fprintf('選んだランク rhat = %d（最後のあてはめは %d 回）, theta = [%s]\n', ...
                rnk, numel(objf), sprintf(' %.3f', c));
    end
    L = U*V';
    Mhat = L+reshape(A*theta,m,n);
    pred = ord_probs(Mhat,c,sigma);
    theta_cut = [-Inf; c(:); Inf];
end
