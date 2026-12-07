function [pred,Mhat,rnk,theta,L] = MMGN_FE(Y,ind_omega,sigma,max_rank,X,opts)
%
% MMGN with fixed effects and covariates, with a data-driven choice of the
% rank as in MMGN_probit_auto (hold out 20% of the observed entries, choose
% the rank with the largest held-out log-likelihood, refit on all entries).
% Model (probit):
%   Pr(Y_it = 1) = Phi( (L_it + a_i + b_t + covariate term) / sigma ),
%   rank(L) <= r, with the ridge penalty lambda/2*||theta||^2 on a_i, b_t and
%   the covariate coefficients (lambda = 0: no penalty).
% The rank grid starts at 0 (= probit two-way fixed effects, DiD_probit).
%
% Input:
%   Y:          binary (0-1) data matrix (p times q), unobserved = NaN
%   ind_omega:  indicator vector of the observations (column-major)
%   sigma:      noise level
%   max_rank:   maximum rank of the interactive part
%   X:          covariates ([], p x d, or p x q x d; see fe_design)
%   opts:       struct with optional fields rSeq [0:max_rank],
%               maxiters [100], tol [1e-4], seed [2022], rate [0.8], alpha0 [1],
%               lambda [1] (ridge penalty on theta; shrinks the unit effects),
%               verbose [true] (print the progress as in MMGN_ordered_auto)
%
% Output:
%   pred:   predicted Pr(Y=1) (p times q)
%   Mhat:   estimated index L + A*theta (p times q)
%   rnk:    selected rank of the interactive part
%   theta:  fixed effects / covariate coefficients (see fe_design)
%   L:      estimated interactive part (p times q)
%
    if nargin < 5
        X = [];
    end
    if nargin < 6 || isempty(opts)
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
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    f = @(x) normcdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);

    % training / test split (as in MMGN_probit_auto)
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n,1);
    ind_test(loc_test) = 1;
    d_test = (1+Ypm(ind_test>0))/2;

    % initialization（MMGN_ordered_auto と同じ考え方：学習用セルの潜在スコアを
    % 入れた行列の、上位 rmax 個の特異ベクトル。潜在スコアは fe_start を参照）
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）

    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        U0 = UU(:,1:r)*sqrt(S(1:r,1:r));
        V0 = VV(:,1:r)*sqrt(S(1:r,1:r));
        [U,V,th,objr] = MMGN_FE_probit(Ypm,ind_train,sigma,r,U0,V0,theta0,A, ...
                                       opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
        Mh = U*V'+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if opts.verbose
            fprintf('r = %d : 反復 %d 回, CV loglik/件 = %.4f\n', r, numel(objr), ll/numel(d_test));
        end
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Ub = U;
            Vb = V;
            thb = th;
        end
    end

    % refit with the selected rank on all observed entries
    [U,V,theta,objf] = MMGN_FE_probit(Ypm,ind_omega,sigma,rnk,Ub,Vb,thb,A, ...
                                      opts.maxiters,opts.tol,opts.alpha0,opts.lambda);
    if opts.verbose
        fprintf('選んだランク rhat = %d（最後のあてはめは %d 回）\n', rnk, numel(objf));
    end
    L = U*V';
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
end
