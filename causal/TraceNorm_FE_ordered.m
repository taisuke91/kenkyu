function [pred,Mhat,rnk,theta_cut,theta,L] = TraceNorm_FE_ordered(Y,k,ind_omega,sigma,max_rank,X,opts)
%
% Ordinal version of TraceNorm_FE: ordered probit with a nuclear-norm
% constrained interactive part, two-way fixed effects and covariates,
%   Y_it = c  iff  theta_cut(c) < L_it + a_i + b_t + (covariate term) + e_it <= theta_cut(c+1),
%   ||L||_* <= alpha*sqrt(p*q*r),  ridge lambda/2*||theta||^2.
% Block coordinate descent: L by the spectral projected gradient solver of
% TraceNorm_auto (spgSolver, projNucnorm) with the ordinal objective and
% the offset A*theta; (theta, thresholds) by ordered probit with the offset
% L (fe_oprobit). L is double-centered and truncated to rank r as in
% TraceNorm_FE; the rank grid starts at 0 (= DiDprobit of the ordinal
% version). Rank choice and outputs as in MMGN_FE_ordered.
%
% opts fields: rSeq [0:max_rank], alpha [5], rate [0.8], seed [2022],
%   outer [5] (number of block coordinate descent sweeps), tol [1e-4],
%   lambda [1], spg (options of spgSolver; as in TraceNorm_ordered),
%   verbose [true]
%
    if nargin < 6
        X = [];
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),    opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'alpha'),   opts.alpha = 5; end
    if ~isfield(opts,'rate'),    opts.rate = 0.8; end
    if ~isfield(opts,'seed'),    opts.seed = 2022; end
    if ~isfield(opts,'outer'),   opts.outer = 5; end
    if ~isfield(opts,'tol'),     opts.tol = 1e-4; end
    if ~isfield(opts,'lambda'),  opts.lambda = 1; end
    if ~isfield(opts,'verbose'), opts.verbose = true; end
    if ~isfield(opts,'spg')
        % TraceNorm_ordered.m と同じ設定
        opts.spg = struct('iterations',1e4,'stepMax',1e9,'stepMin',1e-4, ...
                          'optTol',1e-3,'fTol',1e-6,'verbosity',0);
    end
    [m,n] = size(Y);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
    [ind_train,ind_test] = ord_split(ind_omega,opts.rate,opts.seed);
    [theta0,c0,Rres] = ord_start(Y,k,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);
    ok = ind_test > 0 & ~isnan(Y(:));

    best = -inf;
    rnk = opts.rSeq(1);
    for j=1:numel(opts.rSeq)
        r = min(opts.rSeq(j),size(S,1));
        L0 = UU(:,1:r)*S(1:r,1:r)*VV(:,1:r)';
        [Lh,th,cc] = otrace_fit(Y,find(ind_train),A,sigma, ...
                                opts.alpha*sqrt(m*n*r),L0,theta0,c0,opts);
        Lh = truncate_rank(Lh,r);
        Mh = Lh+reshape(A*th,m,n);
        ll = sum(ord_loglik(Y(ok),Mh(ok),cc,sigma));
        if opts.verbose
            fprintf('r=%d  CV loglik/件 = %.4f\n', r, ll/max(nnz(ok),1));
        end
        if ll > best || j == 1
            best = ll;
            rnk = r;
            Lb = Lh;
            thb = th;
            cb = cc;
        end
    end

    % refit with the selected rank on all observed entries
    [L,theta,c] = otrace_fit(Y,find(ind_omega),A,sigma, ...
                             opts.alpha*sqrt(m*n*rnk),Lb,thb,cb,opts);
    L = truncate_rank(L,rnk);
    if opts.verbose
        fprintf('選んだランク rhat = %d, theta = [%s]\n', rnk, sprintf(' %.3f', c));
    end
    Mhat = L+reshape(A*theta,m,n);
    pred = ord_probs(Mhat,c,sigma);
    theta_cut = [-Inf; c(:); Inf];
end

function [L,theta,c] = otrace_fit(Y,idx,A,sigma,radius,L,theta,c,opts)
    [m,n] = size(L);
    idx = idx(~isnan(Y(idx)));
    y = Y(idx);
    Aobs = A(idx,:);
    obj_last = inf;
    for o=1:opts.outer
        if radius > 0
            off = A*theta;
            funObj  = @(x) ord_objective(x+off,y,idx,c,sigma);
            funProj = @(x,projTol,projData) projNucnorm(x,m,n,radius,projTol,projData);
            [Lv,~] = spgSolver(funObj,funProj,L(:),opts.spg);
            L = reshape(Lv,m,n);
            [L,theta] = fe_center_L(L,theta);
        else
            L = zeros(m,n);
        end
        [theta,c] = fe_oprobit(y,Aobs,L(idx),sigma,opts.lambda,theta,c);
        obj = -sum(ord_loglik(y,L(idx)+Aobs*theta,c,sigma));
        if radius == 0 || abs(obj_last-obj) < opts.tol*abs(obj)
            break;
        end
        obj_last = obj;
    end
end

function [F,G] = ord_objective(x,y,idx,c,sigma)
% negative ordinal log-likelihood of the vectorized index and its gradient
    [ll,dm] = ord_loglik(y,x(idx),c,sigma);
    F = -sum(ll);
    G = zeros(size(x));
    G(idx) = -dm;
end

function L = truncate_rank(L,r)
    if r == 0
        L = zeros(size(L));
        return;
    end
    [U,S,V] = svd(L,'econ');
    L = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
end
