function [pred,Mhat,rnk,theta_cut,theta,L] = MaxNorm_FE_ordered(Y,k,ind_omega,sigma,max_rank,X,opts)
%
% Ordinal version of MaxNorm_FE: ordered probit with a max-norm
% constrained interactive part, two-way fixed effects and covariates,
%   Y_it = c  iff  theta_cut(c) < L_it + a_i + b_t + (covariate term) + e_it <= theta_cut(c+1),
%   L = U*V', ||U_i||^2 <= B, ||V_t||^2 <= B, B = alpha*sqrt(r),
%   ridge lambda/2*||theta||^2.
% Same algorithm as Max_norm_FE (projected gradient for U, V with step
% tau/sqrt(epoch), MM step for theta, tau chosen from tauSeq by the
% objective) with the ordinal gradient; the thresholds are updated by
% Newton's method every 20 epochs and at the end (all free, see
% fe_oprobit). Factors with r+1 columns, truncated to rank r afterwards.
% Rank choice and outputs as in MMGN_FE_ordered.
%
% opts fields: rSeq [0:max_rank], alpha [5], maxiters [1000], tol [1e-4],
%   seed [2022], rate [0.8], tauSeq [], lambda [1], verbose [true]
%
    if nargin < 6
        X = [];
    end
    if nargin < 7 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),     opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'alpha'),    opts.alpha = 5; end
    if ~isfield(opts,'maxiters'), opts.maxiters = 1000; end
    if ~isfield(opts,'tol'),      opts.tol = 1e-4; end
    if ~isfield(opts,'seed'),     opts.seed = 2022; end
    if ~isfield(opts,'rate'),     opts.rate = 0.8; end
    if ~isfield(opts,'tauSeq'),   opts.tauSeq = []; end
    if ~isfield(opts,'lambda'),   opts.lambda = 1; end
    if ~isfield(opts,'verbose'),  opts.verbose = true; end
    [m,n] = size(Y);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);
    [ind_train,ind_test] = ord_split(ind_omega,opts.rate,opts.seed);
    [theta0,c0,Rres] = ord_start(Y,k,ind_train,A,sigma,opts.lambda);
    % 因子は r+1 列で解くので、上位 max(rSeq)+1 個をとる
    rmax = max(1,min([max(opts.rSeq)+1,m,n]));
    [UU,S,VV] = svds(Rres,rmax);
    ok = ind_test > 0 & ~isnan(Y(:));

    best = -inf;
    rnk = opts.rSeq(1);
    for j=1:numel(opts.rSeq)
        r = min(opts.rSeq(j),size(S,1));
        if r == 0
            Lh = zeros(m,n);
            th = theta0;
            cc = c0;
        else
            rr = min(r+1,size(S,1));
            U0 = UU(:,1:rr)*sqrt(S(1:rr,1:rr));
            V0 = VV(:,1:rr)*sqrt(S(1:rr,1:rr));
            [Lh,th,cc,tau] = omax_fit(Y,ind_train,sigma,r,opts.alpha,U0,V0,theta0,c0,A,opts);
            [Lh,th] = fe_center_L(truncate_rank(Lh,r),th);
        end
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
    obs = ind_omega(:) > 0 & ~isnan(Y(:));
    if rnk == 0
        [theta,c] = fe_oprobit(Y(obs),A(obs,:),[],sigma,opts.lambda,thb,cb);
        L = zeros(m,n);
    else
        [U,S2,V] = svd(Lb,'econ');
        rr = min(rnk+1,size(S2,1));
        U0 = U(:,1:rr)*sqrt(S2(1:rr,1:rr));
        V0 = V(:,1:rr)*sqrt(S2(1:rr,1:rr));
        [L,theta,c] = omax_fit(Y,ind_omega,sigma,rnk,opts.alpha,U0,V0,thb,cb,A,opts);
        [L,theta] = fe_center_L(truncate_rank(L,rnk),theta);
    end
    if opts.verbose
        fprintf('選んだランク rhat = %d, theta = [%s]\n', rnk, sprintf(' %.3f', c));
    end
    Mhat = L+reshape(A*theta,m,n);
    pred = ord_probs(Mhat,c,sigma);
    theta_cut = [-Inf; c(:); Inf];
end

function [L,theta,c,best_tau] = omax_fit(Y,ind_omega,sigma,r,alpha,U0,V0,theta0,c0,A,opts)
    [d1,d2] = size(Y);
    obs = ind_omega(:) > 0 & ~isnan(Y(:));
    y = Y(obs);
    s = nnz(obs);
    B = alpha*sqrt(r)+eps;
    tauSeq = opts.tauSeq;
    if isempty(tauSeq)
        tauSeq = linspace(0.05, min(5, max(d1,d2)), 20);
    end
    lambda = opts.lambda;
    Aobs = A(obs,:);
    Lip = 1/sigma^2;
    solve = fe_lsq_solver(Aobs,max(lambda/Lip,1e-8));
    Fobj = @(mo,t,cc) -sum(ord_loglik(y,mo,cc,sigma))+lambda/2*(t'*t);

    L = U0*V0';
    theta = theta0(:);
    c = c0(:);
    best_obj = inf;
    best_tau = NaN;
    for count=1:numel(tauSeq)
        tau = tauSeq(count);
        U_last = U0;
        V_last = V0;
        th = theta0(:);
        cc = c0(:);
        M_est = U_last*V_last'+reshape(A*th,d1,d2);
        obj_last = Fobj(M_est(obs),th,cc);
        for epoch=1:opts.maxiters
            [~,dm] = ord_loglik(y,M_est(obs),cc,sigma);
            G = zeros(d1,d2);
            G(obs) = -dm/s;
            U1 = U_last-tau*G*V_last/sqrt(epoch);
            V1 = V_last-tau*G'*U_last/sqrt(epoch);
            U = proj(U1,B);
            V = proj(V1,B);
            th_new = th-(1/Lip)*solve(Aobs'*(s*G(obs))+lambda*th);
            M_new = U*V'+reshape(A*th_new,d1,d2);
            if any(~isfinite(M_new(:)))
                break;
            end
            if mod(epoch,20) == 0
                cc = ord_thresholds(y,M_new(obs),cc,sigma,false);
            end
            obj_new = Fobj(M_new(obs),th_new,cc);
            if ~isfinite(obj_new)
                break;
            end
            check = abs((obj_last-obj_new)/(abs(obj_last)+eps));
            M_est = M_new;
            U_last = U;
            V_last = V;
            th = th_new;
            obj_last = obj_new;
            if epoch > 10 && check < opts.tol
                break;
            end
        end
        cc = ord_thresholds(y,M_est(obs),cc,sigma,false);
        final_obj = Fobj(M_est(obs),th,cc);
        if isfinite(final_obj) && final_obj < best_obj
            best_obj = final_obj;
            best_tau = tau;
            L = U_last*V_last';
            theta = th;
            c = cc;
        end
    end
end

function L = truncate_rank(L,r)
    [U,S,V] = svd(L,'econ');
    L = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
end
