function [pred,Mhat,rnk,theta,L] = TraceNorm_FE(Y,ind_omega,sigma,max_rank,X,opts)
%
% TraceNorm (Davenport et al., 2014) with fixed effects and covariates,
% with the data-driven choice of the rank as in TraceNorm_auto.
% Model (probit):
%   Pr(Y_it = 1) = Phi( (L_it + a_i + b_t + covariate term) / sigma ),
%   ||L||_* <= alpha*sqrt(p*q*r),  ridge penalty lambda/2*||theta||^2 on
%   a_i, b_t and the covariate coefficients.
% The problem is convex in (L, theta). It is solved by block coordinate
% descent: L is updated by the spectral projected gradient solver of
% TraceNorm_auto (spgSolver, projNucnorm) with the offset A*theta in the
% objective, and theta by probit regression with the offset L (fe_probit).
% L is double-centered after each update (fe_center_L). As in TraceNorm_auto
% the final L is truncated to rank r. The rank grid starts at 0 (= DiD_probit).
%
% Input:
%   Y:          binary (0-1) data matrix (p times q), unobserved = NaN
%   ind_omega:  indicator vector of the observations (column-major)
%   sigma:      noise level
%   max_rank:   maximum rank of the interactive part
%   X:          covariates ([], p x d, or p x q x d; see fe_design)
%   opts:       struct with optional fields rSeq [0:max_rank], alpha [5],
%               rate [0.8], seed [2022], outer [5] (block coordinate
%               iterations), tol [1e-4], spg (options of spgSolver;
%               default as in TraceNorm.m, including fTol = 1e-6),
%               lambda [1] (ridge penalty on theta in fe_probit; shrinks the
%               unit effects, whose number of observations is only about q),
%               verbose [true] (print the progress as in TraceNorm_ordered_auto)
%
% Output:
%   pred, Mhat, rnk, theta, L:  as in MMGN_FE
%
    if nargin < 5
        X = [];
    end
    if nargin < 6 || isempty(opts)
        opts = struct();
    end
    if ~isfield(opts,'rSeq'),  opts.rSeq = 0:max_rank; end
    if ~isfield(opts,'alpha'), opts.alpha = 5; end
    if ~isfield(opts,'rate'),  opts.rate = 0.8; end
    if ~isfield(opts,'seed'),  opts.seed = 2022; end
    if ~isfield(opts,'outer'), opts.outer = 5; end
    if ~isfield(opts,'tol'),   opts.tol = 1e-4; end
    if ~isfield(opts,'lambda'), opts.lambda = 1; end
    if ~isfield(opts,'verbose'), opts.verbose = true; end
    if ~isfield(opts,'spg')
        % ルートの TraceNorm.m と同じ設定
        % （fTol：目的関数の相対変化が 1e-6 未満の反復が 3 回続いたら止める）
        opts.spg = struct('iterations',1e4,'stepMax',1e9,'stepMin',1e-4, ...
                          'optTol',1e-3,'fTol',1e-6,'verbosity',0);
    end
    [m,n] = size(Y);
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    y = Ypm(:);
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);

    % training / test split (as in TraceNorm_auto)
    rng(opts.seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(m*n,1);
    ind_train(loc_train) = 1;
    ind_test = zeros(m*n,1);
    ind_test(loc_test) = 1;
    d_test = (1+Ypm(ind_test>0))/2;

    % initialization（順序版と同じく、学習用セルの潜在スコアの行列の上位の特異ベクトル。fe_start を参照）
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq),m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）

    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        L0 = UU(:,1:r)*S(1:r,1:r)*VV(:,1:r)';
        [Lh,th] = tracenorm_fe_fit(y,loc_train,A,f,fprime,sigma, ...
                                   opts.alpha*sqrt(m*n*r),L0,theta0,opts);
        Lh = truncate_rank(Lh,r);
        Mh = Lh+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if opts.verbose
            fprintf('r=%d  CV loglik/件 = %.4f\n', r, ll/numel(d_test));
        end
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Lb = Lh;
            thb = th;
        end
    end

    % refit with the selected rank on all observed entries
    [L,theta] = tracenorm_fe_fit(y,omega,A,f,fprime,sigma, ...
                                 opts.alpha*sqrt(m*n*rnk),Lb,thb,opts);
    L = truncate_rank(L,rnk);
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
end

function [L,theta] = tracenorm_fe_fit(y,idx,A,f,fprime,sigma,radius,L,theta,opts)
    [m,n] = size(L);
    Aobs = A(idx,:);
    y01 = (1+y(idx))/2;
    obj_last = inf;
    for o=1:opts.outer
        if radius > 0
            off = A*theta;
            funObj  = @(x) logObjectiveGeneral(x+off, y, idx, f, fprime);
            funProj = @(x,projTol,projData) projNucnorm(x,m,n,radius,projTol,projData);
            [Lv,~] = spgSolver(funObj, funProj, L(:), opts.spg);
            L = reshape(Lv,m,n);
            [L,theta] = fe_center_L(L,theta);
        else
            L = zeros(m,n);
        end
        theta = fe_probit(y01,Aobs,L(idx),sigma,opts.lambda,theta);
        obj = obj_1bit(y01,L(idx)+Aobs*theta,f);
        if radius == 0 || abs(obj_last-obj) < opts.tol*abs(obj)
            break;
        end
        obj_last = obj;
    end
end

function L = truncate_rank(L,r)
    if r == 0
        L = zeros(size(L));
        return;
    end
    [U,S,V] = svd(L,'econ');
    L = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
end
