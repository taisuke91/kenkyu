function [pred,Mhat,rnk,theta,L] = MaxNorm_FE(Y,ind_omega,sigma,max_rank,X,opts)
%
% Max-norm 1-bit matrix completion with fixed effects and covariates, with
% the data-driven choice of the rank as in MaxNorm_auto_modified
% (alpha = 5 as in MaxNorm.m; factors with r+1 columns, then truncation
% of the interactive part to rank r). The rank grid starts at 0
% (= probit two-way fixed effects, DiD_probit).
% Model (probit):
%   Pr(Y_it = 1) = Phi( (L_it + a_i + b_t + covariate term) / sigma ),
%   ||L||_max <= alpha*sqrt(r) (through the row norms of the factors),
%   plus the ridge penalty lambda/2*||theta||^2 on the fixed effects.
%
% Input:
%   Y:          binary (0-1) data matrix (p times q), unobserved = NaN
%   ind_omega:  indicator vector of the observations (column-major)
%   sigma:      noise level
%   max_rank:   maximum rank of the interactive part
%   X:          covariates ([], p x d, or p x q x d; see fe_design)
%   opts:       struct with optional fields rSeq [0:max_rank], alpha [5],
%               maxiters [1000], tol [1e-4], seed [2022], rate [0.8], tauSeq [],
%               lambda [1] (ridge penalty on theta; shrinks the unit effects),
%               verbose [true] (print the progress as in Max_norm_ordered_modified)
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
    Ypm = Y;
    Ypm(Ypm==0) = -1;
    Ypm(isnan(Ypm)) = 0;
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    [ia,ta] = ndgrid(1:m,1:n);
    A = fe_design(ia(:),ta(:),m,n,X);

    % training / test split (as in MaxNorm_auto_modified)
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
    % 因子は r+1 列で解くので、上位 max(rSeq)+1 個をとる
    [theta0,Rres] = fe_start(Ypm,ind_train,A,sigma,opts.lambda);
    rmax = max(1,min([max(opts.rSeq)+1,m,n]));
    [UU,S,VV] = svds(Rres,rmax);      % 上位 rmax 個だけ（フル SVD より速い）

    best = -inf;
    rnk = opts.rSeq(1);
    for k=1:numel(opts.rSeq)
        r = min(opts.rSeq(k),size(S,1));
        if r == 0
            Lh = zeros(m,n);
            th = theta0;
        else
            rr = min(r+1,size(S,1));
            U0 = UU(:,1:rr)*sqrt(S(1:rr,1:rr));
            V0 = VV(:,1:rr)*sqrt(S(1:rr,1:rr));
            [Lh,th] = Max_norm_FE(Ypm,ind_train,f,fprime,sigma,r,opts.alpha,U0,V0,theta0,A, ...
                                  opts.maxiters,opts.tol,opts.tauSeq,opts.lambda,opts.verbose);
            [Lh,th] = fe_center_L(truncate_rank(Lh,r),th);
        end
        Mh = Lh+reshape(A*th,m,n);
        ll = -obj_1bit(d_test,Mh(ind_test>0),f);
        if ll > best || k == 1
            best = ll;
            rnk = r;
            Lb = Lh;
            thb = th;
        end
    end

    % refit with the selected rank on all observed entries
    if rnk == 0
        obs = ind_omega(:) > 0;
        theta = fe_probit((1+Ypm(obs))/2,A(obs,:),[],sigma,opts.lambda,thb);
        L = zeros(m,n);
    else
        [U,S2,V] = svd(Lb,'econ');
        rr = min(rnk+1,size(S2,1));
        U0 = U(:,1:rr)*sqrt(S2(1:rr,1:rr));
        V0 = V(:,1:rr)*sqrt(S2(1:rr,1:rr));
        [L,theta] = Max_norm_FE(Ypm,ind_omega,f,fprime,sigma,rnk,opts.alpha,U0,V0,thb,A, ...
                                opts.maxiters,opts.tol,opts.tauSeq,opts.lambda,opts.verbose);
        [L,theta] = fe_center_L(truncate_rank(L,rnk),theta);
    end
    Mhat = L+reshape(A*theta,m,n);
    pred = normcdf(Mhat,0,sigma);
end

function L = truncate_rank(L,r)
    [U,S,V] = svd(L,'econ');
    L = U(:,1:r)*S(1:r,1:r)*V(:,1:r)';
end
