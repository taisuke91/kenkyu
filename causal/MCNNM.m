function [pred,fit,lambda_opt] = MCNNM(Y,opts)
%
% Matrix completion with nuclear norm minimization (MC-NNM) of
% Athey, Bayati, Doudchenko, Imbens and Khosravi (2021, JASA),
% applied to the 0-1 outcomes as if they were continuous (squared loss):
%   min_{L,a,b} 1/2 sum_{obs} (Y_it - L_it - a_i - b_t)^2 + lambda*||L||_*
% The fixed effects a, b are not penalized. lambda is chosen on a held-out
% part of the observed entries (rate and seed as in the *_auto functions
% of the comparison methods).
%
% Input:
%   Y:      data matrix (p times q), NaN = not used (treated / unobserved)
%   opts:   struct with optional fields (default in brackets)
%             rate [0.8], seed [2022], nlam [10], lam_ratio [1e-3],
%             maxiters [300], tol [1e-6]
%
% Output:
%   pred:        imputed values clipped to [0,1] (p times q)
%   fit:         imputed values without clipping (p times q)
%   lambda_opt:  selected lambda
%
    if nargin < 2
        opts = struct();
    end
    if ~isfield(opts,'rate'),      opts.rate = 0.8; end
    if ~isfield(opts,'seed'),      opts.seed = 2022; end
    if ~isfield(opts,'nlam'),      opts.nlam = 10; end
    if ~isfield(opts,'lam_ratio'), opts.lam_ratio = 1e-3; end
    if ~isfield(opts,'maxiters'),  opts.maxiters = 300; end
    if ~isfield(opts,'tol'),       opts.tol = 1e-6; end
    [p,q] = size(Y);
    obs = ~isnan(Y);

    % training / test split of the observed entries
    rng(opts.seed);
    omega = find(obs);
    loc_train = randsample(omega, ceil(opts.rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    obs_tr = false(p,q);
    obs_tr(loc_train) = true;
    obs_te = false(p,q);
    obs_te(loc_test) = true;

    % lambda grid
    [a,b] = twfe_means(Y,obs_tr,zeros(p,1),zeros(1,q),50);
    R = zeros(p,q);
    F = a*ones(1,q)+ones(p,1)*b;
    R(obs_tr) = Y(obs_tr)-F(obs_tr);
    lam_max = max(svd(R));
    lams = lam_max*logspace(0,log10(opts.lam_ratio),opts.nlam);

    % select lambda on the test entries (warm starts along the path)
    L = zeros(p,q);
    best = inf;
    kbest = 1;
    L_best = L;
    a_best = a;
    b_best = b;
    for k=1:opts.nlam
        [L,a,b] = mcnnm_fit(Y,obs_tr,lams(k),L,a,b,opts.maxiters,opts.tol);
        F = L+a*ones(1,q)+ones(p,1)*b;
        mse = mean((Y(obs_te)-F(obs_te)).^2);
        if mse < best
            best = mse;
            kbest = k;
            L_best = L;
            a_best = a;
            b_best = b;
        end
    end
    lambda_opt = lams(kbest);

    % refit on all observed entries
    [L,a,b] = mcnnm_fit(Y,obs,lambda_opt,L_best,a_best,b_best,opts.maxiters,opts.tol);
    fit = L+a*ones(1,q)+ones(p,1)*b;
    pred = min(max(fit,0),1);
end

function [L,a,b] = mcnnm_fit(Y,obs,lambda,L,a,b,maxiters,tol)
    [p,q] = size(Y);
    for it=1:maxiters
        [a,b] = twfe_means(Y-L,obs,a,b,3);
        F = a*ones(1,q)+ones(p,1)*b;
        T = L;
        T(obs) = Y(obs)-F(obs);
        [U,S,V] = svd(T,'econ');
        s = max(diag(S)-lambda,0);
        k = s > 0;
        L_new = U(:,k)*diag(s(k))*V(:,k)';
        rel = norm(L_new-L,'fro')^2/max(norm(L,'fro')^2,eps);
        L = L_new;
        if rel < tol
            break;
        end
    end
end

function [a,b] = twfe_means(R,obs,a,b,sweeps)
% two-way fixed effects of R on the observed entries (backfitting)
    [p,q] = size(R);
    R(~obs) = 0;
    no_r = max(sum(obs,2),1);
    no_c = max(sum(obs,1),1);
    for s=1:sweeps
        a = sum((R-ones(p,1)*b).*obs,2)./no_r;
        b = sum((R-a*ones(1,q)).*obs,1)./no_c;
    end
end
