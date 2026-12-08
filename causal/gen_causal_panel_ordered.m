function D = gen_causal_panel_ordered(p,q,r,k,opts)
%
% Generate a synthetic ordinal panel for causal inference (ordered probit
% version of gen_causal_panel). The latent index under control M0, the
% treatment index M1 = M0 + tau, the treatment assignment W and the
% covariates X are generated exactly as in gen_causal_panel (same options).
% The potential outcomes have k ordered categories (common noise):
%   Y0 = c  iff  theta(c) < M0 + e <= theta(c+1),
%   Y1 = c  iff  theta(c) < M1 + e <= theta(c+1),   e ~ N(0, sigma^2).
% By default the thresholds give equal category frequencies under control
% (quantiles of M0 + e over all cells), like the thresholds of
% varying_p_ordered.m (which uses the theoretical quantiles).
%
% Input:
%   p, q, r:  number of units, periods, rank of the factor part
%   k:        number of categories
%   opts:     options of gen_causal_panel, plus
%     theta   thresholds ((k+1) x 1 with -Inf, Inf, or (k-1) x 1)
%             [equal-frequency quantiles]
%
% Output (struct D):
%   Yobs        observed categories (p x q), NaN = unobserved
%   W, X, M0, M1, treated   as in gen_causal_panel
%   k, theta    number of categories, thresholds ((k+1) x 1)
%   P0, P1      category probabilities under control / treatment (p x q x k)
%   Y0, Y1      potential outcomes (all cells)
%   ATT         sample ATT on the category scale = mean(Y1 - Y0) over treated cells
%   ATT_pop     mean(E[Y1] - E[Y0]) over treated cells
%   ATT_cum     sample cumulative ATTs: mean(1{Y1>=c} - 1{Y0>=c}), c = 2..k
%
    if nargin < 5
        opts = struct();
    end
    rho = 1;
    if isfield(opts,'rho') && ~isempty(opts.rho)
        rho = opts.rho;
    end
    sigma = 1;
    if isfield(opts,'sigma') && ~isempty(opts.sigma)
        sigma = opts.sigma;
    end
    gopt = opts;
    gopt.rho = 1;               % 欠測は順序化の後で入れる
    G = gen_causal_panel(p,q,r,gopt);
    M0 = G.M0;
    M1 = G.M1;
    W = G.W;
    noise = sigma*randn(p,q);
    if isfield(opts,'theta') && ~isempty(opts.theta)
        cuts = opts.theta(:);
        cuts = cuts(isfinite(cuts));
    else
        z = sort(M0(:)+noise(:));
        cuts = z(round((1:k-1)'/k*numel(z)));
    end
    theta = [-Inf; cuts; Inf];
    Y0 = discretize(M0+noise, theta);
    Y1 = discretize(M1+noise, theta);
    Yobs = Y0;
    Yobs(W==1) = Y1(W==1);
    if rho < 1
        Yobs(rand(p,q)>rho) = NaN;
    end
    P0 = ord_probs(M0,cuts,sigma);
    P1 = ord_probs(M1,cuts,sigma);
    treated = (W==1) & ~isnan(Yobs);

    D = struct();
    D.Yobs = Yobs;
    D.W = W;
    D.X = G.X;
    D.k = k;
    D.theta = theta;
    D.M0 = M0;
    D.M1 = M1;
    D.P0 = P0;
    D.P1 = P1;
    D.Y0 = Y0;
    D.Y1 = Y1;
    D.treated = treated;
    D.ATT = mean(Y1(treated)-Y0(treated));
    E0 = ord_mean(P0);
    E1 = ord_mean(P1);
    D.ATT_pop = mean(E1(treated)-E0(treated));
    D.ATT_cum = zeros(k-1,1);
    for c=2:k
        D.ATT_cum(c-1) = mean((Y1(treated) >= c)-(Y0(treated) >= c));
    end
    D.opts = opts;
end
