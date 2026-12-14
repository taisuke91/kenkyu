function D = gen_causal_panel(p,q,r,opts)
%
% Generate a synthetic binary panel for causal inference
% (units x periods, staggered adoption, probit model).
%
% Latent index under control (follows demo1.m / demo2.m):
%   M0 = s*U*V + alpha*1' + 1*beta + (covariate term)
%     U = 2*rand(p,r)-1, V = 2*rand(r,q)-1      (low-rank interactive part)
%     alpha (unit effects), beta (time effects)  (two-way fixed effects)
%   covariate term:
%     xtype = 'unit': X (p x d) ~ N(0,1), X*Gam, Gam ~ gx*U(-1,1) (d x q)
%                     (unit covariates with time-varying effects)
%     xtype = 'time': X (p x q x d), X(i,t,j) = c(i,j)*s_t + 0.5*e_itj,
%                     s_t = linspace(-1,1,q), c ~ N(0,1);
%                     effect sum_j gamma_j*X(i,t,j), |gamma_j| = gx
%                     (time-varying covariates with unit-specific trends)
% Potential outcomes (common noise eps = sigma*randn):
%   Y0 = 1{M0 + eps > 0},  Y1 = 1{M0 + tau_it + eps > 0}
% Observed outcome: Yobs = Y1 if W=1, Y0 if W=0 (unobserved entries = NaN)
%
% Input:
%   p, q, r:    number of units, number of periods, rank of the factor part
%   opts:       struct with optional fields (default in brackets)
%     s           scale of the factor part [1]
%     a           scale of unit effects alpha ~ a*U(-1,1) [0]
%     b           scale of time effects beta ~ b*U(-1,1) [0]
%     d           number of covariates [0]
%     xtype       'unit' | 'time' ['unit']
%     gx          scale of the covariate effects [0]
%     sigma       noise level of the probit model [1]
%     rho         probability that an entry is observed [1]
%     tau         treatment effect on the latent index [0.5]
%     tau_sd      heterogeneity of the effect: tau_it = tau + tau_sd*randn [0]
%     conf        strength of confounding in the assignment [1]
%     conf_on     'factor' | 'level' | 'covariate' ['factor']
%                   factor:    treated units have large U(:,1) (non-parallel trends)
%                   level:     treated units have large alpha (parallel trends hold)
%                   covariate: treated units have large X(:,1) ('unit') or a
%                              large covariate trend c(:,1) ('time')
%     frac_treated expected fraction of treated units [0.3]
%     T0          adoption happens in periods T0+1,...,q [floor(q/2)]
%     design      'staggered' | 'block' ['staggered']
%
% Output (struct D):
%   Yobs        observed binary matrix (p x q), NaN = unobserved
%   W           treatment indicator (p x q)
%   X           covariates ([], p x d, or p x q x d)
%   M0, M1      latent index under control / treatment
%   P0, P1      Pr(Y0=1), Pr(Y1=1)
%   Y0, Y1      potential outcomes (all entries)
%   treated     logical (p x q): W=1 and observed (cells used for the ATT)
%   ATT         sample ATT  = mean(Y1-Y0) over treated cells
%   ATT_pop     ATT on the probability scale = mean(P1-P0) over treated cells
%
    if nargin < 4
        opts = struct();
    end
    opts = set_default(opts,'s',1);
    opts = set_default(opts,'a',0);
    opts = set_default(opts,'b',0);
    opts = set_default(opts,'d',0);
    opts = set_default(opts,'xtype','unit');
    opts = set_default(opts,'gx',0);
    opts = set_default(opts,'sigma',1);
    opts = set_default(opts,'rho',1);
    opts = set_default(opts,'tau',0.5);
    opts = set_default(opts,'tau_sd',0);
    opts = set_default(opts,'conf',1);
    opts = set_default(opts,'conf_on','factor');
    opts = set_default(opts,'frac_treated',0.3);
    opts = set_default(opts,'T0',floor(q/2));
    opts = set_default(opts,'design','staggered');
    sigma = opts.sigma;

    % latent index under control
    U = 2*rand(p,r)-1;
    V = 2*rand(r,q)-1;
    alpha = opts.a*(2*rand(p,1)-1);
    beta = opts.b*(2*rand(1,q)-1);
    XG = zeros(p,q);
    X = [];
    zcov = [];
    if opts.d > 0
        if strcmp(opts.xtype,'time')
            c = randn(p,opts.d);
            st = linspace(-1,1,q);
            X = zeros(p,q,opts.d);
            gam = opts.gx*(2*(rand(opts.d,1)>0.5)-1);
            for j=1:opts.d
                X(:,:,j) = c(:,j)*st+0.5*randn(p,q);
                XG = XG+gam(j)*X(:,:,j);
            end
            zcov = c(:,1);
        else
            X = randn(p,opts.d);
            Gam = opts.gx*(2*rand(opts.d,q)-1);
            XG = X*Gam;
            zcov = X(:,1);
        end
    end
    M0 = opts.s*U*V+alpha*ones(1,q)+ones(p,1)*beta+XG;

    % confounding score
    switch opts.conf_on
        case 'factor'
            z = U(:,1);
        case 'level'
            if opts.a == 0
                error('gen_causal_panel: conf_on = ''level'' requires opts.a > 0');
            end
            z = alpha;
        case 'covariate'
            if opts.d == 0
                error('gen_causal_panel: conf_on = ''covariate'' requires opts.d > 0');
            end
            z = zcov;
        otherwise
            error('gen_causal_panel: unknown conf_on');
    end
    W = assign_staggered(z,q,opts.conf,opts.frac_treated,opts.T0,opts.design);

    % potential outcomes with common noise
    tau_it = opts.tau+opts.tau_sd*randn(p,q);
    M1 = M0+tau_it;
    noise = sigma*randn(p,q);
    Y0 = double(M0+noise>0);
    Y1 = double(M1+noise>0);
    Yobs = Y0;
    Yobs(W==1) = Y1(W==1);
    if opts.rho < 1
        Yobs(rand(p,q)>opts.rho) = NaN;
    end

    P0 = normcdf(M0,0,sigma);
    P1 = normcdf(M1,0,sigma);
    treated = (W==1) & ~isnan(Yobs);

    D = struct();
    D.Yobs = Yobs;
    D.W = W;
    D.X = X;
    D.M0 = M0;
    D.M1 = M1;
    D.P0 = P0;
    D.P1 = P1;
    D.Y0 = Y0;
    D.Y1 = Y1;
    D.treated = treated;
    D.ATT = mean(Y1(treated)-Y0(treated));
    D.ATT_pop = mean(P1(treated)-P0(treated));
    D.opts = opts;
end

function opts = set_default(opts,name,val)
    if ~isfield(opts,name) || isempty(opts.(name))
        opts.(name) = val;
    end
end
