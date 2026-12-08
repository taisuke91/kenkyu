function res = causal_methods_ordered(Yobs,W,X,k,opts)
%
% Ordinal version of causal_methods: estimate the ATT for an ordinal panel
% (categories 1..k) by completing the control potential outcomes Y(0).
% The treated cells (W=1) are set to NaN and every method predicts the
% category probabilities P(Y0 = c) there. The ATT on the category scale
% and the cumulative ATTs are
%   ATT          = mean over treated cells of ( Y_it - E[Y0_it] )
%   ATT_cum(c-1) = mean over treated cells of ( 1{Y_it >= c} - P(Y0_it >= c) ),  c = 2..k
% (ATT = sum of the cumulative ATTs).
%
% Input:
%   Yobs:   observed categories (p times q), 1..k, NaN = unobserved
%   W:      treatment indicator (p times q)
%   X:      covariates, [] if none (standardized internally, as in causal_methods)
%   k:      number of categories [max(Yobs(:))]
%   opts:   struct with optional fields (default in brackets)
%     sigma      noise level of the probit model [1]
%     max_rank   maximum rank for the low-rank methods [10]
%     nmc_EB     Monte Carlo sample size of EB [100]
%     iter_EB    (maximum) number of EM iterations of EB [30]
%     EB_auto    true: EB1_ordered_auto / EB2_ordered_auto / EB3_ordered_auto
%                (number of EM iterations chosen on a hold-out, as in
%                varying_p_ordered.m); false: fixed iter_EB iterations [true]
%     ndraw      posterior draws for the EB credible interval (0 = none) [200]
%     burnin     burn-in of the posterior draws [50]
%     level      level of the credible interval [0.95]
%     lambda_FE  ridge on the fixed effects of the *_FE methods [1]
%     lambda_DiD ridge on the fixed effects of DiDprobit(X) [1e-2]
%     quiet      suppress the printed output of the methods [false]
%     methods    cell array of method names, chosen from
%       'Naive'         category frequencies of the control cells
%       'DiD'           two-way FE imputation of 1{Y>=c} (linear; the sum is
%                       the TWFE imputation of Y)          (cum_linear_ordered)
%       'DiDX'          DiD + covariates
%       'DiDprobit'     ordered probit with two-way fixed effects (fe_oprobit)
%       'DiDprobitX'    DiDprobit + covariates
%       'MCNNM'         Athey et al. (2021) applied to 1{Y>=c}
%       'MMGN','TraceNorm','MaxNorm'
%                       MMGN_ordered, TraceNorm_ordered, MaxNorm_ordered
%                       (low rank only, no fixed effects)
%       'MMGN_FE','TraceNorm_FE','MaxNorm_FE'
%                       MMGN_FE_ordered, TraceNorm_FE_ordered, MaxNorm_FE_ordered
%                       (low rank + fixed effects + covariates)
%       'EB1','EB2'     EB1_ordered(_auto), EB2_ordered(_auto)
%       'EB3'           EB3_ordered(_auto) (covariate-dependent prior mean)
%     [all of them; DiDX, DiDprobitX and EB3 only if X is given]
%     The names are the same as in causal_methods, so that
%     export_causal_results draws the methods with the same colors.
%
% Output (struct res, one field per method):
%   res.(method).pred     P(Y0 = c) (p times q times k)
%   res.(method).E        expected category E[Y0] (p times q)
%   res.(method).ATT      ATT on the category scale
%   res.(method).ATT_cum  cumulative ATTs ((k-1) times 1)
%   res.(method).ci       credible interval of the ATT (EB only, else [NaN NaN])
%   res.(method).draws    posterior draws of the ATT (EB only)
%   res.(method).theta    thresholds ((k+1) times 1; NaN for the linear methods)
%   res.(method).time, .rank (selected rank), .iter (EB: number of EM iterations)
%
    if nargin < 3
        X = [];
    end
    if nargin < 4 || isempty(k)
        k = max(Yobs(:));
    end
    if nargin < 5
        opts = struct();
    end
    if ~isfield(opts,'sigma'),      opts.sigma = 1; end
    if ~isfield(opts,'max_rank'),   opts.max_rank = 10; end
    if ~isfield(opts,'nmc_EB'),     opts.nmc_EB = 100; end
    if ~isfield(opts,'iter_EB'),    opts.iter_EB = 30; end
    if ~isfield(opts,'EB_auto'),    opts.EB_auto = true; end
    if ~isfield(opts,'ndraw'),      opts.ndraw = 200; end
    if ~isfield(opts,'burnin'),     opts.burnin = 50; end
    if ~isfield(opts,'level'),      opts.level = 0.95; end
    if ~isfield(opts,'lambda_FE'),  opts.lambda_FE = 1; end
    if ~isfield(opts,'lambda_DiD'), opts.lambda_DiD = 1e-2; end
    if ~isfield(opts,'quiet'),      opts.quiet = false; end
    if ~isfield(opts,'methods')
        opts.methods = {'Naive','DiD','DiDX','DiDprobit','DiDprobitX','MCNNM', ...
                        'MMGN','TraceNorm','MaxNorm', ...
                        'MMGN_FE','TraceNorm_FE','MaxNorm_FE', ...
                        'EB1','EB2','EB3'};
    end
    if isempty(X)
        useX = {'DiDX','DiDprobitX','EB3'};
        keep = true(size(opts.methods));
        for j=1:numel(useX)
            keep = keep & ~strcmp(opts.methods,useX{j});
        end
        opts.methods = opts.methods(keep);
    end
    Xs = standardize(X);
    sigma = opts.sigma;
    max_rank = opts.max_rank;
    nmc_EB = opts.nmc_EB;
    iter_EB = opts.iter_EB;
    alev = (1-opts.level)/2;

    [p,q] = size(Yobs);
    Ycf = Yobs;
    Ycf(W==1) = NaN;                       % 処置セルの Y(0) は欠測
    ind_omega = double(~isnan(Ycf(:)));
    treated = (W==1) & ~isnan(Yobs);
    ytr = Yobs(treated);
    obs = ~isnan(Ycf(:));
    [ia,ta] = ndgrid(1:p,1:q);
    feopt = struct('lambda',opts.lambda_FE,'verbose',~opts.quiet);

    res = struct();
    for j=1:numel(opts.methods)
        name = opts.methods{j};
        if ~opts.quiet
            fprintf('--- %s ---\n', name);
        end
        pred = [];
        Efit = [];
        rnk = NaN;
        cnt = NaN;
        MU = [];
        SIGMA = [];
        th = nan(k+1,1);
        t0 = tic;
        switch name
            case 'Naive'
                yc = Ycf(obs);
                pred = zeros(p,q,k);
                for c=1:k
                    pred(:,:,c) = mean(yc == c);
                end
            case 'DiD'
                [pred,Efit] = cum_linear_ordered(Ycf,k,'DiD',[]);
            case 'DiDX'
                [pred,Efit] = cum_linear_ordered(Ycf,k,'DiD',Xs);
            case 'MCNNM'
                [pred,Efit] = cum_linear_ordered(Ycf,k,'MCNNM');
            case {'DiDprobit','DiDprobitX'}
                Xu = [];
                if strcmp(name,'DiDprobitX')
                    Xu = Xs;
                end
                A = fe_design(ia(:),ta(:),p,q,Xu);
                c0 = ord_init_thresholds(Ycf(obs),k,false);
                [tfe,cuts] = fe_oprobit(Ycf(obs),A(obs,:),[],sigma,opts.lambda_DiD,[],c0);
                pred = ord_probs(reshape(A*tfe,p,q),cuts,sigma);
                th = [-Inf; cuts(:); Inf];
            case 'MMGN'
                [pred,~,rnk,th] = run_quiet(opts.quiet,@() MMGN_ordered(Ycf,k,ind_omega,sigma,max_rank),4);
            case 'TraceNorm'
                [pred,~,rnk,th] = run_quiet(opts.quiet,@() TraceNorm_ordered(Ycf,k,ind_omega,sigma,max_rank),4);
            case 'MaxNorm'
                [pred,~,rnk,th] = run_quiet(opts.quiet,@() MaxNorm_ordered(Ycf,k,ind_omega,sigma,max_rank),4);
            case 'MMGN_FE'
                [pred,~,rnk,th] = MMGN_FE_ordered(Ycf,k,ind_omega,sigma,max_rank,Xs,feopt);
            case 'TraceNorm_FE'
                [pred,~,rnk,th] = TraceNorm_FE_ordered(Ycf,k,ind_omega,sigma,max_rank,Xs,feopt);
            case 'MaxNorm_FE'
                [pred,~,rnk,th] = MaxNorm_FE_ordered(Ycf,k,ind_omega,sigma,max_rank,Xs,feopt);
            case 'EB1'
                if opts.EB_auto
                    eopt = struct('verbose',~opts.quiet);
                    [SIGMA,pred,cnt,th] = run_quiet(opts.quiet,@() EB1_ordered_auto(Ycf,nmc_EB,iter_EB,k,eopt),4);
                else
                    [SIGMA,pred,cnt,th] = run_quiet(opts.quiet,@() EB1_ordered(Ycf,nmc_EB,iter_EB,k),4);
                end
                MU = zeros(p,q);
            case 'EB2'
                if opts.EB_auto
                    eopt = struct('verbose',~opts.quiet);
                    [mu,SIGMA,pred,cnt,th] = run_quiet(opts.quiet,@() EB2_ordered_auto(Ycf,nmc_EB,iter_EB,k,eopt),5);
                else
                    [mu,SIGMA,pred,cnt,th] = run_quiet(opts.quiet,@() EB2_ordered(Ycf,nmc_EB,iter_EB,k),5);
                end
                MU = ones(p,1)*mu(:)';
            case 'EB3'
                if opts.EB_auto
                    eopt = struct('verbose',~opts.quiet);
                    [~,SIGMA,pred,cnt,th,~,MU] = run_quiet(opts.quiet,@() EB3_ordered_auto(Ycf,Xs,nmc_EB,iter_EB,k,eopt),7);
                else
                    [~,SIGMA,pred,cnt,th,~,MU] = run_quiet(opts.quiet,@() EB3_ordered(Ycf,Xs,nmc_EB,iter_EB,k),7);
                end
            otherwise
                error('causal_methods_ordered: unknown method %s',name);
        end
        time = toc(t0);

        E = ord_mean(pred);
        if isempty(Efit)
            Efit = E;
        end
        out = struct();
        out.pred = pred;
        out.E = E;
        out.ATT = mean(ytr-Efit(treated));
        out.ATT_cum = zeros(k-1,1);
        for c=2:k
            Sc = sum(pred(:,:,c:k),3);
            out.ATT_cum(c-1) = mean((ytr >= c)-Sc(treated));
        end
        out.ci = [NaN NaN];
        out.draws = [];
        out.theta = th(:);
        out.time = time;
        out.rank = rnk;
        out.iter = cnt;
        if ~isempty(MU) && opts.ndraw > 0
            draws = EB_ATT_draws_ordered(Ycf,Yobs,treated,MU,SIGMA,th,opts.ndraw,opts.burnin);
            out.draws = draws;
            ci = quantile(draws,[alev 1-alev]);
            out.ci = ci(:)';
        end
        res.(name) = out;
    end
end

function varargout = run_quiet(quiet,fun,nout)
% fun() を呼ぶ。quiet なら途中経過の表示を捨てる（evalc）
    out = cell(1,nout);
    if quiet
        evalc('[out{1:nout}] = fun();');
    else
        [out{1:nout}] = fun();
    end
    varargout = out(1:nargout);
end

function Xs = standardize(X)
% standardize each covariate (over units, or over all cells if time-varying)
    if isempty(X)
        Xs = [];
        return;
    end
    Xs = X;
    if ndims(X) == 3
        for j=1:size(X,3)
            xj = X(:,:,j);
            Xs(:,:,j) = (xj-mean(xj(:)))/max(std(xj(:)),eps);
        end
    else
        Xs = (X-ones(size(X,1),1)*mean(X,1))./(ones(size(X,1),1)*max(std(X,0,1),eps));
    end
end
