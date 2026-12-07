function res = causal_methods(Yobs,W,X,opts)
%
% Estimate the average treatment effect on the treated (ATT) for a binary
% panel by completing the matrix of control potential outcomes Y(0).
% The treated cells (W=1) are set to NaN and every method predicts
% Pr(Y0=1) there; the ATT is estimated by
%   ATT_hat = mean over treated cells of ( Y_it - pred_it ).
%
% Input:
%   Yobs:   observed binary (0-1) matrix (p times q), unobserved = NaN
%           (rows = units, columns = periods)
%   W:      treatment indicator (p times q)
%   X:      covariates, [] if none (standardized internally):
%             p x d      unit covariates (time-varying coefficients)
%             p x q x d  time-varying covariates (common coefficients)
%   opts:   struct with optional fields (default in brackets)
%     sigma     noise level of the probit model [1]
%     max_rank  maximum rank for the low-rank methods [10]
%     nmc_EB    Monte Carlo sample size of EB [100]
%     iter_EB   number of EM iterations of EB [20]
%     ndraw     posterior draws for the EB credible interval [200] (0 = none)
%     burnin    burn-in for the EB credible interval [50]
%     level     level of the credible interval [0.95]
%     quiet     suppress the printed output of the methods [false]
%               （順序版のスクリプトと同じく、既定では各手法の途中経過を表示する）
%     methods   cell array of method names, chosen from
%       'Naive'        difference in means (treated vs control cells)
%       'DiD'          two-way FE imputation (parallel trends, rank 2)
%       'DiDX'         DiD + covariates (conditional parallel trends)
%       'DiDprobit'    probit two-way FE imputation (latent parallel trends)
%       'DiDprobitX'   DiDprobit + covariates
%       'MCNNM'        Athey et al. (2021): nuclear norm + FE, squared loss
%       'MMGN','TraceNorm','MaxNorm'   as in demo1.m (low rank only)
%       'MMGN_FE','TraceNorm_FE','MaxNorm_FE'
%                      low rank + unpenalized two-way FE + covariates
%                      (1-bit likelihood; rank grid 0:max_rank)
%       'EB1','EB2'    as in demo1.m
%       'EB3'          EB with covariate-dependent prior mean
%     [all of them; DiDX, DiDprobitX and EB3 only if X is given]
%
% Output (struct res, one field per method):
%   res.(method).pred   predicted Pr(Y0=1) on all cells (p times q)
%   res.(method).Mhat   estimated latent index ([] if not available)
%   res.(method).ATT    ATT estimate
%   res.(method).ci     credible interval of the ATT (EB only, else [NaN NaN])
%   res.(method).draws  posterior draws of the ATT (EB only)
%   res.(method).time   computation time (without the credible interval)
%   res.(method).rank   selected rank (low-rank methods)
%
    if nargin < 3
        X = [];
    end
    if nargin < 4
        opts = struct();
    end
    if ~isfield(opts,'sigma'),    opts.sigma = 1; end
    if ~isfield(opts,'max_rank'), opts.max_rank = 10; end
    if ~isfield(opts,'nmc_EB'),   opts.nmc_EB = 100; end
    if ~isfield(opts,'iter_EB'),  opts.iter_EB = 20; end
    if ~isfield(opts,'ndraw'),    opts.ndraw = 200; end
    if ~isfield(opts,'burnin'),   opts.burnin = 50; end
    if ~isfield(opts,'level'),    opts.level = 0.95; end
    if ~isfield(opts,'quiet'),    opts.quiet = false; end
    if ~isfield(opts,'methods')
        opts.methods = {'Naive','DiD','DiDX','DiDprobit','DiDprobitX','MCNNM', ...
                        'MMGN','TraceNorm','MaxNorm', ...
                        'MMGN_FE','TraceNorm_FE','MaxNorm_FE', ...
                        'EB1','EB2','EB3'};
    end
    if isempty(X)
        useX = {'DiDX','DiDprobitX','EB3'};
        keep = true(size(opts.methods));
        for k=1:numel(useX)
            keep = keep & ~strcmp(opts.methods,useX{k});
        end
        opts.methods = opts.methods(keep);
    end
    Xs = standardize(X);
    sigma = opts.sigma;
    max_rank = opts.max_rank;
    nmc_EB = opts.nmc_EB;
    iter_EB = opts.iter_EB;
    ndraw = opts.ndraw;
    burnin = opts.burnin;
    alev = (1-opts.level)/2;

    [p,q] = size(Yobs);
    Ycf = Yobs;
    Ycf(W==1) = NaN; %make the value nan for the place of treatment
    ind_omega = double(~isnan(Ycf(:)));
    treated = (W==1) & ~isnan(Yobs); %observed だが、W=1 (attがわかる)
    ytr = Yobs(treated);

    feopt = struct('verbose',~opts.quiet);   % *_FE の途中経過の表示
    res = struct();
    for k=1:numel(opts.methods)
        name = opts.methods{k};
        if ~opts.quiet
            fprintf('--- %s ---\n', name);   % どの手法の表示かを分かるようにする
        end
        pred = [];
        fit = [];
        Mhat = [];
        rnk = NaN;
        MU = [];
        SIGMA = [];
        mu = [];
        B = [];
        cnt = [];
        draws = [];
        t0 = tic;
        switch name
            case 'Naive'
                pred = mean(Ycf(~isnan(Ycf)))*ones(p,q); %W=0のもので平均を取る
                fit = pred;
            case 'DiD'
                [pred,fit] = DiD_impute(Ycf,[]);
            case 'DiDX'
                [pred,fit] = DiD_impute(Ycf,Xs);
            case 'DiDprobit'
                [pred,Mhat] = DiD_probit(Ycf,[],sigma);
                fit = pred;
            case 'DiDprobitX'
                [pred,Mhat] = DiD_probit(Ycf,Xs,sigma);
                fit = pred;
            case 'MCNNM'
                [pred,fit] = MCNNM(Ycf);
            case 'MMGN'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = MMGN(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = MMGN(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'TraceNorm'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = TraceNorm(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = TraceNorm(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'MaxNorm'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = MaxNorm(Ycf,ind_omega,sigma,max_rank);');
                else
                    [pred,Mhat,rnk] = MaxNorm(Ycf,ind_omega,sigma,max_rank);
                end
                fit = pred;
            case 'MMGN_FE'
                [pred,Mhat,rnk] = MMGN_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                fit = pred;
            case 'TraceNorm_FE'
                if opts.quiet
                    evalc('[pred,Mhat,rnk] = TraceNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);');
                else
                    [pred,Mhat,rnk] = TraceNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                end
                fit = pred;
            case 'MaxNorm_FE'
                [pred,Mhat,rnk] = MaxNorm_FE(Ycf,ind_omega,sigma,max_rank,Xs,feopt);
                fit = pred;
            case 'EB1'
                if opts.quiet
                    evalc('[SIGMA,pred,cnt] = EB1(Ycf,nmc_EB,iter_EB);');
                else
                    [SIGMA,pred,cnt] = EB1(Ycf,nmc_EB,iter_EB);
                end
                MU = zeros(p,q);
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            case 'EB2'
                if opts.quiet
                    evalc('[mu,SIGMA,pred,cnt] = EB2(Ycf,nmc_EB,iter_EB);');
                else
                    [mu,SIGMA,pred,cnt] = EB2(Ycf,nmc_EB,iter_EB);
                end
                MU = ones(p,1)*mu';
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            case 'EB3'
                if opts.quiet
                    evalc('[B,SIGMA,pred,cnt,MU] = EB3(Ycf,Xs,nmc_EB,iter_EB);');
                else
                    [B,SIGMA,pred,cnt,MU] = EB3(Ycf,Xs,nmc_EB,iter_EB);
                end
                Mhat = norminv(pred,0,sigma);
                fit = pred;
            otherwise
                error('causal_methods: unknown method %s',name);
        end
        time = toc(t0);

        out = struct();
        out.pred = pred;
        out.Mhat = Mhat;
        out.ATT = mean(ytr-fit(treated));
        out.ci = [NaN NaN];
        out.draws = [];
        out.time = time;
        out.rank = rnk;
        if ~isempty(MU) && ndraw > 0
            draws = EB_ATT_draws(Ycf,Yobs,treated,MU,SIGMA,ndraw,burnin);
            out.draws = draws;
            ci = quantile(draws,[alev 1-alev]);
            out.ci = ci(:)';
        end
        res.(name) = out;
    end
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
