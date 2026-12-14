function res = ord_compare_methods(Yobs,W,k,opts)
%
% The 9 methods compared in causal_transition_ordered.m and
% causal_mask_eval_ordered.m. The cells with W = 1 are set to NaN and every
% method predicts P(Y(0) = c) there (no covariates):
%   'DiD'           did_ordered           (two-way FE ordered probit)
%   'MaxNorm', 'TraceNorm', 'MMGN'
%                   MaxNorm_ordered, TraceNorm_ordered, MMGN_ordered (low rank only)
%   'EB1', 'EB2'    EB1_ordered(_auto), EB2_ordered(_auto)
%   'MaxNorm_FE', 'TraceNorm_FE', 'MMGN_FE'
%                   MaxNorm_ordered_FE, TraceNorm_ordered_FE, MMGN_ordered_FE
%                   (low rank + two-way FE, no penalty on the FE)
%
% Input:
%   Yobs:  observed categories (p x q), 1..k, NaN = unobserved
%   W:     cells to predict (p x q, 1 = treated / hidden)
%   k:     number of categories
%   opts:  struct with optional fields (default in brackets)
%     methods    cell array of the names above [all 9, in this order]
%     max_rank   maximum rank of the low-rank methods [5]
%     nmc_EB     Monte Carlo sample size of EB [100]
%     iter_EB    (maximum) number of EM iterations of EB [30]
%     EB_auto    true: EB1_ordered_auto / EB2_ordered_auto [true]
%     quiet      suppress the printed output of the methods [true]
%
% Output (struct res, one field per method; the same fields as causal_methods_ordered):
%   pred (p x q x k), E (expected category), ATT = mean(Y - E) over the
%   cells with W = 1 and observed Y, ATT_cum ((k-1) x 1), rank, time,
%   n_pred (number of those cells with a prediction; the FE methods give
%   NaN for units / periods without any observation)
%
    if nargin < 4
        opts = struct();
    end
    if ~isfield(opts,'methods')
        opts.methods = {'DiD','MaxNorm','TraceNorm','MMGN','EB1','EB2', ...
                        'MaxNorm_FE','TraceNorm_FE','MMGN_FE'};
    end
    if ~isfield(opts,'max_rank'), opts.max_rank = 5; end
    if ~isfield(opts,'nmc_EB'),   opts.nmc_EB = 100; end
    if ~isfield(opts,'iter_EB'),  opts.iter_EB = 30; end
    if ~isfield(opts,'EB_auto'),  opts.EB_auto = true; end
    if ~isfield(opts,'quiet'),    opts.quiet = true; end
    max_rank = opts.max_rank;
    nmc = opts.nmc_EB;
    it = opts.iter_EB;
    eopt = struct('verbose',~opts.quiet);

    Ycf = Yobs;
    Ycf(W==1) = NaN;                         % 予測するセルは欠測にする
    ind_omega = double(~isnan(Ycf(:)));
    treated = (W==1) & ~isnan(Yobs);
    ytr = Yobs(treated);

    res = struct();
    for j=1:numel(opts.methods)
        name = opts.methods{j};
        if ~opts.quiet
            fprintf('--- %s ---\n', name);
        end
        rnk = NaN;
        t0 = tic;
        switch name
            case 'DiD'
                [~,~,~,~,pred] = run_quiet(opts.quiet,@() did_ordered(Ycf,k),5);
                rnk = 0;
            case 'MaxNorm'
                [pred,~,rnk] = run_quiet(opts.quiet,@() MaxNorm_ordered(Ycf,k,ind_omega,1,max_rank),3);
            case 'TraceNorm'
                [pred,~,rnk] = run_quiet(opts.quiet,@() TraceNorm_ordered(Ycf,k,ind_omega,1,max_rank),3);
            case 'MMGN'
                [pred,~,rnk] = run_quiet(opts.quiet,@() MMGN_ordered(Ycf,k,ind_omega,1,max_rank),3);
            case 'EB1'
                if opts.EB_auto
                    [~,pred] = run_quiet(opts.quiet,@() EB1_ordered_auto(Ycf,nmc,it,k,eopt),2);
                else
                    [~,pred] = run_quiet(opts.quiet,@() EB1_ordered(Ycf,nmc,it,k),2);
                end
            case 'EB2'
                if opts.EB_auto
                    [~,~,pred] = run_quiet(opts.quiet,@() EB2_ordered_auto(Ycf,nmc,it,k,eopt),3);
                else
                    [~,~,pred] = run_quiet(opts.quiet,@() EB2_ordered(Ycf,nmc,it,k),3);
                end
            case 'MaxNorm_FE'
                [pred,~,rnk] = run_quiet(opts.quiet,@() MaxNorm_ordered_FE(Ycf,k,ind_omega,max_rank),3);
            case 'TraceNorm_FE'
                [pred,~,rnk] = run_quiet(opts.quiet,@() TraceNorm_ordered_FE(Ycf,k,ind_omega,max_rank),3);
            case 'MMGN_FE'
                [pred,~,rnk] = run_quiet(opts.quiet,@() MMGN_ordered_FE(Ycf,k,ind_omega,max_rank),3);
            otherwise
                error('ord_compare_methods: unknown method %s', name);
        end
        out = struct();
        out.pred = pred;
        out.E = ord_mean(pred);
        ok = isfinite(out.E(treated));          % 予測できないセル（観測のない個体など）は除く
        out.ATT = mean(ytr(ok)-out.E(treated & isfinite(out.E)));
        out.ATT_cum = zeros(k-1,1);
        for c=2:k
            Sc = sum(pred(:,:,c:k),3);
            out.ATT_cum(c-1) = mean((ytr(ok) >= c)-Sc(treated & isfinite(out.E)));
        end
        out.n_pred = nnz(ok);
        out.rank = rnk;
        out.time = toc(t0);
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
