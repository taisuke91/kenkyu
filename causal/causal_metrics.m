function met = causal_metrics(res,D,nbin)
%
% Evaluation of the ATT estimates and of the counterfactual predictions
% on the treated cells (the cells whose Y(0) is missing).
%
% Input:
%   res:    output of causal_methods
%   D:      truth (struct) with fields
%             treated  logical (p times q), cells used for the ATT
%             ATT      true (sample) ATT
%           and optionally
%             P0       true Pr(Y0=1)            (simulation)
%             M0       true latent index        (simulation)
%             Y0       true control outcomes on the treated cells
%                      (simulation / semi-synthetic)
%             Yobs     observed outcomes (for the oracle estimator)
%   nbin:   number of bins for the expected calibration error [10]
%
% Output (struct met, one field per method; 'Oracle' uses the true P0):
%   ATT, ATT_err (= ATT_hat - ATT),
%   KL_unobs, hellinger_unobs        (vs true P0, as in demo1.m)
%   logloss_unobs, accuracy_unobs, ECE_unobs  (vs Y0, as in movielens.m)
%   MSE_unobs                        (relative error of the latent index)
%   cover, len                       (credible interval, EB only)
%   time, rank
% Predicted probabilities are clipped to [1e-12, 1-1e-12] so that the
% KL divergence and the log loss stay finite.
%
    if nargin < 3
        nbin = 10;
    end
    tiny = 1e-12;
    treated = D.treated;
    has_P0 = isfield(D,'P0') && ~isempty(D.P0);
    has_M0 = isfield(D,'M0') && ~isempty(D.M0);
    has_Y0 = isfield(D,'Y0') && ~isempty(D.Y0);

    if has_P0 && isfield(D,'Yobs')
        o = struct();
        o.pred = D.P0;
        o.Mhat = [];
        if has_M0
            o.Mhat = D.M0;
        end
        o.ATT = mean(D.Yobs(treated)-D.P0(treated));
        o.ci = [NaN NaN];
        o.draws = [];
        o.time = 0;
        o.rank = NaN;
        res.Oracle = o;
    end

    if has_Y0
        y0 = D.Y0(treated);
        ok = ~isnan(y0);
        y0 = y0(ok);
    end

    names = fieldnames(res);
    met = struct();
    for k=1:numel(names)
        name = names{k};
        r = res.(name);
        m = struct();
        m.ATT = r.ATT;
        m.ATT_err = r.ATT-D.ATT;
        pr = min(max(r.pred(treated),tiny),1-tiny);

        m.KL_unobs = NaN;
        m.hellinger_unobs = NaN;
        if has_P0
            pt = D.P0(treated);
            m.KL_unobs = mean(KL_bernoulli(pt,pr));
            m.hellinger_unobs = mean(hellinger_bernoulli(pt,pr));
        end

        m.logloss_unobs = NaN;
        m.accuracy_unobs = NaN;
        m.ECE_unobs = NaN;
        if has_Y0
            pq = pr(ok);
            m.logloss_unobs = mean(-y0.*log(pq)-(1-y0).*log(1-pq));
            m.accuracy_unobs = mean((pq>=.5)==y0);
            bin = max(1,ceil(pq*nbin));
            calib = accumarray(bin,pq-y0,[nbin 1]);
            m.ECE_unobs = sum(abs(calib))/numel(pq);
        end

        m.MSE_unobs = NaN;
        if has_M0 && ~isempty(r.Mhat)
            mh = r.Mhat(treated);
            m0 = D.M0(treated);
            fin = isfinite(mh);
            if any(fin)
                m.MSE_unobs = norm(mh(fin)-m0(fin))^2/norm(m0(fin))^2;
            end
        end

        m.cover = NaN;
        m.len = NaN;
        if ~any(isnan(r.ci))
            m.cover = double(r.ci(1) <= D.ATT && D.ATT <= r.ci(2));
            m.len = r.ci(2)-r.ci(1);
        end
        m.time = r.time;
        m.rank = r.rank;
        met.(name) = m;
    end
end
