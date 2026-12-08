function met = causal_metrics_ordered(res,D,nbin)
%
% Evaluation of the ordinal ATT estimates and of the predicted category
% probabilities of Y(0) on the treated cells (ordinal version of
% causal_metrics; the probability metrics are those of varying_p_ordered.m:
% KL_ordered, hellinger_bernoulli_ordered, calib_ordered).
%
% Input:
%   res:   output of causal_methods_ordered
%   D:     truth (struct) with fields
%            treated  logical (p times q), cells used for the ATT
%            ATT      true ATT on the category scale
%          and optionally
%            ATT_cum  true cumulative ATTs ((k-1) times 1)
%            P0       true category probabilities of Y0 (simulation)
%            Y0       true control outcomes on the treated cells
%            Yobs     observed outcomes (for the oracle estimator)
%   nbin:  number of bins of the ECE [10]
%
% Output (struct met, one field per method; 'Oracle' uses the true P0).
% The names are the same as in causal_metrics where the meaning is the same,
% so that causal_store_ordered / export_causal_results can be used:
%   ATT, ATT_err (= ATT_hat - ATT)
%   ATTcum_err       mean over c of |ATT_cum_hat(c) - ATT_cum(c)|
%   KL_unobs         mean of KL_ordered(P0, P_hat) over the treated cells
%   hellinger_unobs  mean of hellinger_bernoulli_ordered(P0, P_hat)
%   logloss_unobs    cross entropy -log P_hat(Y0)          (calib_ordered: CE)
%   LIK_unobs        mean of P_hat(Y0)                     (calib_ordered: LIK)
%   accuracy_unobs   accuracy of the most probable category (calib_ordered: acc)
%   ECE_unobs        ECE averaged over the thresholds       (calib_ordered: ECE_mean)
%   RPS_unobs        ranked probability score sum_c (F_hat(c) - 1{Y0<=c})^2 / (k-1)
%   MSE_unobs        NaN (the latent scale differs between the methods)
%   cover, len       credible interval (EB only), time, rank, iter
% Predicted probabilities are clipped to at least 1e-12 (and renormalized),
% so that the KL divergence and the log loss stay finite (the linear
% methods can give probability 0).
%
    if nargin < 3
        nbin = 10;
    end
    tiny = 1e-12;
    treated = D.treated;
    has_P0 = isfield(D,'P0') && ~isempty(D.P0);
    has_Y0 = isfield(D,'Y0') && ~isempty(D.Y0);
    has_cum = isfield(D,'ATT_cum') && ~isempty(D.ATT_cum);
    names = fieldnames(res);
    k = size(res.(names{1}).pred,3);

    if has_P0 && isfield(D,'Yobs')
        o = struct();
        o.pred = D.P0;
        o.E = ord_mean(D.P0);
        ytr = D.Yobs(treated);
        o.ATT = mean(ytr-o.E(treated));
        o.ATT_cum = zeros(k-1,1);
        for c=2:k
            Sc = sum(D.P0(:,:,c:k),3);
            o.ATT_cum(c-1) = mean((ytr >= c)-Sc(treated));
        end
        o.ci = [NaN NaN];
        o.draws = [];
        o.time = 0;
        o.rank = NaN;
        o.iter = NaN;
        res.Oracle = o;
        names = fieldnames(res);
    end

    if has_Y0
        test = treated & ~isnan(D.Y0);
    end

    met = struct();
    for j=1:numel(names)
        name = names{j};
        r = res.(name);
        m = struct();
        m.ATT = r.ATT;
        m.ATT_err = r.ATT-D.ATT;
        m.ATTcum_err = NaN;
        if has_cum
            m.ATTcum_err = mean(abs(r.ATT_cum(:)-D.ATT_cum(:)));
        end
        P = max(r.pred,tiny);
        P = P./sum(P,3);

        m.KL_unobs = NaN;
        m.hellinger_unobs = NaN;
        if has_P0
            KL = KL_ordered(D.P0,P);
            m.KL_unobs = mean(KL(treated(:)));
            h = hellinger_bernoulli_ordered(D.P0,P);
            m.hellinger_unobs = mean(h(treated));
        end

        m.logloss_unobs = NaN;
        m.LIK_unobs = NaN;
        m.accuracy_unobs = NaN;
        m.ECE_unobs = NaN;
        m.RPS_unobs = NaN;
        if has_Y0 && any(test(:))
            C = calib_ordered(P,D.Y0,test,nbin);
            m.logloss_unobs = C.CE;
            m.LIK_unobs = C.LIK;
            m.accuracy_unobs = C.acc;
            m.ECE_unobs = C.ECE_mean;
            Pt = reshape(P,[],k);
            Pt = Pt(test(:),:);
            y0 = D.Y0(test);
            F = cumsum(Pt,2);
            O = double((1:k) >= y0(:));
            m.RPS_unobs = mean(sum((F(:,1:k-1)-O(:,1:k-1)).^2,2))/(k-1);
        end
        m.MSE_unobs = NaN;

        m.cover = NaN;
        m.len = NaN;
        if ~any(isnan(r.ci))
            m.cover = double(r.ci(1) <= D.ATT && D.ATT <= r.ci(2));
            m.len = r.ci(2)-r.ci(1);
        end
        m.time = r.time;
        m.rank = r.rank;
        m.iter = NaN;
        if isfield(r,'iter')
            m.iter = r.iter;
        end
        met.(name) = m;
    end
end
