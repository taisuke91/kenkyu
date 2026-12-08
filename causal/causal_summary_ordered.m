function T = causal_summary_ordered(R,parname,parvals)
%
% Print a summary table of the results stored by causal_store_ordered:
% for each parameter value and method,
%   bias = mean(ATT_hat - ATT), RMSE = sqrt(mean((ATT_hat - ATT)^2)),
%   cumATT = mean |error| of the cumulative ATTs,
%   KL / Hellinger / log loss / accuracy / ECE / RPS on the treated cells,
%   coverage and length of the credible interval (EB), time.
% Means are taken over the replications that are not NaN.
%
% Output:
%   T:  numeric array (npar times nmethods times 12) of the printed values
%
    names = fieldnames(R);
    cols = {'bias','RMSE','cumATT','KL','Hell','logloss','acc','ECE','RPS','cover','len','time'};
    src  = {'ATT_err','ATT_err','ATTcum_err','KL_unobs','hellinger_unobs','logloss_unobs', ...
            'accuracy_unobs','ECE_unobs','RPS_unobs','cover','len','time'};
    npar = numel(parvals);
    T = nan(npar,numel(names),numel(cols));
    for ip=1:npar
        fprintf('\n===== %s = %g =====\n',parname,parvals(ip));
        fprintf('%-13s',' method');
        fprintf(' %8s',cols{:});
        fprintf('\n');
        for j=1:numel(names)
            s = R.(names{j});
            v = nan(1,numel(cols));
            for c=1:numel(cols)
                x = s.(src{c})(ip,:);
                if strcmp(cols{c},'RMSE')
                    v(c) = sqrt(nmean(x.^2));
                else
                    v(c) = nmean(x);
                end
            end
            T(ip,j,:) = v;
            fprintf('%-13s',names{j});
            fprintf(' %8.4f',v);
            fprintf('\n');
        end
    end
end

function m = nmean(x)
    x = x(~isnan(x));
    if isempty(x)
        m = NaN;
    else
        m = mean(x);
    end
end
