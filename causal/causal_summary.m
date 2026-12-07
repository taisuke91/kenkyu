function T = causal_summary(R,parname,parvals)
%
% Print a summary table of the results stored by causal_store:
% for each parameter value and method,
%   bias = mean(ATT_hat - ATT), RMSE = sqrt(mean((ATT_hat - ATT)^2)),
%   KL / Hellinger / log loss / accuracy / ECE on the treated cells,
%   coverage and length of the 95% credible interval (EB), time.
% Means are taken over the replications that are not NaN.
%
% Output:
%   T:  numeric array (npar times nmethods times 10) of the printed values
%
    names = fieldnames(R);
    cols = {'bias','RMSE','KL','Hell','logloss','acc','ECE','cover','len','time'};
    npar = numel(parvals);
    T = nan(npar,numel(names),numel(cols));
    for ip=1:npar
        fprintf('\n===== %s = %g =====\n',parname,parvals(ip));
        fprintf('%-13s %8s %8s %8s %8s %8s %8s %8s %7s %7s %8s\n','method',cols{:});
        for k=1:numel(names)
            s = R.(names{k});
            e = s.ATT_err(ip,:);
            v = [nmean(e), sqrt(nmean(e.^2)), nmean(s.KL_unobs(ip,:)), ...
                 nmean(s.hellinger_unobs(ip,:)), nmean(s.logloss_unobs(ip,:)), ...
                 nmean(s.accuracy_unobs(ip,:)), nmean(s.ECE_unobs(ip,:)), ...
                 nmean(s.cover(ip,:)), nmean(s.len(ip,:)), nmean(s.time(ip,:))];
            T(ip,k,:) = v;
            fprintf('%-13s %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %8.4f %7.3f %7.3f %8.2f\n',names{k},v);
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
