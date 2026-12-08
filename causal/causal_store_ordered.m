function R = causal_store_ordered(R,met,ip,mc,npar,nmc)
%
% Store the metrics of one replication (causal_metrics_ordered) into
%   R.(method).(metric)(ip,mc)
% (npar parameter values times nmc Monte Carlo replications), as
% causal_store does. The result can be given to export_causal_results.
%
    fields = {'ATT','ATT_err','ATTcum_err','KL_unobs','hellinger_unobs', ...
              'logloss_unobs','LIK_unobs','accuracy_unobs','ECE_unobs', ...
              'RPS_unobs','MSE_unobs','cover','len','time','rank','iter'};
    names = fieldnames(met);
    for j=1:numel(names)
        name = names{j};
        if ~isfield(R,name)
            R.(name) = struct();
            for f=1:numel(fields)
                R.(name).(fields{f}) = nan(npar,nmc);
            end
        end
        for f=1:numel(fields)
            R.(name).(fields{f})(ip,mc) = met.(name).(fields{f});
        end
    end
end
