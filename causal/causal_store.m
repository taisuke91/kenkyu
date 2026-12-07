function R = causal_store(R,met,ip,mc,npar,nmc)
%
% Store the metrics of one replication into the result struct
%   R.(method).(metric)(ip,mc)
% (npar parameter values times nmc Monte Carlo replications).
%
    fields = {'ATT','ATT_err','KL_unobs','hellinger_unobs','logloss_unobs', ...
              'accuracy_unobs','ECE_unobs','MSE_unobs','cover','len','time','rank'};
    names = fieldnames(met);
    for k=1:numel(names)
        name = names{k};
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
