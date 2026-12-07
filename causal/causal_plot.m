function causal_plot(R,parname,parvals,metric,names)
%
% Plot a metric against the varied parameter for each method.
%
% Input:
%   R:        result struct (from causal_store / saved results_*.mat)
%   parname:  name of the varied parameter (x-axis label)
%   parvals:  values of the parameter
%   metric:   'RMSE' (of the ATT), 'bias', or a field of R.(method),
%             e.g. 'KL_unobs', 'hellinger_unobs', 'cover', 'time' ['RMSE']
%   names:    cell array of methods to plot [all]
%
    if nargin < 4 || isempty(metric)
        metric = 'RMSE';
    end
    if nargin < 5 || isempty(names)
        names = fieldnames(R);
    end
    markers = {'o','s','^','d','v','>','<','p','h','x','+','*'};
    figure;
    hold on;
    for k=1:numel(names)
        s = R.(names{k});
        switch metric
            case 'RMSE'
                v = sqrt(rowmean(s.ATT_err.^2));
            case 'bias'
                v = rowmean(s.ATT_err);
            otherwise
                v = rowmean(s.(metric));
        end
        plot(parvals,v,['-' markers{mod(k-1,numel(markers))+1}],'LineWidth',1.5,'DisplayName',names{k});
    end
    hold off;
    xlabel(parname);
    ylabel(metric,'Interpreter','none');
    legend('show','Location','best','Interpreter','none');
    grid on;
end

function v = rowmean(A)
    v = zeros(size(A,1),1);
    for i=1:size(A,1)
        x = A(i,~isnan(A(i,:)));
        if isempty(x)
            v(i) = NaN;
        else
            v(i) = mean(x);
        end
    end
end
