function [Yobs,W,X,unit_ids,time_ids] = panel_from_long(A)
%
% Convert a long-format panel to matrices.
%
% Input:
%   A:  numeric matrix, one row per (unit, period):
%         A(:,1) unit id, A(:,2) period, A(:,3) binary outcome (0/1, NaN allowed),
%         A(:,4) treatment (0/1), A(:,5:end) covariates (optional)
%       Cells that are not in A are treated as unobserved.
%
% Output:
%   Yobs:     outcome matrix (units times periods), NaN = not observed
%   W:        treatment indicator (units times periods)
%   X:        covariates:
%               []          if there are no covariate columns
%               p x d       if every covariate is constant within each unit
%               p x q x d   otherwise (time-varying covariates; cells that are
%                           not in A are filled with the unit mean)
%   unit_ids: sorted unit ids (row labels)
%   time_ids: sorted periods (column labels)
%
    [unit_ids,~,ui] = unique(A(:,1));
    [time_ids,~,ti] = unique(A(:,2));
    p = numel(unit_ids);
    q = numel(time_ids);
    idx = sub2ind([p q],ui,ti);
    Yobs = nan(p,q);
    Yobs(idx) = A(:,3);
    W = zeros(p,q);
    W(idx) = A(:,4);
    X = [];
    if size(A,2) <= 4
        return;
    end
    d = size(A,2)-4;
    X3 = nan(p,q,d);
    constant = true;
    for j=1:d
        Xj = nan(p,q);
        Xj(idx) = A(:,4+j);
        for i=1:p
            v = Xj(i,~isnan(Xj(i,:)));
            if ~isempty(v)
                if max(v)-min(v) > 1e-12
                    constant = false;
                end
                Xj(i,isnan(Xj(i,:))) = mean(v);
            end
        end
        Xj(isnan(Xj)) = 0;
        X3(:,:,j) = Xj;
    end
    if constant
        X = reshape(X3(:,1,:),p,d);
    else
        X = X3;
    end
end
