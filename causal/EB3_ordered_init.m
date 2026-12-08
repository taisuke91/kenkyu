function [theta,MU,SIGMA,B] = EB3_ordered_init(Y,X,k,cells)
%
% Initial values of EB3_ordered / EB3_ordered_auto, the same as in
% EB2_ordered / EB2_ordered_auto: thresholds from the cumulative
% frequencies, shifted so that theta(2) = 0 and scaled so that
% theta(3) = 1; mu = -s*a; SIGMA = (s^2-1)*I if s > 1, else I.
% The covariate coefficients start at 0.
%
% Input:
%   Y, X, k:  as in EB3_ordered
%   cells:    linear indices of the cells used for the frequencies [all observed]
%
    [p,q] = size(Y);
    if nargin < 4 || isempty(cells)
        cells = find(~isnan(Y));
    end
    y = Y(cells);
    theta = zeros(k+1,1);
    theta(1) = -inf;
    theta(k+1) = inf;
    cumfreq = cumsum(accumarray(y(:),1,[k 1]))/numel(y);
    theta(2:k) = norminv(cumfreq(1:k-1));
    delta = 1e-3;
    for c = 3:k
        if theta(c) <= theta(c-1)
            theta(c) = theta(c-1) + delta;
        end
    end
    a = theta(2);
    theta = theta - theta(2);
    s = 1;
    if k >= 3
        s = 1/(theta(3));
    end
    mu = -s*a*ones(q,1);
    theta = s*theta;
    SIGMA = eye(q);
    if s > 1
        SIGMA = (s^2-1)*eye(q);
    end
    MU = ones(p,1)*mu';
    if isempty(X)
        B = mu;
    elseif ndims(X) == 3
        B = [mu; zeros(size(X,3),1)];
    else
        B = [mu'; zeros(size(X,2),q)];
    end
end
