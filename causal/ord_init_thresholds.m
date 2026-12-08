function c = ord_init_thresholds(y,K,fix1)
%
% Initial thresholds from the marginal frequencies of the categories:
%   c_k = Phi^{-1}( Pr(Y <= k) ),  k = 1..K-1,
% shifted so that c_1 = 0 when fix1 is true. Empty categories get a small
% positive gap so that the thresholds stay increasing.
%
% Input:
%   y:     observed categories (vector), 1..K (NaN ignored)
%   K:     number of categories
%   fix1:  shift so that c_1 = 0 [true]
%
% Output:
%   c:     thresholds (K-1 times 1)
%
    if nargin < 3 || isempty(fix1)
        fix1 = true;
    end
    y = y(~isnan(y));
    F = zeros(K-1,1);
    for k=1:K-1
        F(k) = mean(y <= k);
    end
    F = min(max(F,0.005),0.995);
    c = -sqrt(2)*erfcinv(2*F);
    for k=2:K-1
        c(k) = max(c(k),c(k-1)+0.05);
    end
    if fix1
        c = c-c(1);
    end
end
