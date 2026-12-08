function [ll,dm,w,gl,gu] = ord_loglik(y,m,c,sigma)
%
% Ordered probit log-likelihood of each cell and its derivatives.
% Model: Y = k  iff  c_{k-1} < m + e <= c_k,  e ~ N(0,sigma^2),
%        c_0 = -Inf, c_K = +Inf, c_1 < ... < c_{K-1}.
%   ll = log( Phi((c_y - m)/sigma) - Phi((c_{y-1} - m)/sigma) )
% With K = 2 and c_1 = 0 this is the probit model of the binary methods
% (Y = 2 <-> Y = 1 in the 0-1 coding).
% All quantities are computed in log scale (stable in the tails).
%
% Input:
%   y:      categories (n times 1), integers 1..K
%   m:      latent index (n times 1)
%   c:      thresholds (K-1 times 1, increasing)
%   sigma:  noise level [1]
%
% Output:
%   ll:     log-likelihood of each cell (n times 1)
%   dm:     d ll / d m
%   w:      - d^2 ll / d m^2 (>= 0, at most 1/sigma^2)
%   gl:     d ll / d c_{y-1}   (0 if y = 1)
%   gu:     d ll / d c_y       (0 if y = K)
%
    if nargin < 4 || isempty(sigma)
        sigma = 1;
    end
    y = y(:);
    m = m(:);
    cc = [-Inf; c(:); Inf];
    a = (cc(y)-m)/sigma;
    b = (cc(y+1)-m)/sigma;
    ll = log_interval(a,b);
    lphi0 = -0.5*log(2*pi);
    pa = exp(lphi0-a.^2/2-ll);
    pa(isinf(a)) = 0;
    pb = exp(lphi0-b.^2/2-ll);
    pb(isinf(b)) = 0;
    dm = (pa-pb)/sigma;
    if nargout > 2
        ta = a.*pa;
        ta(isinf(a)) = 0;
        tb = b.*pb;
        tb(isinf(b)) = 0;
        w = ((pa-pb).^2-(ta-tb))/sigma^2;
        w = max(w,0);
        gl = -pa/sigma;
        gu = pb/sigma;
    end
end

function lp = log_interval(a,b)
% log( Phi(b) - Phi(a) ) for a < b
    lp = zeros(size(a));
    k1 = b <= 0;                    % lower tail
    if any(k1)
        lb = logPhi(b(k1));
        la = logPhi(a(k1));
        lp(k1) = lb+log1mexp(la-lb);
    end
    k2 = (a >= 0) & ~k1;            % upper tail: Q(a) - Q(b)
    if any(k2)
        la = logPhi(-a(k2));
        lb = logPhi(-b(k2));
        lp(k2) = la+log1mexp(lb-la);
    end
    k3 = ~k1 & ~k2;                 % a < 0 < b
    if any(k3)
        P = 1-0.5*erfc(-a(k3)/sqrt(2))-0.5*erfc(b(k3)/sqrt(2));
        lp(k3) = log(max(P,realmin));
    end
    lp = max(lp,-745);
end

function v = log1mexp(x)
% log(1 - exp(x)) for x <= 0
    v = zeros(size(x));
    k = x > -log(2);
    v(k) = log(-expm1(x(k)));
    v(~k) = log1p(-exp(x(~k)));
    v(x >= 0) = -745;
end

function v = logPhi(x)
    v = zeros(size(x));
    k = x < 0;
    v(k) = log(0.5)+log(erfcx(-x(k)/sqrt(2)))-x(k).^2/2;
    v(~k) = log(0.5*erfc(-x(~k)/sqrt(2)));
    v(isinf(x) & x < 0) = -Inf;
end
