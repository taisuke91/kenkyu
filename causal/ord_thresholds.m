function c = ord_thresholds(y,m,c,sigma,fix1,maxit)
%
% Maximum likelihood update of the thresholds of the ordered probit model
% given the latent index m (Newton's method with the exact Hessian; the
% log-likelihood is concave in the thresholds). A tiny ridge keeps the
% thresholds finite when a category is empty.
%
% Input:
%   y:      categories (n times 1), 1..K
%   m:      latent index / offset (n times 1)
%   c:      current thresholds (K-1 times 1)
%   sigma:  noise level [1]
%   fix1:   true: c_1 is kept fixed (identification with fixed effects
%           or a free prior mean) [true]
%   maxit:  maximum number of Newton steps [20]
%
% Output:
%   c:      updated thresholds
%
    if nargin < 4 || isempty(sigma), sigma = 1; end
    if nargin < 5 || isempty(fix1),  fix1 = true; end
    if nargin < 6 || isempty(maxit), maxit = 20; end
    y = y(:);
    m = m(:);
    c = c(:);
    K = numel(c)+1;
    free = (1:K-1)';
    if fix1
        free = (2:K-1)';
    end
    if isempty(free)
        return;
    end
    rho = 1e-4;
    c_ref = c;
    f_old = obj(y,m,c,sigma,rho,c_ref);
    for it=1:maxit
        [~,~,~,gl,gu] = ord_loglik(y,m,c,sigma);
        [g,H] = grad_hess(y,m,c,sigma,gl,gu,K);
        g = g-rho*(c-c_ref);
        H = H-rho*eye(K-1);
        step = zeros(K-1,1);
        step(free) = -H(free,free)\g(free);
        t = 1;
        while true
            cn = c+t*step;
            if all(diff(cn) > 0)
                f_new = obj(y,m,cn,sigma,rho,c_ref);
                if f_new >= f_old
                    break;
                end
            end
            t = t/2;
            if t < 1e-8
                return;
            end
        end
        c = cn;
        if abs(f_new-f_old) < 1e-10*(1+abs(f_old))
            break;
        end
        f_old = f_new;
    end
end

function f = obj(y,m,c,sigma,rho,c_ref)
    f = sum(ord_loglik(y,m,c,sigma))-rho/2*sum((c-c_ref).^2);
end

function [g,H] = grad_hess(y,m,c,sigma,gl,gu,K)
    cc = [-Inf; c(:); Inf];
    a = (cc(y)-m)/sigma;
    b = (cc(y+1)-m)/sigma;
    pa = -gl*sigma;
    pb = gu*sigma;
    ta = a.*pa;
    ta(isinf(a)) = 0;
    tb = b.*pb;
    tb(isinf(b)) = 0;
    g = zeros(K-1,1);
    H = zeros(K-1,K-1);
    up = y < K;
    lo = y > 1;
    g = g+accumarray(y(up),gu(up),[K-1 1]);
    g = g+accumarray(y(lo)-1,gl(lo),[K-1 1]);
    hd = accumarray(y(up),-(tb(up)+pb(up).^2),[K-1 1]) ...
        +accumarray(y(lo)-1,ta(lo)-pa(lo).^2,[K-1 1]);
    H = H+diag(hd)/sigma^2;
    mid = up & lo;
    if any(mid)
        ho = accumarray(y(mid)-1,pa(mid).*pb(mid),[K-1 1])/sigma^2;
        for k=1:K-2
            H(k,k+1) = H(k,k+1)+ho(k);
            H(k+1,k) = H(k+1,k)+ho(k);
        end
    end
end
