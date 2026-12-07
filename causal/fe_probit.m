function theta = fe_probit(y,Aobs,offset,sigma,lambda,theta0,maxit,tol)
%
% Probit regression with an offset (fixed effects / covariate part):
%   Pr(y_k = 1) = Phi( (offset_k + Aobs(k,:)*theta) / sigma )
% by penalized maximum likelihood (Fisher scoring with backtracking and a
% small ridge penalty lambda/2*||theta||^2 for stability under separation).
%
% Input:
%   y:       binary (0-1) observations (n times 1)
%   Aobs:    design matrix of the observed cells (n times P, sparse)
%   offset:  offset (n times 1), e.g. the low-rank part L on the cells [0]
%   sigma:   noise level [1]
%   lambda:  ridge penalty [1e-2]
%   theta0:  initial value [0]
%   maxit:   maximum number of iterations [100]
%   tol:     tolerance on the relative change of the objective [1e-8]
%
% Output:
%   theta:   estimate (P times 1)
%
    n = numel(y);
    P = size(Aobs,2);
    if nargin < 3 || isempty(offset), offset = zeros(n,1); end
    if nargin < 4 || isempty(sigma),  sigma = 1; end
    if nargin < 5 || isempty(lambda), lambda = 1e-2; end
    if nargin < 6 || isempty(theta0), theta0 = zeros(P,1); end
    if nargin < 7 || isempty(maxit),  maxit = 100; end
    if nargin < 8 || isempty(tol),    tol = 1e-8; end
    y = y(:);
    offset = offset(:);
    theta = theta0(:);
    f_old = penloglik(theta,Aobs,y,offset,sigma,lambda);
    for it=1:maxit
        eta = (offset+Aobs*theta)/sigma;
        R1 = sqrt(2/pi)./erfcx(-eta/sqrt(2));  % phi(eta)/Phi(eta)
        R0 = sqrt(2/pi)./erfcx(eta/sqrt(2));   % phi(eta)/(1-Phi(eta))
        s = y.*R1-(1-y).*R0;
        w = R1.*R0;
        g = Aobs'*s/sigma-lambda*theta;
        H = Aobs'*spdiags(w,0,n,n)*Aobs/sigma^2+lambda*speye(P);
        step = H\g;
        t = 1;
        f_new = penloglik(theta+t*step,Aobs,y,offset,sigma,lambda);
        while f_new < f_old && t > 1e-6
            t = t/2;
            f_new = penloglik(theta+t*step,Aobs,y,offset,sigma,lambda);
        end
        if f_new < f_old
            break;
        end
        theta = theta+t*step;
        if abs(f_new-f_old) < tol*(1+abs(f_old))
            break;
        end
        f_old = f_new;
    end
end

function f = penloglik(th,A,y,offset,sigma,lambda)
    e = (offset+A*th)/sigma;
    f = sum(y.*logPhi(e)+(1-y).*logPhi(-e))-lambda/2*(th'*th);
end

function v = logPhi(x)
    v = zeros(size(x));
    k = x < 0;
    v(k) = log(0.5)+log(erfcx(-x(k)/sqrt(2)))-x(k).^2/2;
    v(~k) = log(0.5*erfc(-x(~k)/sqrt(2)));
end
