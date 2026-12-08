function [theta,c] = fe_oprobit(y,Aobs,offset,sigma,lambda,theta0,c0,maxit,tol)
%
% Ordered probit regression with an offset (fixed effects / covariates):
%   Y = k  iff  c_{k-1} < offset + Aobs*theta + e <= c_k,  e ~ N(0,sigma^2)
% by penalized maximum likelihood (ridge lambda/2*||theta||^2). Alternates
% Fisher scoring for theta and Newton's method for the thresholds
% (ord_thresholds). All thresholds are free (not penalized): they carry
% the overall level, while the ridge shrinks the fixed effects towards 0
% (the shift a_i + const, c_k + const is identified by the penalty).
% Fixing c_1 = 0 instead would put the level into the penalized unit
% effects, and the ridge would then distort the thresholds when units have
% few observations.
%
% Input:
%   y:       categories (n times 1), 1..K
%   Aobs:    design matrix of the observed cells (n times P)
%   offset:  offset (n times 1) [0]
%   sigma:   noise level [1]
%   lambda:  ridge penalty on theta [1e-2]
%   theta0:  initial theta [0]
%   c0:      initial thresholds (K-1 times 1) [from the marginal frequencies]
%   maxit:   maximum number of outer iterations [100]
%   tol:     tolerance on the relative change of the objective [1e-8]
%
% Output:
%   theta:   estimate (P times 1)
%   c:       thresholds (K-1 times 1)
%
    n = numel(y);
    P = size(Aobs,2);
    if nargin < 3 || isempty(offset), offset = zeros(n,1); end
    if nargin < 4 || isempty(sigma),  sigma = 1; end
    if nargin < 5 || isempty(lambda), lambda = 1e-2; end
    if nargin < 6 || isempty(theta0), theta0 = zeros(P,1); end
    if nargin < 7 || isempty(c0),     c0 = ord_init_thresholds(y,max(y),false); end
    if nargin < 8 || isempty(maxit),  maxit = 100; end
    if nargin < 9 || isempty(tol),    tol = 1e-8; end
    y = y(:);
    offset = offset(:);
    theta = theta0(:);
    c = c0(:);
    f_old = penll(y,Aobs,offset,theta,c,sigma,lambda);
    for it=1:maxit
        % theta step (Fisher scoring)
        [~,dm,w] = ord_loglik(y,offset+Aobs*theta,c,sigma);
        g = Aobs'*dm-lambda*theta;
        H = Aobs'*spdiags(w,0,n,n)*Aobs+lambda*speye(P);
        step = H\g;
        t = 1;
        f_new = penll(y,Aobs,offset,theta+t*step,c,sigma,lambda);
        while f_new < f_old && t > 1e-6
            t = t/2;
            f_new = penll(y,Aobs,offset,theta+t*step,c,sigma,lambda);
        end
        if f_new >= f_old
            theta = theta+t*step;
        else
            f_new = f_old;
        end
        % threshold step
        c = ord_thresholds(y,offset+Aobs*theta,c,sigma,false);
        f_new2 = penll(y,Aobs,offset,theta,c,sigma,lambda);
        if abs(f_new2-f_old) < tol*(1+abs(f_old))
            break;
        end
        f_old = f_new2;
    end
end

function f = penll(y,A,offset,th,c,sigma,lambda)
    f = sum(ord_loglik(y,offset+A*th,c,sigma))-lambda/2*(th'*th);
end
