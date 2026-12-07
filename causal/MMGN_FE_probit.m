function [U,V,theta,obj] = MMGN_FE_probit(Y,ind_omega,sigma,R,U0,V0,theta0,A,maxiters,tol,alpha0,lambda)
%
% MMGN for 1-bit matrix completion with fixed effects and covariates
% (probit model), given the rank R of the interactive part:
%   M = U*V' + reshape(A*theta,p,q),  A = fe_design(...) (a_i + b_t + covariates)
% Same algorithm as MMGN_probit: the majorization (MM) step gives the
% working response x = (1/L) y.*f'(m)./f(y.*m) on the observed cells, and
% the Gauss-Newton step solves the linear least squares problem
%   min || x - (dU*V' + U*dV' + A*dtheta) ||_{F(Omega)}^2
% jointly in (dU, dV, dtheta) by PCG (theta enters linearly), followed by
% backtracking. After each step the row/column means of U*V' are moved
% into the fixed effects (fe_center), which does not change M.
% R = 0 gives the probit two-way fixed effects model (DiD_probit).
% With lambda > 0 the objective is the negative log-likelihood plus
% lambda/2*||theta||^2 (ridge shrinkage of the unit/time effects, which
% reduces the incidental parameter noise of a_i when q is small); the
% penalty enters the Gauss-Newton system as (lambda/L)*I in the theta block.
%
% Input:
%   Y:          binary matrix coded as +1/-1, unobserved entries = 0 (p times q)
%   ind_omega:  indicator vector of the observations (column-major)
%   sigma:      noise level
%   R:          rank of the interactive part
%   U0, V0:     initial factors (p times R, q times R)
%   theta0:     initial fixed effects / covariate coefficients
%   A:          design matrix of all cells (p*q times P), from fe_design
%   maxiters:   maximum number of iterations [100]
%   tol:        tolerance on the relative change of the objective [1e-4]
%   alpha0:     initial step size of the backtracking [1]
%   lambda:     ridge penalty on theta [0]
%
% Output:
%   U, V, theta:  estimates;  obj: objective values
%
    if nargin < 9 || isempty(maxiters), maxiters = 100; end
    if nargin < 10 || isempty(tol),     tol = 1e-4; end
    if nargin < 11 || isempty(alpha0),  alpha0 = 1; end
    if nargin < 12 || isempty(lambda),  lambda = 0; end
    [m,n] = size(Y);
    obs = ind_omega(:) > 0;
    omask = reshape(double(obs),m,n);
    y = Y(obs);
    d = (1+y)/2;
    Aobs = A(obs,:);
    f      = @(x) normcdf(x,0,sigma);
    fprime = @(x) normpdf(x,0,sigma);
    L = 1/sigma^2;
    c = lambda/L;
    Fobj = @(mo,th) obj_1bit(d,mo,f)+lambda/2*(th'*th);
    beta = 0.5;
    gamma = 0.9;
    dth = full(sum(Aobs.^2,1))';
    dth(dth==0) = 1;

    if R == 0
        U0 = zeros(m,0);
        V0 = zeros(n,0);
    end
    theta = theta0(:);
    [U0,V0,theta] = fe_center(U0,V0,theta,m,n);
    Mhat = U0*V0'+reshape(A*theta,m,n);
    mhat_last = Mhat(obs);
    obj_last = Fobj(mhat_last,theta);
    obj = nan(maxiters,1);
    U1 = U0;
    V1 = V0;
    for iter=1:maxiters
        % MM: working response on the observed cells
        x = (1/L)*y.*fprime(mhat_last)./f(y.*mhat_last);
        X = zeros(m,n);
        X(obs) = x;
        % GN: joint linear least squares in (dU, dV, dtheta)
        b = [reshape(X*V0,[],1); reshape(U0'*X,[],1); Aobs'*x-c*theta];
        dg = [reshape(omask*(V0.^2),[],1); reshape((U0.^2)'*omask,[],1); dth+c];
        dg(dg<=0) = 1;
        afun = @(v) gn_operator(v,U0,V0,A,omask,m,n,R,c);
        [eta,~] = pcg(afun,b,1e-2,50,@(v) v./dg);
        dU = reshape(eta(1:m*R),[m,R]);
        dV = reshape(eta(m*R+1:m*R+n*R),[R,n])';
        dt = eta(m*R+n*R+1:end);

        % backtracking (as in MMGN_probit)
        G = dU*V0'+U0*dV'+reshape(A*dt,m,n);
        dec = -L*sum(x.*G(obs))+lambda*(theta'*dt);
        alpha = alpha0;
        U1 = U0+alpha*dU;
        V1 = V0+alpha*dV;
        th1 = theta+alpha*dt;
        Mhat = U1*V1'+reshape(A*th1,m,n);
        obj_new = Fobj(Mhat(obs),th1);
        nBacktrack = 0;
        while (obj_new > obj_last+beta*alpha*dec) && (nBacktrack <= 100)
            alpha = gamma*alpha;
            U1 = U0+alpha*dU;
            V1 = V0+alpha*dV;
            th1 = theta+alpha*dt;
            Mhat = U1*V1'+reshape(A*th1,m,n);
            obj_new = Fobj(Mhat(obs),th1);
            nBacktrack = nBacktrack+1;
        end
        if obj_new > obj_last
            break;
        end
        [U1,V1,th1] = fe_center(U1,V1,th1,m,n);
        if lambda > 0
            obj_new = Fobj(Mhat(obs),th1);   % M is unchanged by centering
        end
        obj(iter) = obj_new;
        relchange = abs((obj_last-obj_new)/(obj_last+eps));
        U0 = U1;
        V0 = V1;
        theta = th1;
        mhat_last = Mhat(obs);
        obj_last = obj_new;
        if relchange < tol
            break;
        end
    end
    U = U0;
    V = V0;
    obj = obj(~isnan(obj));
end

function yy = gn_operator(v,U0,V0,A,omask,m,n,R,c)
% (J'J) v for the joint Gauss-Newton least squares problem
    X1 = reshape(v(1:m*R),[m,R]);
    X2 = reshape(v(m*R+1:m*R+n*R),[R,n]);
    t3 = v(m*R+n*R+1:end);
    AA = (X1*V0'+U0*X2+reshape(A*t3,m,n)).*omask;
    yy = [reshape(AA*V0,[],1); reshape(U0'*AA,[],1); A'*AA(:)+c*t3];
end
