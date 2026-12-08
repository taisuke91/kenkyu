function [U,V,theta,c,obj] = MMGN_FE_ordered_fit(Y,ind_omega,sigma,R,U0,V0,theta0,c0,A,maxiters,tol,alpha0,lambda)
%
% MMGN for the ordered probit model with fixed effects and covariates,
% given the rank R (ordinal version of MMGN_FE_probit; used by MMGN_FE_ordered):
%   M = U*V' + reshape(A*theta,p,q),
%   Y = k  iff  c_{k-1} < M + e <= c_k.
% The negative log-likelihood of each cell has curvature at most 1/sigma^2
% in M (as in the binary case), so the same majorization applies: the
% working response is x = sigma^2 * d ll / d m, and the Gauss-Newton step
% solves min || x - (dU*V' + U*dV' + A*dtheta) ||^2 on the observed cells
% by PCG, followed by backtracking. After each step the thresholds are
% updated by Newton's method (ord_thresholds, all free; see fe_oprobit) and U*V' is
% double-centered (fe_center).
%
% Input:
%   Y:          categories (p times q), 1..k, NaN = unobserved
%   ind_omega:  indicator vector of the cells used for fitting
%   sigma:      noise level;  R: rank
%   U0, V0:     initial factors;  theta0, c0: initial theta and thresholds c_1..c_{k-1}
%   A:          design matrix of all cells (fe_design)
%   maxiters [100], tol [1e-4], alpha0 [1], lambda [0]: as in MMGN_FE_probit
%
% Output:
%   U, V, theta, c:  estimates;  obj: objective values
%
    if nargin < 10 || isempty(maxiters), maxiters = 100; end
    if nargin < 11 || isempty(tol),      tol = 1e-4; end
    if nargin < 12 || isempty(alpha0),   alpha0 = 1; end
    if nargin < 13 || isempty(lambda),   lambda = 0; end
    [m,n] = size(Y);
    obs = ind_omega(:) > 0 & ~isnan(Y(:));
    omask = reshape(double(obs),m,n);
    y = Y(obs);
    Aobs = A(obs,:);
    Lc = 1/sigma^2;
    cr = lambda/Lc;
    c = c0(:);
    Fobj = @(mo,th,cc) -sum(ord_loglik(y,mo,cc,sigma))+lambda/2*(th'*th);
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
    obj_last = Fobj(mhat_last,theta,c);
    obj = nan(maxiters,1);
    for iter=1:maxiters
        % MM: working response on the observed cells
        [~,dm] = ord_loglik(y,mhat_last,c,sigma);
        x = dm/Lc;
        Xr = zeros(m,n);
        Xr(obs) = x;
        % GN: joint linear least squares in (dU, dV, dtheta)
        b = [reshape(Xr*V0,[],1); reshape(U0'*Xr,[],1); Aobs'*x-cr*theta];
        dg = [reshape(omask*(V0.^2),[],1); reshape((U0.^2)'*omask,[],1); dth+cr];
        dg(dg<=0) = 1;
        afun = @(v) gn_operator(v,U0,V0,A,omask,m,n,R,cr);
        [eta,~] = pcg(afun,b,1e-2,50,@(v) v./dg);
        dU = reshape(eta(1:m*R),[m,R]);
        dV = reshape(eta(m*R+1:m*R+n*R),[R,n])';
        dt = eta(m*R+n*R+1:end);

        % backtracking
        G = dU*V0'+U0*dV'+reshape(A*dt,m,n);
        dec = -sum(dm.*G(obs))+lambda*(theta'*dt);
        alpha = alpha0;
        U1 = U0+alpha*dU;
        V1 = V0+alpha*dV;
        th1 = theta+alpha*dt;
        Mhat = U1*V1'+reshape(A*th1,m,n);
        obj_new = Fobj(Mhat(obs),th1,c);
        nBacktrack = 0;
        while (obj_new > obj_last+beta*alpha*dec) && (nBacktrack <= 100)
            alpha = gamma*alpha;
            U1 = U0+alpha*dU;
            V1 = V0+alpha*dV;
            th1 = theta+alpha*dt;
            Mhat = U1*V1'+reshape(A*th1,m,n);
            obj_new = Fobj(Mhat(obs),th1,c);
            nBacktrack = nBacktrack+1;
        end
        if obj_new > obj_last
            break;
        end
        [U1,V1,th1] = fe_center(U1,V1,th1,m,n);
        c = ord_thresholds(y,Mhat(obs),c,sigma,false);
        obj_new = Fobj(Mhat(obs),th1,c);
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
