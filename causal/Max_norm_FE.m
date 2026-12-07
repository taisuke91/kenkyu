function [L,theta,best_tau,info] = Max_norm_FE(Y,ind_omega,f,fprime,sigma,r,alpha,U0,V0,theta0,A,maxiters,tol,tauSeq,lambda,verbose)
%
% Max-norm 1-bit matrix completion with fixed effects and covariates for a
% given rank r (same algorithm and step-size search as Max_norm_modified):
%   M = U*V' + reshape(A*theta,p,q),
%   row norms ||U_i||^2 <= B, ||V_t||^2 <= B, B = alpha*sqrt(r)
%   (so ||U*V'||_max <= alpha*sqrt(r); theta is not constrained).
% Each epoch: projected gradient step for (U,V) with step tau/sqrt(epoch)
% (as in Max_norm_modified), and the majorization (MM) step for theta
%   theta <- theta - (1/Lip) (Aobs'*Aobs)^{-1} Aobs' grad,  Lip = 1/sigma^2,
% which decreases the objective in theta (the probit loss has curvature
% at most 1/sigma^2). tau is chosen from tauSeq by the objective value.
% With lambda > 0, lambda/2*||theta||^2 is added to the objective and the
% theta step becomes
%   theta <- theta - (1/Lip) (Aobs'*Aobs + (lambda/Lip) I)^{-1} (Aobs' grad + lambda*theta).
%
% Input:
%   Y:          binary matrix coded as +1/-1, unobserved entries = 0 (p times q)
%   ind_omega:  indicator vector of the observations (column-major)
%   f, fprime:  link function and its derivative
%   sigma:      noise level
%   r, alpha:   rank and scale of the max-norm constraint
%   U0, V0:     initial factors (p x (r+1), q x (r+1), as in MaxNorm_auto_modified)
%   theta0:     initial fixed effects / covariate coefficients
%   A:          design matrix of all cells (fe_design)
%   maxiters, tol, tauSeq: as in Max_norm_modified
%   lambda:     ridge penalty on theta [0]
%   verbose:    print one line per tau as in Max_norm_ordered_modified [true]
%
% Output:
%   L:          estimated interactive part U*V' (p times q)
%   theta:      estimated fixed effects / covariate coefficients
%   best_tau:   selected step size; info: struct with best_obj
%
    if nargin < 12 || isempty(maxiters), maxiters = 1000; end
    if nargin < 13 || isempty(tol),      tol = 1e-4; end
    if nargin < 14, tauSeq = []; end
    if nargin < 15 || isempty(lambda), lambda = 0; end
    if nargin < 16 || isempty(verbose), verbose = true; end
    [d1,d2] = size(Y);
    obs = ind_omega(:) > 0;
    y = Y(obs);
    d_obs = (1+y)/2;
    s = nnz(obs);
    B = alpha*sqrt(r)+eps;
    if isempty(tauSeq)
        tauSeq = linspace(0.05, min(5, max(d1,d2)), 20);
    end
    Aobs = A(obs,:);
    Lip = 1/sigma^2;
    solve = fe_lsq_solver(Aobs,max(lambda/Lip,1e-8));
    Fobj = @(mo,t) obj_1bit(d_obs,mo,f)+lambda/2*(t'*t);

    I = abs(Y);
    Yplus = (Y+I)/2;
    Yminus = I-Yplus;

    L = U0*V0';
    theta = theta0(:);
    best_tau = tauSeq(1);
    best_obj = inf;
    for count=1:numel(tauSeq)
        tau = tauSeq(count);
        U_last = U0;
        V_last = V0;
        th = theta0(:);
        M_est = U_last*V_last'+reshape(A*th,d1,d2);
        obj_last = Fobj(M_est(obs),th);
        for epoch=1:maxiters
            denom1 = max(f(M_est),1e-12);
            denom2 = max(f(-M_est),1e-12);
            G1 = (fprime(M_est)./denom1).*Yplus/s;
            G2 = (fprime(M_est)./denom2).*Yminus/s;
            G  = G2-G1;

            U1 = U_last-tau*G*V_last/sqrt(epoch);
            V1 = V_last-tau*G'*U_last/sqrt(epoch);
            U = proj(U1,B);
            V = proj(V1,B);
            th_new = th-(1/Lip)*solve(Aobs'*(s*G(obs))+lambda*th);
            M_new = U*V'+reshape(A*th_new,d1,d2);
            if any(~isfinite(M_new(:)))
                break;
            end
            obj_new = Fobj(M_new(obs),th_new);
            if ~isfinite(obj_new)
                break;
            end
            check = abs((obj_last-obj_new)/(abs(obj_last)+eps));
            M_est = M_new;
            U_last = U;
            V_last = V;
            th = th_new;
            obj_last = obj_new;
            if epoch > 10 && check < tol
                break;
            end
        end
        if verbose
            fprintf(' rank=%2d tau=%.3f  iters=%4d  obj=%.4f\n', r, tau, epoch, obj_last);
        end
        final_obj = Fobj(M_est(obs),th);
        if isfinite(final_obj) && final_obj < best_obj
            best_obj = final_obj;
            L = U_last*V_last';
            theta = th;
            best_tau = tau;
        end
    end
    info = struct('best_obj',best_obj);
end
