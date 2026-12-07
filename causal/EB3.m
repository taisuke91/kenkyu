function [B,SIGMA,pred_EB,cnt,MU] = EB3(Y,X,nmc,max_iter,EPS_B,EPS_SIGMA)
%
% Empirical Bayes 1-bit matrix completion with covariates.
% Same as EB2 except that the prior mean of the i-th row depends on the
% covariates:
%   unit covariates X (p x d):
%       m_i ~ N_q(B'*x_i, SIGMA),  x_i = [1; X(i,:)']   (B: (d+1) x q)
%       (time-varying coefficients; the M-step for B is least squares)
%   time-varying covariates X (p x q x d):
%       m_i ~ N_q(mu + X_i*gamma, SIGMA),  X_i = squeeze(X(i,:,:))  (q x d)
%       B = [mu; gamma]; the M-step for (mu, gamma) is generalized least
%       squares given the current SIGMA (ECM), then SIGMA is updated.
% With X = [] this reduces to EB2 (B = mu').
%
% Input:
%   Y:          binary (0-1) data matrix (p times q), unobserved entries = NaN
%   X:          covariates ([], p x d, or p x q x d)
%   nmc:        Monte Carlo sample size
%   max_iter:   maximum number of EM iterations
%   EPS_B:      tolerance for B
%   EPS_SIGMA:  tolerance for SIGMA
%
% Output:
%   B:          coefficients (see above)
%   SIGMA:      estimate of SIGMA (q times q)
%   pred_EB:    prediction of Y (p times q)
%   cnt:        number of iterations until convergence (scalar)
%   MU:         prior mean of the rows (p times q), used by EB_ATT_draws
%
    if nargin < 5
        EPS_B = 0;
    end
    if nargin < 6
        EPS_SIGMA = 0;
    end
    burnin = 0;
    p = size(Y,1);
    q = size(Y,2);
    timevar = ~isempty(X) && ndims(X) == 3;
    if timevar
        d = size(X,3);
        B = zeros(q+d,1);
    else
        Xt = [ones(p,1) X];
        XtX = Xt'*Xt;
        B = zeros(size(Xt,2),q);
    end
    MU = zeros(p,q);
    SIGMA = eye(q);
    pred_EB = zeros(p,q);

    % 連鎖の初期値は EM の前に 1 回だけ置き、EM の回をまたいで続ける
    % （EB2.m の Z = zeros, M = ones(p,1)*mu' と同じ。最初は MU = 0）
    Z = zeros(p,q);
    M = MU;

    for cnt=1:max_iter
        B_prev = B;
        SIGMA_prev = SIGMA;
        tmp = MU/SIGMA_prev;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;
        covM = (covM+covM')/2;
        pred_EB = zeros(p,q);
        momM = zeros(p,q);
        mom2 = zeros(q,q);
        for mc=1:burnin+nmc
            Z(Y==1) = trandnorm(M(Y==1), 1, 0, inf);
            Z(Y==0) = trandnorm(M(Y==0), 1, -inf, 0);
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);
            M = mvnrnd((tmp+Z)*covM,covM);
            if mc > burnin
                pred_EB = pred_EB+normcdf(M)/nmc;
                momM = momM+M/nmc;
                mom2 = mom2+M'*M/p/nmc;
            end
        end
        if timevar
            Q = inv(SIGMA_prev);
            Q = (Q+Q')/2;
            H = zeros(q+d,q+d);
            g = zeros(q+d,1);
            H(1:q,1:q) = p*Q;
            g(1:q) = Q*sum(momM,1)';
            for j=1:d
                XjQ = X(:,:,j)*Q;
                H(1:q,q+j) = sum(XjQ,1)';
                H(q+j,1:q) = H(1:q,q+j)';
                g(q+j) = sum(sum(XjQ.*momM));
                for k=1:d
                    H(q+j,q+k) = sum(sum(XjQ.*X(:,:,k)));
                end
            end
            B = (H+1e-8*eye(q+d))\g;
            MU = ones(p,1)*B(1:q)';
            for j=1:d
                MU = MU+B(q+j)*X(:,:,j);
            end
        else
            B = XtX\(Xt'*momM);
            MU = Xt*B;
        end
        SIGMA = mom2-(MU'*momM+momM'*MU-MU'*MU)/p;
        SIGMA = (SIGMA+SIGMA')/2;
        rel_B = norm(B-B_prev,'fro')/norm(B_prev,'fro');
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro');

        fprintf('iteration = %d\n', cnt);

        if rel_B < EPS_B
            disp('B update saturated');
            break;
        end
        if rel_SIGMA < EPS_SIGMA
            disp('SIGMA update saturated');
            break;
        end
    end
    pred_EB(pred_EB<0) = 0;
    pred_EB(pred_EB>1) = 1;
end
