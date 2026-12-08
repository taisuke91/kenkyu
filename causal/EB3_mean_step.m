function [B,MU] = EB3_mean_step(X,momM,SIGMA)
%
% M-step for the covariate-dependent prior mean of EB3 / EB3_ordered
% (the same formulas as in EB3.m):
%   unit covariates X (p x d):       MU = [1 X]*B, B = least squares of momM on [1 X]
%   time-varying covariates (p x q x d): MU = 1*mu' + sum_j gamma_j*X(:,:,j),
%       B = [mu; gamma] by generalized least squares given SIGMA
%   X = []:                          MU = 1*mu', mu = column means of momM (EB2)
%
% Input:
%   X:      covariates ([], p x d, or p x q x d)
%   momM:   posterior mean of M (p times q), averaged over the Gibbs draws
%   SIGMA:  current SIGMA (q times q; used only for time-varying covariates)
%
% Output:
%   B:   coefficients (see above);  MU: prior mean of the rows (p times q)
%
    [p,q] = size(momM);
    if isempty(X)
        B = mean(momM,1)';
        MU = ones(p,1)*B';
    elseif ndims(X) == 3
        d = size(X,3);
        Q = inv(SIGMA);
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
            for l=1:d
                H(q+j,q+l) = sum(sum(XjQ.*X(:,:,l)));
            end
        end
        B = (H+1e-8*eye(q+d))\g;
        MU = ones(p,1)*B(1:q)';
        for j=1:d
            MU = MU+B(q+j)*X(:,:,j);
        end
    else
        Xt = [ones(p,1) X];
        B = (Xt'*Xt)\(Xt'*momM);
        MU = Xt*B;
    end
end
