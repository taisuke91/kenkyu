function A = fe_design(ii,tt,p,q,X)
%
% Sparse design matrix of the fixed effects / covariate part of the index
%   (A*theta)_k = a_i + b_t + (covariate term),   (i,t) = (ii(k), tt(k))
% Columns: [unit dummies (p), time dummies t=2..q (q-1), covariate columns]
% (b_1 = 0 for identification).
% Covariate term:
%   X = []         : none
%   X (p x d)      : unit covariates with time-varying coefficients
%                    X(i,:)*g_t, t=2..q (g_1 = 0)            -> d(q-1) columns
%   X (p x q x d)  : time-varying covariates with common coefficients
%                    sum_j X(i,t,j)*gamma_j                   -> d columns
%
% Input:
%   ii, tt:  row (unit) and column (period) indices of the cells
%   p, q:    number of units and periods
%   X:       covariates ([], p x d, or p x q x d)
%
% Output:
%   A:       sparse design matrix (n times number of parameters)
%
    ii = ii(:);
    tt = tt(:);
    n = numel(ii);
    k = find(tt >= 2); %時点が2以上の観測が、何番目の観測（Aの何行目）かを取り出したvector tt = [1;1;2;2] なら k = [3;4]
    I = [(1:n)'; k]; %例では I = [1;2;3;4; 3;4]
    J = [ii; p+tt(k)-1]; %例では J = [1;2;2;3; 4;4]
    V = [ones(n,1); ones(numel(k),1)];
    ncol = p+q-1; %個体 p 個と時点 q−1 個（b₁ は 0 に固定）
    if ~isempty(X)
        if ndims(X) == 3
            d = size(X,3);
            X2 = reshape(X,p*q,d);
            li = ii+(tt-1)*p;
            for j=1:d
                I = [I; (1:n)'];
                J = [J; (ncol+j)*ones(n,1)];
                V = [V; X2(li,j)];
            end
            ncol = ncol+d;
        else
            d = size(X,2);
            for j=1:d
                I = [I; k];
                J = [J; ncol+(tt(k)-2)*d+j];
                V = [V; X(ii(k),j)];
            end
            ncol = ncol+d*(q-1);
        end
    end
    A = sparse(I,J,V,n,ncol);
end
