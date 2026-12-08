function [pred,Efit] = cum_linear_ordered(Y,k,method,X)
%
% Linear (squared-loss) imputation for ordinal outcomes through the
% cumulative indicators 1{Y >= c}, c = 2..k (used for DiD, DiDX and MCNNM
% in causal_methods_ordered):
%   method = 'DiD':   DiD_impute (two-way fixed effects [+ covariates])
%   method = 'MCNNM': MCNNM (nuclear norm + fixed effects)
% Since Y = 1 + sum_c 1{Y >= c}, the sum of the unclipped fits is the
% linear imputation of the category itself (for DiD exactly the two-way
% fixed effects regression of Y), and it is used for the ATT. The
% probabilities are obtained from the clipped cumulative fits, made
% monotone in c.
%
% Input:
%   Y:       categories (p times q), 1..k, NaN = not used
%   k:       number of categories
%   method:  'DiD' | 'MCNNM'
%   X:       covariates for 'DiD' ([], p x d, or p x q x d)
%
% Output:
%   pred:  category probabilities (p times q times k)
%   Efit:  imputed expected category without clipping (p times q)
%
    if nargin < 4
        X = [];
    end
    [p,q] = size(Y);
    S = zeros(p,q,k);           % S(:,:,c) = Pr(Y >= c)
    S(:,:,1) = 1;
    Efit = ones(p,q);
    for c=2:k
        Yc = double(Y >= c);
        Yc(isnan(Y)) = NaN;
        switch method
            case 'DiD'
                [pc,fc] = DiD_impute(Yc,X);
            case 'MCNNM'
                [pc,fc] = MCNNM(Yc);
            otherwise
                error('cum_linear_ordered: unknown method %s',method);
        end
        S(:,:,c) = min(pc,S(:,:,c-1));
        Efit = Efit+fc;
    end
    pred = zeros(p,q,k);
    for c=1:k-1
        pred(:,:,c) = S(:,:,c)-S(:,:,c+1);
    end
    pred(:,:,k) = S(:,:,k);
end
