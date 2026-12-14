function J = ord_joint(a,b,k)
%
% Joint (cross) count table of two ordinal variables with categories 1..k.
%   J(c,d) = sum over cells i of A(i,c) * B(i,d)
% where A, B are the one-hot codings of the categories, or predicted
% category probabilities. Examples
%   ord_joint(y0, y1, k)       true transitions Y(0)=c -> Y(1)=d (counts)
%   ord_joint(P0hat, y1, k)    transitions implied by the predicted P(Y(0)=c)
%                              (expected counts, "soft")
%   ord_joint(y0, P0hat, k)    actual Y(0) (rows) x predicted Y(0) (columns)
%
% Input:
%   a, b:  column vector of categories (n x 1, values 1..k, NaN = skip), or
%          matrix of probabilities (n x k; negative values are set to 0 and
%          each row is renormalized, as in causal_metrics_ordered)
%   k:     number of categories
%
% Output:
%   J:     k x k table. Cells where a or b is NaN are not counted.
%
    A = to_prob(a,k);
    B = to_prob(b,k);
    if size(A,1) ~= size(B,1)
        error('ord_joint: a and b must have the same number of cells');
    end
    ok = all(isfinite(A),2) & all(isfinite(B),2);
    J = A(ok,:)'*B(ok,:);
end

function P = to_prob(a,k)
    if isvector(a) && size(a,2) == 1 && ~(k == 1)
        n = numel(a);
        P = nan(n,k);
        good = ~isnan(a);
        P(good,:) = 0;
        idx = find(good);
        P(sub2ind([n k], idx, a(good))) = 1;
    elseif size(a,2) == k
        P = max(a,0);
        s = sum(P,2);
        P = P./s;                      % s = 0 または NaN の行は NaN になり数えない
    else
        error('ord_joint: give a column vector of categories or an n x k matrix');
    end
end
