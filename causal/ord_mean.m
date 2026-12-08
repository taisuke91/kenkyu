function E = ord_mean(P)
%
% Expected category E[Y] = sum_k k*Pr(Y = k) from category probabilities.
%
% Input:
%   P:  probabilities (p times q times K)
%
% Output:
%   E:  expected category (p times q)
%
    K = size(P,3);
    E = zeros(size(P,1),size(P,2));
    for k=1:K
        E = E+k*P(:,:,k);
    end
end
