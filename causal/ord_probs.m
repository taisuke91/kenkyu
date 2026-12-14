function P = ord_probs(M,c,sigma)
%
% Category probabilities of the ordered probit model
%   Pr(Y = k) = Phi((c_k - M)/sigma) - Phi((c_{k-1} - M)/sigma),  k = 1..K.
%
% Input:
%   M:      latent index (p times q)
%   c:      thresholds (K-1 times 1, increasing)
%   sigma:  noise level [1]
%
% Output:
%   P:      probabilities (p times q times K)
%
    if nargin < 3 || isempty(sigma)
        sigma = 1;
    end
    [p,q] = size(M);
    K = numel(c)+1;
    P = zeros(p,q,K);
    prev = zeros(p,q);
    for k=1:K-1
        cur = 0.5*erfc(-(c(k)-M)/sigma/sqrt(2));
        P(:,:,k) = max(cur-prev,0);
        prev = cur;
    end
    P(:,:,K) = max(1-prev,0);
end
