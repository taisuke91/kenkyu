function [L,theta] = fe_center_L(L,theta)
%
% Same as fe_center for a full matrix L (p times q): L is replaced by its
% double-centered version H*L*H and its row/column means are moved into
% the fixed effects of theta, so that L + A*theta is unchanged. The nuclear
% norm of L does not increase (H is a projection).
%
    [p,q] = size(L);
    rmean = mean(L,2);
    cmean = mean(L,1)';
    g = mean(L(:));
    L = L-rmean*ones(1,q)-ones(p,1)*cmean'+g;
    theta(1:p) = theta(1:p)+rmean-g+cmean(1);
    theta(p+(1:q-1)) = theta(p+(1:q-1))+cmean(2:q)-cmean(1);
end
