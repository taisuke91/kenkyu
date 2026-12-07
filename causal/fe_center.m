function [U,V,theta] = fe_center(U,V,theta,p,q)
%
% Move the row and column means of the low-rank part U*V' into the fixed
% effects (a_i, b_t) of theta, and double-center U*V'. The index
% U*V' + A*theta is unchanged; afterwards U*V' has zero row and column
% means, i.e. it contains only the interaction (identification of the
% decomposition L + a_i + b_t). See fe_center_L for a full matrix L.
%
% Input / Output:
%   U, V:   factors (p times r, q times r); nothing is done if r = 0
%   theta:  parameters of fe_design (first p: a_i, next q-1: b_2..b_q)
%
    if size(U,2) == 0
        return;
    end
    mu = mean(U,1);
    mv = mean(V,1);
    rmean = U*mv';
    cmean = V*mu';
    g = mu*mv';
    U = U-ones(p,1)*mu;
    V = V-ones(q,1)*mv;
    theta(1:p) = theta(1:p)+rmean-g+cmean(1);
    theta(p+(1:q-1)) = theta(p+(1:q-1))+cmean(2:q)-cmean(1);
end
