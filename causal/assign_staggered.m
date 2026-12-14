function W = assign_staggered(z,q,conf,frac_treated,T0,design)
%
% Staggered adoption with confounding.
%
% Unit i is treated with probability Phi(c0 + conf*z_i), where z is the
% standardized confounding score and c0 is chosen so that the expected
% fraction of treated units is frac_treated (exact when z ~ N(0,1)).
% A treated unit adopts at period T_i and stays treated: W(i,T_i:q) = 1.
%   design = 'staggered': T_i ~ Uniform{T0+1,...,q}
%   design = 'block':     T_i = T0+1 for all treated units
%
% Input:
%   z:            confounding score (p times 1)
%   q:            number of periods
%   conf:         strength of confounding (0 = random assignment)
%   frac_treated: expected fraction of treated units
%   T0:           number of pre-treatment periods (1 <= T0 < q)
%   design:       'staggered' or 'block'
%
% Output:
%   W:            treatment indicator (p times q)
%
    if nargin < 6
        design = 'staggered';
    end
    p = length(z);
    z = z(:);
    if std(z) > 0
        z = (z-mean(z))/std(z);
    end
    c0 = norminv(frac_treated)*sqrt(1+conf^2);
    ptreat = normcdf(c0+conf*z);
    is_treated = rand(p,1) < ptreat;
    W = zeros(p,q);
    for i=1:p
        if ~is_treated(i)
            continue
        end
        if strcmp(design,'block')
            Ti = T0+1;
        else
            Ti = T0+randi(q-T0);
        end
        W(i,Ti:q) = 1;
    end
end
