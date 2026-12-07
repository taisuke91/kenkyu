function [Yobs,W,D] = semisyn_assign(Y0,conf,conf_on,frac_treated,T0,design,delta)
%
% Semi-synthetic causal data from a real binary matrix.
% The real data are used as the control outcomes Y(0); a confounded
% staggered treatment W is assigned and a known effect is injected:
%   Y1_it = max( Y0_it, Bernoulli(delta) )   on the treated observed cells
% so that the true (sample) ATT = mean(Y1 - Y0) over the treated cells is
% known. delta = 0 gives a placebo study (true ATT = 0).
%
% Input:
%   Y0:           real binary matrix (p times q), NaN = not observed
%   conf:         strength of confounding (0 = random assignment)
%   conf_on:      'factor': score = leading left singular vector of the
%                           row-centered data (interactive confounding)
%                 'level':  score = row mean of the observed entries
%   frac_treated: expected fraction of treated rows
%   T0:           adoption happens in columns T0+1,...,q
%   design:       'staggered' or 'block'
%   delta:        injected effect (probability that a 0 becomes 1)
%
% Output:
%   Yobs:   observed matrix given to causal_methods (p times q)
%   W:      treatment indicator (p times q)
%   D:      truth for causal_metrics (treated, ATT, Y0, Yobs)
%
    [p,q] = size(Y0);
    obs0 = ~isnan(Y0);
    Yz = Y0;
    Yz(~obs0) = 0;
    rowmean = sum(Yz,2)./max(sum(obs0,2),1);
    switch conf_on
        case 'level'
            z = rowmean;
        case 'factor'
            Yc = Y0-rowmean*ones(1,q);
            Yc(~obs0) = 0;
            [U,~,~] = svd(Yc,'econ');
            z = U(:,1);
            if corr_sign(z,rowmean) < 0
                z = -z;
            end
        otherwise
            error('semisyn_assign: unknown conf_on');
    end
    W = assign_staggered(z,q,conf,frac_treated,T0,design);

    treated = (W==1) & obs0;
    Y1 = Y0;
    Bn = rand(p,q) < delta;
    Y1(treated) = max(Y0(treated),Bn(treated));
    Yobs = Y0;
    Yobs(W==1) = Y1(W==1);

    D = struct();
    D.treated = treated;
    D.ATT = mean(Y1(treated)-Y0(treated));
    D.Y0 = Y0;
    D.Yobs = Yobs;
end

function s = corr_sign(a,b)
    a = a-mean(a);
    b = b-mean(b);
    s = sign(a'*b);
end
