function [Wm, mask, info] = mask_near_treatment(Yobs,W,type,frac)
%
% Hide some observed Y(0) cells close to the treated cells Y(1), so that the
% methods can be evaluated on cells whose Y(0) is actually observed.
% The hidden cells are added to the treatment indicator (Wm = W | mask), so
% causal_methods_ordered sets them to NaN and predicts P(Y(0)=c) there.
% Wm stays a staggered adoption pattern (once 1, always 1).
%
%   'pre'      for every treated unit (adoption at T_i = first period with
%              W=1), the last h_i pre-treatment periods, T_i-h_i,...,T_i-1,
%              are hidden: h_i = min(ceil(frac*(T_i-1)), T_i-2), i.e. the
%              fraction frac of its pre-treatment periods that are closest
%              to the treatment (at least one pre period stays observed).
%              Units with only one pre-treatment period are not used.
%   'placebo'  the fraction frac of the never-treated units is chosen at
%              random and gets a fake adoption time, drawn from the adoption
%              times of the treated units; their periods from then on are
%              hidden (same timing as the real Y(1) cells).
%
% Input:
%   Yobs:  observed categories (p x q), NaN = unobserved
%   W:     treatment indicator (p x q)
%   type:  'pre' | 'placebo'
%   frac:  fraction (0 < frac <= 1)
%
% Output:
%   Wm:    treatment indicator used for the estimation (p x q)
%   mask:  hidden cells (logical p x q; only cells with observed Y count
%          for the evaluation: mask & ~isnan(Yobs))
%   info:  struct with type, frac, n_units (units with hidden cells),
%          n_cells (hidden cells with observed Y)
%
    [p,q] = size(W);
    W = (W == 1);
    mask = false(p,q);
    Tadopt = nan(p,1);
    for i=1:p
        t = find(W(i,:),1,'first');
        if ~isempty(t)
            Tadopt(i) = t;
        end
    end
    switch type
        case 'pre'
            for i=find(~isnan(Tadopt))'
                npre = Tadopt(i)-1;
                h = min(ceil(frac*npre), npre-1);
                if h >= 1
                    mask(i,Tadopt(i)-h:Tadopt(i)-1) = true;
                end
            end
        case 'placebo'
            ctrl = find(isnan(Tadopt));
            nf = round(frac*numel(ctrl));
            fake = ctrl(randperm(numel(ctrl),nf));
            Ts = Tadopt(~isnan(Tadopt));
            for i=fake(:)'
                if isempty(Ts)
                    Ti = floor(q/2)+randi(q-floor(q/2));
                else
                    Ti = Ts(randi(numel(Ts)));
                end
                mask(i,Ti:q) = true;
            end
        otherwise
            error('mask_near_treatment: type must be ''pre'' or ''placebo''');
    end
    Wm = double(W | mask);
    info = struct();
    info.type = type;
    info.frac = frac;
    info.n_units = nnz(any(mask,2));
    info.n_cells = nnz(mask & ~isnan(Yobs));
    if info.n_cells == 0
        error(['mask_near_treatment: no cell was hidden. With ''pre'', the treated ' ...
               'units need at least 2 pre-treatment periods (use ''placebo'' otherwise).']);
    end
end
