function Wpl = placebo_assign(W,k)
%
% Placebo (fake) treatment for validating the methods on real data.
% For every unit treated at period T_i (first period with W=1), the
% k periods before adoption, max(2,T_i-k),...,T_i-1, are marked as placebo
% treated. These cells are actually untreated, so the true effect is 0 and
% their observed outcomes can be used to evaluate the predictions of Y(0).
% If there is no treated unit, a random staggered placebo assignment
% (30% of the units, adoption in the second half of the periods) is used.
%
% Input:
%   W:    actual treatment indicator (p times q)
%   k:    number of pre-treatment periods used for the placebo
%
% Output:
%   Wpl:  placebo treatment indicator (p times q)
%
    [p,q] = size(W);
    Wpl = zeros(p,q);
    if ~any(W(:)==1)
        Wpl = assign_staggered(randn(p,1),q,0,0.3,floor(q/2),'staggered');
        return;
    end
    for i=1:p
        Ti = find(W(i,:)==1,1,'first');
        if isempty(Ti) || Ti <= 2
            continue
        end
        Wpl(i,max(2,Ti-k):Ti-1) = 1;
    end
end
