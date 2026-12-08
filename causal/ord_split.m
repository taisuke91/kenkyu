function [ind_train,ind_test] = ord_split(ind_omega,rate,seed)
%
% Training / test split of the observed entries, as in the *_auto
% functions of the comparison methods (rng(seed), randsample).
%
% Input:
%   ind_omega:  indicator vector of the observations (column-major)
%   rate:       fraction of the observations used for training
%   seed:       random seed
%
% Output:
%   ind_train, ind_test:  indicator vectors (column-major)
%
    rng(seed);
    omega = find(ind_omega);
    loc_train = randsample(omega, ceil(rate*length(omega)));
    loc_test = setdiff(omega, loc_train);
    ind_train = zeros(numel(ind_omega),1);
    ind_train(loc_train) = 1;
    ind_test = zeros(numel(ind_omega),1);
    ind_test(loc_test) = 1;
end
