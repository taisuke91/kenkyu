function [pred_MaxNorm, Mhat_MaxNorm, rank_MaxNorm, theta, fe] = MaxNorm_ordered_FE(Y, k, ind_omega, max_rank)

opts = [];
opts.rSeq = 0:max_rank;
opts.alpha = 5;
X = Y;
X(isnan(Y)) = 0;
[Mhat_MaxNorm, rank_MaxNorm, theta, ~, outs, a, b, L] = MaxNorm_ordered_FE_auto_modified(X, k, ind_omega, ...
    @(x) normcdf(x), @(x) normpdf(x), opts);
pred_MaxNorm = ordered_pred(theta, Mhat_MaxNorm, k);

fe = struct('alpha', a, 'beta', b, 'L', L, 'outs', outs);
end
