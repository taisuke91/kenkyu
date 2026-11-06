function [pred_MMGN, Mhat_MMGN, rank_MMGN, theta] = MMGN_ordered(Y, k, ind_omega, sigma, max_rank)
% MMGN 順序版のラッパー。MaxNorm_ordered.m と同じ呼び出し方・同じ返り値の形にする。
%
% pred_MMGN : p×q×k の配列。pred_MMGN(i,j,c) = P(Y_ij = c)
% Mhat_MMGN : 推定した M（p×q）
% rank_MMGN : 選ばれたランク
% theta     : 推定した閾値 (k+1)×1

opts = [];
opts.rSeq = 1:max_rank;
X = Y;
X(isnan(Y)) = 0;
[p, q] = size(Y);

[U, V, rank_MMGN, theta] = MMGN_ordered_auto(X, k, ind_omega, sigma, opts);
Mhat_MMGN = U*V';

f = @(x) normcdf(x, 0, sigma);
pred_MMGN = zeros(p, q, k);
for i = 1:k
    pred_MMGN(:,:,i) = probInterval(theta(i+1) - Mhat_MMGN, theta(i) - Mhat_MMGN, f);
end
end
