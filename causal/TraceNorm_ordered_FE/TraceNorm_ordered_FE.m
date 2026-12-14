function [pred_Trace, Mhat_Trace, rank_Trace, theta, fe] = TraceNorm_ordered_FE(Y, k, ind_omega, sigma, max_rank)
% TraceNorm 順序版＋二元固定効果のラッパー。TraceNorm_ordered.m と同じ呼び出し方・同じ返り値の形にする。
%   Y_ij = c  <=>  theta(c) < L_ij + alpha_i + beta_j + Z_ij <= theta(c+1)
%   ||L||_* <= 5*sqrt(p*q*r)、固定効果は罰則なし、beta_1 = 0、theta(2) は固定
% ランク r は 0..max_rank から選ぶ（r = 0 は did_ordered と同じ）。
%
% Y : p×q（1..k、未観測は NaN。因果推論では処置セルを NaN にして渡す）
% pred_Trace : p×q×k の配列。pred_Trace(i,j,c) = P(Y_ij = c)
% Mhat_Trace : L + alpha + beta'（観測がすべて k / 1 の個体・時点は ±Inf、観測のない個体は NaN）
% rank_Trace : 選ばれたランク、theta : 閾値 (k+1)×1
% fe         : （省略可）alpha, beta, L, outs をまとめた構造体
% sigma ≠ 1 のときは、Z の標準偏差が 1 になる尺度で推定し、Mhat と theta を sigma 倍して返す。

options = struct();
options.iterations = 1e4;
options.stepMax    = 1e9;
options.stepMin    = 1e-4;
options.optTol     = 1e-3;
options.fTol       = 1e-6;
options.verbosity  = 0;
rSeq = 0:max_rank;
rate = 0.8;
alpha = 5;
seed = 2022;
X = Y;
X(isnan(Y)) = 0;
[Mhat, rank_Trace, theta, ~, outs, a, b, L] = TraceNorm_ordered_FE_auto(X, k, ind_omega, ...
    @(x) normcdf(x), @(x) normpdf(x), rSeq, rate, seed, alpha*ones(size(X)), options);
pred_Trace = ordered_pred(theta, Mhat, k);

Mhat_Trace = sigma*Mhat;
theta = sigma*theta;
fe = struct('alpha', sigma*a, 'beta', sigma*b, 'L', sigma*L, 'outs', outs);
end
