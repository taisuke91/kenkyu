function [pred_MMGN, Mhat_MMGN, rank_MMGN, theta, fe] = MMGN_ordered_FE(Y, k, ind_omega, sigma, max_rank)
% MMGN 順序版＋二元固定効果のラッパー。MMGN_ordered.m と同じ呼び出し方・同じ返り値の形にする。
%   Y_ij = c  <=>  theta(c) < L_ij + alpha_i + beta_j + Z_ij <= theta(c+1)
%   L = U*V'（ランク r）、罰則なし、beta_1 = 0、theta(2) は固定
% ランク r は 0..max_rank から選ぶ（r = 0 は did_ordered と同じ）。
%
% Y : p×q（1..k、未観測は NaN。因果推論では処置セルを NaN にして渡す）
% pred_MMGN : p×q×k の配列。pred_MMGN(i,j,c) = P(Y_ij = c)
% Mhat_MMGN : 推定した M = L + alpha + beta'（p×q）。観測がすべて k / 1 の個体・時点は ±Inf、
%             観測のない個体は NaN（予測できない）
% rank_MMGN : 選ばれたランク
% theta     : 推定した閾値 (k+1)×1
% fe        : （省略可）alpha, beta, L, outs をまとめた構造体
%
% sigma ≠ 1 のときは、Z の標準偏差が 1 になる尺度で推定し、Mhat と theta を sigma 倍して返す
% （確率は尺度によらない）。

opts = [];
opts.rSeq = 0:max_rank;
X = Y;
X(isnan(Y)) = 0;

[U, V, rank_MMGN, theta, outs, alpha, beta] = MMGN_ordered_FE_auto(X, k, ind_omega, 1, opts);
L = U*V';
Mhat = L + alpha + beta';
pred_MMGN = ordered_pred(theta, Mhat, k);

Mhat_MMGN = sigma*Mhat;
theta = sigma*theta;
fe = struct('alpha', sigma*alpha, 'beta', sigma*beta, 'L', sigma*L, 'outs', outs);
end
