function [theta, alpha, beta, Mhat, pred_did] = did_ordered(Y, k)
% 順序変数の DiD（二元固定効果つきの順序プロビット、罰則なし）
%   Y_it = c  <=>  theta(c) < alpha_i + beta_t + Z_it <= theta(c+1),  Z_it ~ N(0,1)
% alpha（newton_alpha）→ beta（newton_beta、beta_1 = 0）→ theta（newton_theta、theta(2) は固定）
% を交互に 1 回ずつ更新し、alpha, beta, theta の相対変化がすべて tol 未満で止める。
%
% 罰則がないので、観測がすべて k / すべて 1 の個体・時点は最尤推定値が ±Inf になる
% （反復のたびに alpha が増え続け、相対変化が tol 未満にならない）。
% fe_separation で先に除いてから推定し、alpha, beta = +Inf / -Inf（観測なしは NaN）として戻す。
% 極限ではこうした個体・時点の尤度は 1 になり、残りのパラメータの推定に影響しない。
%
% Y        : p×q（1..k、未観測は NaN。因果推論では処置セルを NaN にして渡す）
% pred_did : p×q×k の配列。pred_did(i,t,c) = P(Y_it = c)
%            （alpha = ±Inf の個体は P(Y = k) = 1 / P(Y = 1) = 1、NaN の個体は NaN）
max_iters = 100;
tol = 1e-3;

% 最尤推定値が有限にならない個体・時点を除く
[rows, cols, alpha_fix, beta_fix] = fe_separation(Y, k);
Ys = Y(rows, cols);

p = size(Ys,1);
q = size(Ys,2);
omega = ~isnan(Ys);
y_omega = Ys(omega);
nobs = nnz(omega);
theta = zeros(k+1,1);
theta(1) = -inf;
theta(k+1) = inf;
cumfreq = cumsum(accumarray(y_omega,1,[k 1]))/nobs;   % 累積相対度数
theta(2:k) = norminv(cumfreq(1:k-1));
% 同じ値（または逆転）があれば、前の値より少し大きくする
delta = 1e-3;
for c = 3:k                      % theta(2) は基準、theta(3) から確認
    if theta(c) <= theta(c-1)
        theta(c) = theta(c-1) + delta;
    end
end
alpha = zeros(p,1);
beta = zeros(q,1);
for iter = 1:max_iters
    alpha_prev = alpha;
    beta_prev = beta;
    theta_prev = theta;
    alpha = newton_alpha(Ys, theta, alpha, beta);
    beta  = newton_beta(Ys, theta, alpha, beta);
    Ms    = alpha + beta';
    theta = newton_theta(y_omega, Ms(omega), theta, k, @normcdf, @normpdf, 1, 1, 2);

    rel_alpha = norm(alpha-alpha_prev)/max(norm(alpha_prev),1e-12);
    rel_beta  = norm(beta-beta_prev)/max(norm(beta_prev),1e-12);
    rel_theta = norm(theta(2:k)-theta_prev(2:k))/norm(theta_prev(2:k));
    if rel_alpha < tol && rel_beta < tol && rel_theta < tol
        break
    end
end

% 除いた個体・時点を ±Inf / NaN として戻す
alpha_all = alpha_fix;
alpha_all(rows) = alpha;
beta_all = beta_fix;
beta_all(cols) = beta;
alpha = alpha_all;
beta = beta_all;
Mhat = alpha + beta';
pred_did = ordered_pred(theta, Mhat, k);
end
