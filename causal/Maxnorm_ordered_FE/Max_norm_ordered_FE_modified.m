function [L_hat, theta_hat, alpha_hat, beta_hat, relerr, niterations, best_tau, info] = ...
    Max_norm_ordered_FE_modified(Y, k, ind_omega, theta, f, fprime, r, alpha, U0, V0, a0, b0, M, varargin)

params = inputParser;
params.addParameter('tol', 1e-4, @isscalar);
params.addParameter('maxiters', 1e1, @(x) isscalar(x) && x > 0);
params.addParameter('stopping', 'objective', @(x) ischar(x) || isstring(x));
params.addParameter('tauSeq', [], @(x) isempty(x) || isvector(x));
params.parse(varargin{:});

tol = params.Results.tol;
maxiters = params.Results.maxiters;
stopping = params.Results.stopping;
tauSeq = params.Results.tauSeq;

[d1, d2] = size(Y);
Yn = nan(d1, d2);
Yn(ind_omega > 0) = Y(ind_omega > 0);
[rows, cols, alpha_fix, beta_fix] = fe_separation(Yn, k);
Ys = Yn(rows, cols);
obs = ~isnan(Ys);
y = Ys(obs);
s = nnz(obs);

B = alpha * sqrt(r) + eps;         % U, V の各行の 2 乗ノルムの上限

if isempty(tauSeq)
    tauSeq = linspace(0.05, min(5, max(d1,d2)), 20);   % ステップ幅
end
T = numel(tauSeq);

relerr = nan(1, T);
niterations = zeros(1, T);

U_best = U0(rows, :);
V_best = V0(cols, :);
a_best = a0(rows);  a_best(~isfinite(a_best)) = 0;
b_best = b0(cols);  b_best(~isfinite(b_best)) = 0;
b_best = b_best - b_best(1);
theta_hat = theta;
best_tau = tauSeq(1);
best_obj = inf;
best_relchg = inf;
L_s = U_best*V_best';

for count = 1:T
    tau = tauSeq(count);
    U_last = U_best;  V_last = V_best;
    a = a_best;  b = b_best;
    theta_est = theta_hat;
    obj_last = negloglik(Ys, U_last*V_last' + a + b', theta_est);
    last_relchg = inf;

    for epoch = 1:maxiters
        %U, V の勾配（元と同じ G = -dlogP/dM / s）と射影
        [~, Gm] = oprobit_grad_hess(Ys, U_last*V_last' + a + b', theta_est);
        G = -Gm / s;
        U1 = U_last - tau * G  * V_last / sqrt(epoch);
        V1 = V_last - tau * G' * U_last / sqrt(epoch);
        U = proj(U1, B);
        V = proj(V1, B);
        L_new = U * V';
        if any(~isfinite(L_new(:)))
            break;
        end
        % a, b をニュートン法で 1 回ずつ
        a = newton_alpha(Ys, theta_est, a, b, L_new);
        b = newton_beta(Ys, theta_est, a, b, L_new);
        % theta をニュートン法で 1 回（theta(2) は固定）
        M_new = L_new + a + b';
        [theta_new, obj_new] = newton_theta(y, M_new(obs), theta_est, k, f, fprime, 1, 1, 2);

        if strcmp(stopping, 'objective')
            check_obj = abs((obj_last - obj_new) / (abs(obj_last) + eps));
        else
            M_old = U_last*V_last';
            check_obj = norm(M_old - L_new, 'fro')^2 / max(norm(M_old,'fro')^2, eps);
        end
        last_relchg = check_obj;
        U_last = U;
        V_last = V;
        theta_est = theta_new;
        obj_last = obj_new;
        if epoch > 10 && check_obj < tol
            break;
        end
    end
    niterations(count) = epoch;
    fprintf(' rank=%2d tau=%.3f  iters=%4d  obj=%.4f  theta=%s\n', ...
            r, tau, epoch, obj_last, mat2str(theta_est(2:k)', 3));

    % choose tau by observed objective
    final_obj = negloglik(Ys, U_last*V_last' + a + b', theta_est);
    if isfinite(final_obj) && final_obj < best_obj
        best_obj = final_obj;
        best_relchg = last_relchg;
        L_s = U_last*V_last';
        theta_hat = theta_est;
        best_tau = tau;
        U_best = U_last;  V_best = V_last;
        a_best = a;  b_best = b;
    end
end

L_hat = zeros(d1, d2);
L_hat(rows, cols) = L_s;
alpha_hat = alpha_fix;
alpha_hat(rows) = a_best;
beta_hat = beta_fix;
beta_hat(cols) = b_best;
info = struct();
info.best_obj = best_obj;
info.best_relchg = best_relchg;
end


function F = negloglik(Y, M, theta)
ll = oprobit_grad_hess(Y, M, theta);
F = -sum(ll(:));
end
