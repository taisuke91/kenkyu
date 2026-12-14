function beta = newton_beta(Y, theta, alpha, beta)

[L, G, H] = oprobit_grad_hess(Y, alpha + beta', theta);
F = -sum(L(:));
g = -sum(G, 1)'; %行で足し算、時間ごとの和を出す
d = -g ./ sum(H, 1)';
d(~isfinite(d)) = 0;
d = max(min(d, 5), -5);
d(1) = 0; % beta_1 = 0 のまま
slope = g' * d;
if slope >= 0
    return
end
s = 1;
while s > 1e-10
    cand = beta + s*d;
    L = oprobit_grad_hess(Y, alpha + cand', theta);
    if -sum(L(:)) <= F + 1e-4 * s * slope    % Armijo の条件
        beta = cand;
        return
    end
    s = s/2;
end
end
