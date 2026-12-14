function [L, G, H] = oprobit_grad_hess(Y, M, theta)

theta = theta(:);
obs = ~isnan(Y);
y = Y(obs);
m = M(obs);
u = theta(y+1) - m;               % 区間の上端
l = theta(y)   - m;               % 区間の下端
P = probInterval(u, l, @normcdf);
ru = normpdf(u) ./ P;             % u = Inf なら 0
rl = normpdf(l) ./ P;             % l = -Inf なら 0
uru = u .* ru;  uru(isinf(u)) = 0;    % Inf*0 = NaN を避ける
lrl = l .* rl;  lrl(isinf(l)) = 0;

L = zeros(size(Y));
G = zeros(size(Y));
H = zeros(size(Y));
L(obs) = log(P);
G(obs) = rl - ru;
H(obs) = max((rl - ru).^2 - (lrl - uru), 0);
end
