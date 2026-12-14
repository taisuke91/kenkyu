function [L, alpha, beta, U, V] = fe_double_center(L, alpha, beta, U, V)
% L の行平均を alpha に、列平均を beta に移す（M = L + alpha + beta' は変わらない）。
%   L <- L - (行平均) - (列平均) + (全体平均)
%   alpha <- alpha + (行平均) - (全体平均),  beta <- beta + (列平均)
% その後 beta_1 = 0 になるよう、beta から beta_1 を引いて alpha に足す。
% L = U*V' の形で持っている場合は U, V の列平均も引く（(U - 1*mean(U))(V - 1*mean(V))' が中心化した L）。
rm = mean(L, 2);
cm = mean(L, 1)';
g  = mean(L(:));
L = L - rm - cm' + g;
alpha = alpha + rm - g;
beta  = beta + cm;
s = beta(1);
beta  = beta - s;
alpha = alpha + s;
if nargin >= 5 && ~isempty(U)
    U = U - mean(U, 1);
    V = V - mean(V, 1);
end
end
