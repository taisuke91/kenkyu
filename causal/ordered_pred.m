function pred = ordered_pred(theta, Mhat, k)
% 全セルの予測確率 pred(i,t,c) = P(Y_it = c) = Phi(theta(c+1) - M_it) - Phi(theta(c) - M_it)
% M = +Inf なら P(Y = k) = 1、M = -Inf なら P(Y = 1) = 1、M = NaN なら NaN。
[p, q] = size(Mhat);
pred = zeros(p,q,k);
for c = 1:k
    Pc = probInterval(theta(c+1) - Mhat, theta(c) - Mhat, @normcdf);
    Pc(Pc <= 1e-300) = 0;          % probInterval の下限（1e-300）を 0 に戻す
    Pc(isinf(Mhat) & Mhat > 0) = (c == k);
    Pc(isinf(Mhat) & Mhat < 0) = (c == 1);
    Pc(isnan(Mhat)) = NaN;
    pred(:,:,c) = Pc;
end
end
