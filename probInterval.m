function P = probInterval(u, l, f)
% P = f(u) - f(l) を桁落ちなしで計算する（f は 0 について対称な CDF）
P  = f(u) - f(l);
up = l > 0;                          % 両方とも上側の裾
P(up) = f(-l(up)) - f(-u(up));       % 1 - f(x) = f(-x) を使う
P = max(P, 1e-300);
end