function t = pava(t, delta)
% t(1) <= t(2) - delta <= t(3) - 2*delta <= ... を満たす点のうち、t にいちばん近い点
%（間隔 delta つきの単調回帰。Pool Adjacent Violators Algorithm）
if nargin < 2
    delta = 0;
end
n = numel(t);
shift = delta * (0:n-1)'; % 間隔の分を引いておくと、普通の単調回帰になる
v = t(:) - shift;
val = zeros(n,1); % かたまりごとの値（平均）
cnt = zeros(n,1); % かたまりごとの要素の数
m = 0; % かたまりの数
for i = 1:n
    m = m + 1;
    val(m) = v(i);
    cnt(m) = 1;
    % 直前のかたまりより小さければ、平均でまとめる（逆転がなくなるまで）
    while m > 1 && val(m-1) > val(m)
        val(m-1) = (cnt(m-1)*val(m-1) + cnt(m)*val(m)) / (cnt(m-1) + cnt(m));
        cnt(m-1) = cnt(m-1) + cnt(m);
        m = m - 1;
    end
end
t = repelem(val(1:m), cnt(1:m)) + shift; % かたまりの値を元の長さに戻し、間隔を足し戻す
end