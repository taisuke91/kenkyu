function theta = ordered_theta_init(y, k)
% 閾値の初期値：累積相対度数の正規分位点（同じ値・逆転は少しずらす）
% y : 観測値（1..k の列ベクトル）
theta = zeros(k+1,1);
theta(1) = -inf;
theta(k+1) = inf;
cumfreq = cumsum(accumarray(y(:),1,[k 1]))/numel(y);   % 累積相対度数
theta(2:k) = norminv(cumfreq(1:k-1));
delta = 1e-3;
for c = 3:k                      % theta(2) は基準、theta(3) から確認
    if theta(c) <= theta(c-1)
        theta(c) = theta(c-1) + delta;
    end
end
end
