function [rows, cols, alpha_fix, beta_fix] = fe_separation(Y, k)
% 罰則なしの固定効果つき順序プロビットで、最尤推定値が有限にならない個体・時点を見つける。
%   観測がすべて k   → alpha_i = +Inf（予測は P(Y = k) = 1）
%   観測がすべて 1   → alpha_i = -Inf（予測は P(Y = 1) = 1）
%   観測が 1 つもない → alpha_i = NaN （識別できない）
% 時点（beta_t）も同じ。除くと別の個体・時点が新たに該当することがあるので、
% 該当がなくなるまで繰り返す。極限ではこうした個体・時点の尤度は 1 になり、
% 残りのパラメータの推定に影響しない。
%
% Y : p×q（1..k、未観測は NaN）
% rows, cols : 推定に使う個体・時点（論理ベクトル）
% alpha_fix, beta_fix : 除いた個体・時点の値（+Inf / -Inf / NaN）。推定するものは 0

[p, q] = size(Y);
alpha_fix = zeros(p,1);
beta_fix  = zeros(q,1);
rows = true(p,1);
cols = true(q,1);
changed = true;
while changed
    changed = false;
    [v, drop] = check_rows(Y(rows, cols), k);        % 個体（行）
    if any(drop)
        idx = find(rows);
        alpha_fix(idx(drop)) = v(drop);
        rows(idx(drop)) = false;
        changed = true;
    end
    [v, drop] = check_rows(Y(rows, cols)', k);       % 時点（列）
    if any(drop)
        idx = find(cols);
        beta_fix(idx(drop)) = v(drop);
        cols(idx(drop)) = false;
        changed = true;
    end
end
if ~cols(1)
    error('fe_separation: 時点 1 が推定から外れました（beta_1 = 0 の基準にできません）');
end
end


function [v, drop] = check_rows(Y, k)
n = size(Y,1);
v = zeros(n,1);
drop = false(n,1);
for i = 1:n
    yi = Y(i, ~isnan(Y(i,:)));
    if isempty(yi)
        v(i) = NaN;   drop(i) = true;
    elseif all(yi == k)
        v(i) = Inf;   drop(i) = true;
    elseif all(yi == 1)
        v(i) = -Inf;  drop(i) = true;
    end
end
end
