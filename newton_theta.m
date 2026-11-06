function [theta, F] = newton_theta(y, m, theta, k, f, fprime, sigma, nsteps, fixed)
% M を固定して、閾値 theta(2:k) をニュートン法で nsteps 回更新する。
% 目的関数 F = -sum(log P) は theta について凸で、ヘッセ行列は三重対角。
%
% y      : 観測値（1..k の列ベクトル）
% m      : 観測セルの M（列ベクトル。y と同じ並び）
% theta  : (k+1)×1（theta(1) = -Inf、theta(k+1) = Inf）
% f      : ノイズの CDF、fprime : その微分（どちらも sigma つき）
% sigma  : ノイズの標準偏差
% nsteps : ニュートン法の回数
% F      : 更新後の負の対数尤度

theta = theta(:);
free  = (2:k)';                    % 動かす閾値（両端の ±Inf は動かさない）

if nargin >= 9 && ~isempty(fixed)
    free = setdiff(free, fixed(:)); % 動かさない閾値（EB2 では 2）を除く
end

F = [];
for it = 1:nsteps
    [F, g, H] = objGradHess(y, m, theta, k, f, fprime, sigma);
    gf   = g(free);
    step = -(H(free,free) + 1e-10*eye(numel(free))) \ gf;   % ニュートン方向（下り方向）
    t = 1;
    accepted = false;
    while t > 1e-10
        cand = theta;
        cand(free) = theta(free) + t*step;
        if all(diff(cand) > 0)                      % 順番が崩れないこと
            F_new = objGradHess(y, m, cand, k, f, fprime, sigma);
            if F_new <= F + 1e-4 * t * (gf' * step) % Armijo の条件
                accepted = true;
                break
            end
        end
        t = t/2;
    end
    if ~accepted
        break
    end
    theta = cand;
    F = F_new;
    if max(abs(t*step)) < 1e-8
        break
    end
end
if isempty(F)                      % nsteps = 0 のとき
    F = objGradHess(y, m, theta, k, f, fprime, sigma);
end
end


function [F, g, H] = objGradHess(y, m, theta, k, f, fprime, sigma)
% F = -sum(log P) と、theta についての勾配 g・ヘッセ行列 H（(k+1)×(k+1)。使うのは 2:k）
u = theta(y+1) - m;                % 区間の上端
l = theta(y)   - m;                % 区間の下端
P = probInterval(u, l, f);
F = -sum(log(P), 'all');
if nargout > 1
    ru = fprime(u) ./ P;           % phi(u)/P（u = Inf のときは 0）
    rl = fprime(l) ./ P;           % phi(l)/P（l = -Inf のときは 0）
    uru = u .* ru;  uru(isinf(u)) = 0;   % Inf*0 = NaN を避ける
    lrl = l .* rl;  lrl(isinf(l)) = 0;
    % 勾配：上端の閾値には -phi(u)/P、下端の閾値には +phi(l)/P
    g = accumarray(y+1, -sum(ru, 2), [k+1 1]) + accumarray(y, sum(rl, 2), [k+1 1]);
    % ヘッセ行列：上端どうし、下端どうし、上端と下端の組
    % （P^2 で割ると P が小さいとき 0/0 になるので、ru, rl の形で計算する）
    huu = uru/sigma^2 + ru.^2;
    hll = rl.^2 - lrl/sigma^2;
    hul = -ru .* rl;
    hdiag = accumarray(y+1, sum(huu, 2), [k+1 1]) + accumarray(y, sum(hll, 2), [k+1 1]);
    hoff  = accumarray(y, sum(hul, 2), [k+1 1]);
    H = diag(hdiag) + diag(hoff(1:k), 1) + diag(hoff(1:k), -1);
end
end
