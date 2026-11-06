function [F, G] = logObjectiveJoint(x, y, idx, k, pq, s, f, fprime)
    % M と θ をまとめたベクトル x についての、負の対数尤度 F とその勾配 G（spgSolver 用）
    % x : [vec(M); xi]。xi は両端以外の閾値を s で割ったもの（theta(2:k) = s*xi）
    % y : Y(:)（観測セルの値は 1..k）
    % idx : 尤度に使うセルの線形インデックス（ランク選択では loc_train、再推定では omega）
    % k : カテゴリの数
    % pq : M の要素の数（d1*d2）
    % s : θ のスケール（§2.4。例：1/sqrt(numel(idx))）
    % f : ノイズの CDF（例：@(x) normcdf(x,0,sigma)）
    % fprime : その微分（例：@(x) normpdf(x,0,sigma)）
    theta = [-Inf; s * x(pq+1:end); Inf]; % theta(1) = -Inf、theta(k+1) = Inf
    m = x(idx); % 観測セルの M（idx は M の部分だけを指す）
    yobs = y(idx);
    u = theta(yobs+1) - m;
    l = theta(yobs) - m;
    P = probInterval(u, l, f); 
    F = -sum(log(P));
    if nargout > 1
        pu = fprime(u);
        pl = fprime(l);
        G = zeros(size(x));
        G(idx) = (pu - pl) ./ P; % M についての勾配（logObjectiveOrdered と同じ式）
        % θ についての勾配：上端の閾値には -pu/P、下端の閾値には +pl/P を足し込む
        gtheta = accumarray(yobs+1, -pu ./ P, [k+1 1]) + accumarray(yobs, pl ./ P, [k+1 1]);
        G(pq+1:end) = s * gtheta(2:k); 
    end
end