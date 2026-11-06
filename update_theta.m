function theta_max = update_theta(Y, Mset, theta, k, omega, nmc, nobs, fixed)
    % solve the parameter theta that yields the minimum negative log likelihood
    % use the gradient descent method because it is a convex optimization problem and the
    % number of parameters is small
    % theta(1) = -Inf, theta(k+1)=Inf

    if nargin < 8
        fixed = [];
    end

    %まずYがどこに族しているかでのsetを作る
    y = Y(omega);
    S = cell(k, 1);
    for i = 1:k
        S{i} = (y == i);       % 評価が i の観測なら true（nobs×1 の logical）
    end

    rho = 0.5;
    c = 1e-4;     % アルミホ条件の定数
    max_iter = 1000;
    
    %最急降下方向を計算

    step = 1;

    for iter = 1:max_iter %止まるまで
        theta_prev = theta;
        d = zeros(k+1,1); %2~kのみ使う
        for i = 1:k
            if any(S{i})
                for mc = 1:nmc
                    Mi = Mset(S{i},mc);
                    P = probInterval(theta_prev(i+1) - Mi, theta_prev(i) - Mi, @normcdf);
                    d(i+1) = d(i+1) + sum(normpdf(theta_prev(i+1) - Mi)./P)/nmc;
                    d(i) = d(i) - sum(normpdf(theta_prev(i) - Mi)./P)/nmc;
                end
            end
        end
        d(fixed) = 0;
        d = d/nobs;
    
        %アルミホ条件を満たすように探索幅を計算して更新
        step = min(2*step,100);
        nl_prev = negativeLog(Mset, theta_prev, k, S, nmc, nobs);
        while true
            theta_candidate = theta_prev + step * d;
            if all(diff(theta_candidate) > 0)
                nl_new = negativeLog(Mset, theta_candidate, k, S, nmc, nobs);
               if nl_prev - c * step * (d' * d) > nl_new
                    theta = theta_candidate;
                    break
               else
                   step = rho * step;
               end
            else
                step = rho * step;
            end
            if step < 1e-12
                theta = theta_prev;
                nl_new = nl_prev;
                break
            end
        end
        if abs(nl_prev - nl_new) < 1e-12
            break
        end
    end
    theta_max = theta;
end

function l = negativeLog(Mset, theta, k, S, nmc, nobs)
    l = 0;
    for i = 1:k
        if any(S{i})
            for mc = 1:nmc
                Mi = Mset(S{i},mc);
                l = l - sum(log(probInterval(theta(i+1)-Mi, theta(i)-Mi, @normcdf)));
            end
        end
    end
    l = l/nmc/nobs;
end