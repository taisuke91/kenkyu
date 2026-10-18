function [M_hat, theta_hat, relerr, niterations, best_tau, info] = Max_norm_ordered_modified( ...
    Y, k, ind_omega, theta, f, fprime, r, alpha, U0, V0, M, varargin)
% Real-data-safe version of Max_norm.
% If M = [], step size is chosen by observed objective value.

    params = inputParser;
    params.addParameter('tol', 1e-4, @isscalar);
    params.addParameter('maxiters', 1e1, @(x) isscalar(x) && x > 0);
    params.addParameter('stopping', 'objective', @(x) ischar(x) || isstring(x));
    params.addParameter('tauSeq', [], @(x) isempty(x) || isvector(x));
    params.parse(varargin{:});

    tol = params.Results.tol;
    maxiters = params.Results.maxiters;
    stopping = params.Results.stopping;
    tauSeq = params.Results.tauSeq;

    [d1,d2] = size(Y);
    d = [d1,d2];

    y = Y(ind_omega > 0);

    omega = find(ind_omega);
    s = length(omega);
    B = alpha * sqrt(r) + eps; %U,Vの各行の2乗ノルムの上限はBになる(|M_{ij}| < alpha)

    if isempty(tauSeq)
        tauSeq = linspace(0.05, min(5, max(d1,d2)), 20); %ステップ幅
    end
    T = numel(tauSeq); %ステップ数=20

    use_truth = ~isempty(M);
    if use_truth
        M0_Fro = max(sum(M(:).^2), eps); %Mが存在するとき、Mのフロベニウスノルムを計算
    end

    relerr = nan(1,T); %τごとの結果を入れる配列
    niterations = zeros(1,T); %τごとの結果を入れる配列

   
    % initialize safe fallback
    M_hat = U0 * V0';
    theta_hat = theta;
    best_tau = tauSeq(1);
    best_obj = inf;
    best_relchg = inf;
    
    S = cell(k,1);
    for i = 1:k
        S{i} = find(Y == i);          % 評価 i の位置（線形インデックス）
    end

    for count = 1:T %ステップ幅わからないので、速度を犠牲にして確実性（頑健さ）を取る
        tau = tauSeq(count);

        M_est = U0 * V0';
        theta_est = theta;
        obj_last = obj_ordered(y, k, theta, M_est(ind_omega > 0), f); %目的関数(負の対数尤度)
        U_last = U0;
        V_last = V0;
        last_relchg = inf;
        

        %毎回のepochで、微分して勾配を出して、勾配降下法で負の対数尤度を減少させていく
        %epoch増えたら、ステップ幅を減少させていく。
        for epoch = 1:maxiters
            G = zeros(d1, d2);
            for i = 1:k
                idx = S{i};
                Mi  = M_est(idx);
                temp   = max(f(theta_est(i+1) - Mi) - f(theta_est(i) - Mi), 1e-300);
                G(idx) = (fprime(theta_est(i+1) - Mi) - fprime(theta_est(i) - Mi)) ./ temp / s;
            end

            U1 = U_last - tau * G  * V_last / sqrt(epoch);
            V1 = V_last - tau * G' * U_last / sqrt(epoch);

            %max normの制限満たすようにU,Vは射影を考える
            U = proj(U1, B);
            V = proj(V1, B);
            M_new = U * V';

            if any(~isfinite(M_new(:)))
                break;
            end

            %theta更新
            eta = tau/sqrt(epoch);
            d = zeros(k+1,1);
            
            for i = 1:k
                idx = S{i};
                if ~isempty(idx)
                    Mi = M_est(idx);
                    d(i+1) = d(i+1) - sum(fprime(theta_est(i+1) - Mi)./max((f(theta_est(i+1) - Mi) - f(theta_est(i) - Mi)), 1e-300));
                    d(i) = d(i) + sum(fprime(theta_est(i) - Mi)./max((f(theta_est(i+1) - Mi) - f(theta_est(i) - Mi)), 1e-300));
                end
            end

            theta_new = theta_est;
            for i = 1:30
                theta_candidate = theta_est - eta * d/s;
                if all(diff(theta_candidate) > 0)
                    theta_new = theta_candidate;
                    break
                end
                eta = eta/2;
            end

            obj_new = obj_ordered(y, k, theta_new, M_new(ind_omega > 0), f);
            if ~isfinite(obj_new)
                break;
            end

            %変化が小さかったら、停留点に達したということで停止するので、まず変化を
            %checkという変数で保存
            if strcmp(stopping,'objective')
                check_obj = abs((obj_last - obj_new) / (abs(obj_last) + eps));
            else
                check_obj = norm(M_est - M_new, 'fro')^2 / max(norm(M_est,'fro')^2, eps) + norm(theta_est(2:k) - theta_new(2:k))^2/max(norm(theta_est(2:k))^2, eps) ;
            end
            last_relchg = check_obj; %relative change

            if epoch > 10 && check_obj < tol
                M_est = M_new;
                obj_last = obj_new;
                theta_est = theta_new;
                break;
            end

            M_est = M_new;
            U_last = U;
            V_last = V;
            theta_est = theta_new;
            obj_last = obj_new;
        end

        niterations(count) = epoch; %number of iterations

        fprintf(' rank=%2d tau=%.3f  iters=%4d  obj=%.4f  theta=%s\n', ...
                r ,tau, epoch, obj_last, mat2str(theta_est(2:k)', 3));

        if use_truth
            relerr(count) = sum((M(:) - M_est(:)).^2) / M0_Fro;
        end

        % choose tau by observed objective, not truth
        final_obj = obj_ordered(y, k, theta_est, M_est(ind_omega > 0), f);
        if isfinite(final_obj) && final_obj < best_obj
            best_obj = final_obj;
            best_relchg = last_relchg;
            M_hat = M_est;
            theta_hat = theta_est;
            best_tau = tau;
        end
    end

    info = struct();
    info.best_obj = best_obj;
    info.best_relchg = best_relchg;
end