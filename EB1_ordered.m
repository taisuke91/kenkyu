function [SIGMA,pred_EB, cnt, theta, M_pred] = EB1_ordered(Y,nmc,max_iter,k,EPS_SIGMA,EPS_theta,j_fix)
%
% Input:
%   Y:          Y: ordered (1-k) data matrix
%               set unobserved entries to NaN
%   nmc:        Monte Carlo sample size
%   max_iter:   maximum number of EM iterations
%   EPS_SIGMA:  tolerance for SIGMA
%   j_fix:      スケールを固定する閾値の番号（省略可）。省略すると 0 から一番遠い閾値を選ぶ。
%               EB1_ordered_auto は、検証で使った番号をそのまま渡す
%
% Output:
%   SIGMA:      estimate of SIGMA (q times q)
%   pred_EB:    pred_EB: predictive probabilities (p times q times k)
%   cnt:        number of iterations until convergence (scalar)
%   theta:      estimate of threshold (k+1 (the first one is - infty, the last one is infty)
%
    if nargin < 5
        EPS_SIGMA = 0;
    end
    if nargin < 6
        EPS_theta = 0;
    end

    burnin = 0; %MCMCで最初に捨てる反復
    burnin_pred = 20;
    p = size(Y,1);
    q = size(Y,2);
    SIGMA = eye(q);
    theta = zeros(k+1,1);
    omega = ~isnan(Y);
    y_omega = Y(omega);
    nobs = nnz(omega);
    theta(1) = -inf;
    theta(k+1) = inf;
    cumfreq = cumsum(accumarray(y_omega,1,[k 1]))/nobs;   % 累積相対度数
    theta(2:k) = norminv(cumfreq(1:k-1));

    % 同じ値（または逆転）があれば、前の値より少し大きくする
    delta = 1e-3;
    for c = 3:k                      % theta(2) は基準、theta(3) から確認
        if theta(c) <= theta(c-1)
            theta(c) = theta(c-1) + delta;
        end
    end
    theta = sqrt(2)*theta;

    % スケールを固定する閾値：0 から一番遠い閾値を選ぶ（並んでいるので θ_1 か θ_{k-1} のどちらか）
    % （EB1 は μ = 0 なので、θ を c 倍しても 0 の閾値は 0 のまま。0 の閾値を固定してもスケールは決まらない）
    if nargin < 7 || isempty(j_fix)
        [~, j_fix] = max(abs(theta(2:k)));
        j_fix = j_fix + 1;               % theta の番号に直す（theta(1) = -Inf の分）
    end
    if abs(theta(j_fix)) < 1e-6
        warning('EB1_ordered: 固定する閾値 theta(%d) が 0 なので、スケールを固定できません', j_fix);
    end

    Z = zeros(p,q);
    M = zeros(p,q);%mvnrnd(zeros(1,q),SIGMA_prev,p);
    % θ の更新には約20本のサンプルだけ使う（nmc=100 なら5本に1本）。
    % θ は数個のパラメータを nobs×20 項から推定するので MC 誤差は小さく、newton の計算とメモリが 1/5 になる
    thin = max(1, floor(nmc/20));
    n_theta = floor(nmc/thin);
    for cnt=1:max_iter %20回
        SIGMA_prev = SIGMA;
        theta_prev = theta;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
        covM = (covM+covM')/2; %Mの分散(分布上の

        Mset = zeros(nobs,n_theta);
        SIGMA = zeros(q,q);

        for mc=1:burnin+nmc %N回
            for i=1:k
                Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));%ベクトルに変換して処理
            end
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);%ベクトルに変換して処理, nnzは0でないものの数
            M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
            if mc > burnin
                SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される

                isamp = mc - burnin;
                if mod(isamp, thin) == 0   % θ 用には thin 本に1本だけ保存する
                    Mset(:, isamp/thin) = M(omega); % nobs×1 を isamp/thin 列目に入れる
                end
            end
        end

        % Newton 1ステップ（前回の θ から始めるので1回でほぼ最適解に届く。Armijo 条件で Q は下がらない）
        theta = newton_theta(y_omega, Mset, theta, k, @normcdf, @normpdf, 1, 1, j_fix); %Mset: nobs*n_theta（theta(j_fix) は動かさない）

        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro'); %フロベニウスノルム
        rel_theta = norm(theta(2:k) - theta_prev(2:k))/norm(theta_prev(2:k));

        fprintf('iteration = %d: theta = [%s]\n', cnt, sprintf(' %.3f', theta(2:k)));
        
        if rel_SIGMA < EPS_SIGMA && rel_theta < EPS_theta
            disp('SIGMA or theta update saturated');
            break;
        end
    end
    %% 最終的な mu, SIGMA, theta で予測確率と M の事後平均を計算する
    % （EM の中で計算すると 1 つ前の theta になり、返す theta とずれるため。
    %   また、途中で収束して break した場合も、ここで必ず計算される）
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    pred_EB = zeros(p,q,k);
    M_pred    = zeros(p,q);

    for mc = 1:burnin_pred+nmc
        for i = 1:k
            Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));
        end
        Z(~omega) = M(~omega)+randn(nnz(~omega), 1);
        M = mvnrnd(Z*covM,covM);
        if mc > burnin_pred
            M_pred = M_pred + M/nmc;                 % M の事後平均
            for i = 1:k
                pred_EB(:,:,i) = pred_EB(:,:,i) + probInterval(theta(i+1) - M, theta(i) - M, @normcdf)/nmc; % 3.2 の近似式
            end
        end
    end
end
