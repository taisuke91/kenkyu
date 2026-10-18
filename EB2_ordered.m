function [mu,SIGMA,pred_EB,cnt,theta] = EB2_ordered(Y,nmc,max_iter, k, EPS_mu,EPS_SIGMA,EPS_theta)
%
% Input:
%   Y:          binary (0-1) data matrix (p times q)
%               set unobserved entries to NaN
%   nmc:        Monte Carlo sample size
%   max_iter:   maximum number of EM iterations
%   EPS_mu:     tolerance for mu
%   EPS_SIGMA:  tolerance for SIGMA
%
% Output:
%   mu:         estimate of mu (q times 1)
%   SIGMA:      estimate of SIGMA (q times q)
%   pred_EB:    prediction of Y (p times q)
%   cnt:        number of iterations until convergence (scalar)
%
    if nargin < 5
        EPS_mu = 0;
    end
    if nargin < 6
        EPS_SIGMA = 0;
    end
    if nargin < 7
        EPS_theta = 0;
    end
    burnin = 0;
    p = size(Y,1);
    q = size(Y,2);
    mu = zeros(q,1);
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


    for cnt=1:max_iter
        mu_prev = mean(mu,2);
        SIGMA_prev = mean(SIGMA,3);
        theta_prev = theta;
        tmp = SIGMA_prev\mu_prev;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;
        covM = (covM+covM')/2;
        Z = zeros(p,q);
        M = zeros(p,q);%mvnrnd(zeros(1,q),SIGMA_prev,p);

        mom1 = zeros(q,1);
        mom2 = zeros(q,q);

        Mset = zeros(nobs,nmc);
        pred_EB = zeros(p,q,k);

        for mc=1:burnin+nmc
            for i=1:k
                Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));%ベクトルに変換して処理
            end
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);
            M = mvnrnd((ones(p,1)*tmp'+Z)*covM,covM);
            if mc > burnin
                mom1 = mom1+sum(M)'/p/nmc; %第1次元(行)についてp個を足す、つまり各列ごとに全行を合計する。1*qの行ベクトルになる
                mom2 = mom2+M'*M/p/nmc;
                Mset(:, mc - burnin) = M(omega);
                % for i = 1:k
                %     pred_EB(:,:,i) = pred_EB(:,:,i) + (normcdf(theta(i+1) - M) - normcdf(theta(i) - M))/nmc; %3.2の近似式(各iterでN回足される)最後のiter以外捨てる
                % end
            end
        end

        mu = mom1;
        SIGMA = mom2-mom1*mom1'; %分散の式を式変形
        theta = update_theta(Y, Mset, theta, k, omega, nmc, nobs);
        
        for mc=1:burnin+nmc %N回
            if mc > burnin
                M(omega) = Mset(:, mc - burnin);
                for i = 1:k
                    pred_EB(:,:,i) = pred_EB(:,:,i) + (normcdf(theta(i+1) - M) - normcdf(theta(i) - M))/nmc; %3.2の近似式(各iterでN回足される)最後のiter以外捨てる
                end
            end
        end

        rel_mu = norm(mu-mu_prev)/norm(mu_prev);
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro');
        rel_theta = norm(theta(2:k) - theta_prev(2:k))/norm(theta_prev(2:k));
        [cnt,rel_mu,rel_SIGMA, rel_theta] %コマンドウィンドウに表示

        if rel_mu < EPS_mu && rel_SIGMA < EPS_SIGMA && rel_theta < EPS_theta
            disp('SIGMA, mu, and theta update saturated');
            break;
        end
    end
end
