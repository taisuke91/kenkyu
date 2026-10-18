function [SIGMA,pred_EB,cnt, theta] = EB1_ordered(Y,nmc,max_iter,k,EPS_SIGMA,EPS_theta)
%
% Input:
%   Y:          ordered (1-k) data matrix (p times q)
%               set unobserved entries to NaN
%   nmc:        Monte Carlo sample size
%   max_iter:   maximum number of EM iterations
%   EPS_SIGMA:  tolerance for SIGMA
%
% Output:
%   SIGMA:      estimate of SIGMA (q times q)
%   pred_EB:    prediction of Y (p times q)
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


    for cnt=1:max_iter %20回
        SIGMA_prev = SIGMA;
        theta_prev = theta;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
        covM = (covM+covM')/2; %Mの分散(分布上の)
        Z = zeros(p,q);
        M = zeros(p,q); %mvnrnd(zeros(1,q),SIGMA_prev,p);
        Mset = zeros(nobs,nmc);
        SIGMA = zeros(q,q);
        pred_EB = zeros(p,q,k);
        for mc=1:burnin+nmc %N回
            for i=1:k
                Z(Y==i) = trandnorm(M(Y==i), 1, theta(i), theta(i+1));%ベクトルに変換して処理
            end
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);%ベクトルに変換して処理, nnzは0でないものの数
            M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
            if mc > burnin
                SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される

                Mset(:, mc - burnin) = M(omega);
                for i = 1:k
                    pred_EB(:,:,i) = pred_EB(:,:,i) + (normcdf(theta(i+1) - M) - normcdf(theta(i) - M))/nmc; %3.2の近似式(各iterでN回足される)最後のiter以外捨てる
                end
            end
        end

        theta = update_theta(Y, Mset, theta, k, omega, nmc, nobs);

        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro'); %フロベニウスノルム
        rel_theta = norm(theta(2:k) - theta_prev(2:k))/norm(theta_prev(2:k));


        [cnt,rel_SIGMA,rel_theta] %コマンドウィンドウに表示
        if rel_SIGMA < EPS_SIGMA && rel_theta < EPS_theta
            disp('SIGMA or theta update saturated');
            break;
        end
    end
end
