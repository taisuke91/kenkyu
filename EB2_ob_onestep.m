function [mu, SIGMA, theta, Mtestset, M_last] = EB2_ob_onestep(Y, ind_train, ind_test, k, M, mu, SIGMA, theta, nmc, burnin)

[p,q] = size(Y);
y_train = Y(:);
y_train(~ind_train) = NaN;

mu_prev = mean(mu,2);
SIGMA_prev = SIGMA;
theta_prev = theta;

Z = zeros(p,q);

tmp = SIGMA_prev\mu_prev;
covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
covM = (covM+covM')/2; %Mの分散(分布上の)

mom1 = zeros(q,1);
mom2 = zeros(q,q);

% θ の更新には約20本のサンプルだけ使う（EB2_ordered と同じ規則。nmc=100 なら5本に1本）
thin = max(1, floor(nmc/20));
n_theta = floor(nmc/thin);
Mset = zeros(nnz(ind_train),n_theta);
Mtestset = zeros(nnz(ind_test),nmc);   % 検証用は全サンプルを使う

SIGMA = zeros(q,q);

for mc=1:burnin+nmc %N回
    for i=1:k
        Z(y_train==i) = trandnorm(M(y_train==i), 1, theta(i), theta(i+1));%ベクトルに変換して処理
    end
    Z(isnan(y_train)) = M(isnan(y_train))+randn(nnz(isnan(y_train)), 1);%ベクトルに変換して処理, nnzは0でないものの数
    M = mvnrnd((ones(p,1)*tmp'+Z)*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
    if mc > burnin
        mom1 = mom1+sum(M)'/p/nmc; %第1次元(行)についてp個を足す、つまり各列ごとに全行を合計する。1*qの行ベクトルになる
        mom2 = mom2+M'*M/p/nmc;
        
        isamp = mc - burnin;
        if mod(isamp, thin) == 0   % θ 用には thin 本に1本だけ保存する
            Mset(:, isamp/thin) = M(ind_train > 0); %nobs*n_theta
        end
        Mtestset(:, isamp) = M(ind_test > 0);
    end
end
mu = mom1;
SIGMA = mom2-mom1*mom1'; %分散の式を式変形
M_last = M;
% Newton 1ステップ（EB2_ordered と同じ）
theta = newton_theta(y_train(ind_train > 0), Mset, theta, k, @normcdf, @normpdf, 1, 1, 2:min(3,k));

end