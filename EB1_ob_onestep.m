function [SIGMA, theta, Mtestset, M_last] = EB1_ob_onestep(Y, ind_train, ind_test, k, M, SIGMA, theta, nmc, burnin)
    
[p,q] = size(Y);
y_train = Y(:);
y_train(~ind_train) = NaN;

SIGMA_prev = SIGMA;
theta_prev = theta;

Z = zeros(p,q);

covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
covM = (covM+covM')/2; %Mの分散(分布上の)
    
    
Mset = zeros(nnz(ind_train),nmc);
Mtestset = zeros(nnz(ind_test),nmc);

SIGMA = zeros(q,q);

for mc=1:burnin+nmc %N回
    for i=1:k
        Z(y_train==i) = trandnorm(M(y_train==i), 1, theta(i), theta(i+1));%ベクトルに変換して処理
    end
    Z(isnan(y_train)) = M(isnan(y_train))+randn(nnz(isnan(y_train)), 1);%ベクトルに変換して処理, nnzは0でないものの数
    M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
    if mc > burnin
        SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される

        Mset(:, mc - burnin) = M(ind_train > 0); %nobs*nmc
        Mtestset(:, mc - burnin) = M(ind_test > 0);
    end
end
M_last = M;
theta = newton_theta(y_train(ind_train > 0), Mset, theta, k, @normcdf, @normpdf, 1,5);

end