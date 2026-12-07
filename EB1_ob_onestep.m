function [SIGMA, theta, Mtestset, M_last] = EB1_ob_onestep(Y, ind_train, ind_test, k, M, SIGMA, theta, nmc, burnin, j_fix)
% j_fix : スケールを固定する閾値の番号（EB1_ordered_auto で、0 から一番遠い閾値を選んで渡す）。
%         省略したときは theta(2)（θ_1）を固定する
if nargin < 10
    j_fix = 2;
end

[p,q] = size(Y);
y_train = Y(:);
y_train(~ind_train) = NaN;

SIGMA_prev = SIGMA;
theta_prev = theta;

Z = zeros(p,q);

covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
covM = (covM+covM')/2; %Mの分散(分布上の)
    
    
% θ の更新には約20本のサンプルだけ使う（EB1_ordered と同じ規則。nmc=100 なら5本に1本）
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
    M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
    if mc > burnin
        SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される

        isamp = mc - burnin;
        if mod(isamp, thin) == 0   % θ 用には thin 本に1本だけ保存する
            Mset(:, isamp/thin) = M(ind_train > 0); %nobs*n_theta
        end
        Mtestset(:, isamp) = M(ind_test > 0);
    end
end
M_last = M;
% Newton 1ステップ（EB1_ordered と同じ）
theta = newton_theta(y_train(ind_train > 0), Mset, theta, k, @normcdf, @normpdf, 1, 1, j_fix);   % theta(j_fix) は動かさない

end