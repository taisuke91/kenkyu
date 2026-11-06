function [SIGMA,pred_EB,cnt] = EB1(Y,nmc,max_iter,EPS_SIGMA)
%
% Input:
%   Y:          binary (0-1) data matrix (p times q)
%               set unobserved entries to NaN
%   nmc:        Monte Carlo sample size
%   max_iter:   maximum number of EM iterations
%   EPS_SIGMA:  tolerance for SIGMA
%
% Output:
%   SIGMA:      estimate of SIGMA (q times q)
%   pred_EB:    prediction of Y (p times q)
%   cnt:        number of iterations until convergence (scalar)
%
    if nargin < 4 %変数が4未満の時
        EPS_SIGMA = 0;
    end
    burnin = 0; %MCMCで最初に捨てる反復
    p = size(Y,1);
    q = size(Y,2);
    pred_EB = zeros(p,q);
    SIGMA = eye(q);
    for cnt=1:max_iter
        SIGMA_prev = SIGMA;
        covM = (SIGMA_prev+eye(q))\SIGMA_prev;%A\bは Ax=b の解xを求める
        covM = (covM+covM')/2;
        Z = 2*Y-1;
        M = zeros(p,q);%mvnrnd(zeros(1,q),SIGMA_prev,p);
        pred_EB = zeros(p,q);
        SIGMA = zeros(q,q);
        
        for mc=1:burnin+nmc
            Z(Y==1) = trandnorm(M(Y==1), 1, 0, inf);%ベクトルに変換して処理
            Z(Y==0) = trandnorm(M(Y==0), 1, -inf, 0);%ベクトルに変換して処理
            Z(isnan(Y)) = M(isnan(Y))+randn(nnz(isnan(Y)), 1);%ベクトルに変換して処理, nnzは0でないものの数
            M = mvnrnd(Z*covM,covM); %論文では、Z = (z_1, ... , z_p)^{\top}
            if mc > burnin
                pred_EB = pred_EB+normcdf(M)/nmc; %3.2の近似式(各iterでN回足される)最後のiter以外捨てる
                SIGMA = SIGMA+M'*M/p/nmc; %各iterでN回足される
            end
        end
        rel_SIGMA = norm(SIGMA-SIGMA_prev,'fro')/norm(SIGMA_prev,'fro'); %フロベニウスノルム
        
        fprintf('iteration = %d\n', cnt);
        
        if rel_SIGMA < EPS_SIGMA
            disp('SIGMA update saturated');
            break;
        end
    end
    pred_EB(pred_EB<0) = 0;%最後の推定について[0,1]で区切る
    pred_EB(pred_EB>1) = 1;
end
