function [MU,SIGMA,theta,Mtestset,M_last] = EB3_ob_onestep(Y,X,ind_train,ind_test,k,M,MU,SIGMA,theta,nmc,burnin)
%
% One EM iteration of EB3_ordered on the training cells, also returning
% the draws of M on the test cells (EB2_ob_onestep with the covariate-
% dependent prior mean; used by EB3_ordered_auto).
%
    [p,q] = size(Y);
    y_train = Y(:);
    y_train(~ind_train) = NaN;
    Z = zeros(p,q);
    tmp = MU/SIGMA;
    covM = (SIGMA+eye(q))\SIGMA;
    covM = (covM+covM')/2;
    momM = zeros(p,q);
    mom2 = zeros(q,q);
    thin = max(1, floor(nmc/20));
    n_theta = floor(nmc/thin);
    Mset = zeros(nnz(ind_train),n_theta);
    Mtestset = zeros(nnz(ind_test),nmc);
    for mc=1:burnin+nmc
        for i=1:k
            Z(y_train==i) = trandnorm(M(y_train==i), 1, theta(i), theta(i+1));
        end
        Z(isnan(y_train)) = M(isnan(y_train))+randn(nnz(isnan(y_train)), 1);
        M = mvnrnd((tmp+Z)*covM,covM);
        if mc > burnin
            momM = momM+M/nmc;
            mom2 = mom2+M'*M/p/nmc;
            isamp = mc-burnin;
            if mod(isamp, thin) == 0
                Mset(:, isamp/thin) = M(ind_train > 0);
            end
            Mtestset(:, isamp) = M(ind_test > 0);
        end
    end
    SIGMA_prev = SIGMA;
    [~,MU] = EB3_mean_step(X,momM,SIGMA_prev);
    SIGMA = mom2-(MU'*momM+momM'*MU-MU'*MU)/p;
    SIGMA = (SIGMA+SIGMA')/2;
    M_last = M;
    theta = newton_theta(y_train(ind_train > 0), Mset, theta, k, @normcdf, @normpdf, 1, 1, 2:min(3,k));
end
