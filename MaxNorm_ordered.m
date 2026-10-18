function [pred_MaxNorm,Mhat_MaxNorm,rank_MaxNorm,theta] = MaxNorm_ordered(Y,k,ind_omega,sigma,max_rank)
    opts = [];
    opts.rSeq = 1:max_rank;
    opts.alpha = 5;
    X = Y;
    X(isnan(Y)) = 0;
    p = size(Y,1);
    q = size(Y,2);
    [Mhat_MaxNorm,rank_MaxNorm, theta] = MaxNorm_ordered_auto_modified(X, k, ind_omega,@(x)normcdf(x,0,sigma),@(x)normpdf(x,0,sigma),[],opts);
    pred_MaxNorm = zeros(p,q,k);
    for i = 1:k
        pred_MaxNorm(:,:,i) = normcdf(theta(i+1) - Mhat_MaxNorm,0,sigma) - normcdf(theta(i) - Mhat_MaxNorm,0,sigma);
    end
end