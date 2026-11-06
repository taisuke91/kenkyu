function [pred_Trace,Mhat_Trace,rank_Trace, theta] = TraceNorm_ordered(Y,k,ind_omega,sigma,max_rank)
    options = struct();
    options.iterations = 1e4; %元は1e4だった
    options.stepMax    = 1e9;
    options.stepMin    = 1e-4;
    options.optTol     = 1e-3;
    options.fTol       = 1e-6; % 目的関数の相対変化がこれ未満で3回続いたら止める
    options.verbosity  = 0; %元は1だった。ただの表示形式
    rSeq = 1:max_rank;
    rate = 0.8;
    alpha = 5; %元は5だった
    seed = 2022;
    X = Y;
    X(isnan(Y)) = 0;
    p = size(Y,1);
    q = size(Y,2);
    [Mhat_Trace,rank_Trace, theta] = TraceNorm_ordered_auto(X, k, ind_omega,@(x)normcdf(x,0,sigma),@(x)normpdf(x,0,sigma),rSeq,rate,seed,alpha*ones(size(X)),options);
    pred_Trace = zeros(p,q,k);
    for i = 1:k
        pred_Trace(:,:,i) = probInterval(theta(i+1)-Mhat_Trace, theta(i)-Mhat_Trace, @(x) normcdf(x,0,sigma));
    end
end
