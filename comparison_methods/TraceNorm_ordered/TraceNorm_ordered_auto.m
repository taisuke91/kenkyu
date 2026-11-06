function [Mhat_all, rhat, theta_all, err, outs] = TraceNorm_ordered_auto(Y, k, ind_omega, f, fprime, rSeq, rate, seed,  M, options)
% This function implementss the TraceNorm method in Davenport's paper
% for 1-bit matrix completion with a data-driven approach for selecting 
% the rank constraint parameter r.

% --INPUTS-----------------------------------------------------------------------
% Y: observed binary data matrix, unobserved entries are coded as zero
% ind_omega: the indicator vector of observations (column-major vectorization)
% M: the true underlying matrix (for performance tracking)
% f: the CDF of the noise
% fprime: the derivative of f
% rSeq: a grid of values for the estimated rank (default: 1 to 5)
% rate: the percentage of data to be used as the training set (default: 0.8)
% seed: set seed to genearte reproduciable outputs
% options: Options for spgSolver

        
% --OUTPUTS-----------------------------------------------------------------------
% U: the factor matrix U, Mhat = U*V'
% V: the factor matrix V, Mhat = U*V'
% rhat: the optimal rank r, equal to the number of columns of U and V
% err: norm(Mhat-M,'fro')^2/norm(M,'fro')^2 for the final Mhat,
%      given the true matrix M (only for simulation)
% outs: An output structure containing the following    
    % Mcell: Estimated M matrix (Mhat) for each r
    % CVrelerr: relative error of Mhat w.r.t. M for each r 
    % CVloglik: log-likelihood on the testing set for each r

% Xiaoqian Liu
% Dec. 2023

%% 
alpha   = max(abs(M(:)));  % oracle value of alpha for the TraceNorm method
sigma_f = 1 / (sqrt(2*pi) * fprime(0)); % ノイズの σ（fprime(0) = 1/(sqrt(2π)σ) から逆算
numR = length(rSeq);

%%  Set up the outs structure
outs = [];

outs.Mcell = cell(numR, 1);
outs.CVrelerr = nan(numR, 1);
outs.CVloglik = nan(numR, 1);

%% Generate the training data set

[d1, d2] = size(Y);
y = Y(:);

 %% Generate the training data set
rng(seed);
omega = find(ind_omega);
loc_train = randsample(omega, ceil(rate*length(omega)));
loc_test =  setdiff(omega, loc_train);
ind_train = zeros(d1*d2, 1);
ind_train(loc_train)=1;
omega_train = reshape(ind_train > 0, d1, d2);   % d1×d2 の logical（学習用だけ true）
nobs_train = nnz(omega_train);
ind_test = zeros(d1*d2, 1);
ind_test(loc_test)=1;
omega_all = reshape(ind_omega > 0, d1, d2);     % 観測すべて
nobs_all = nnz(omega_all);

%% for initialization
Y_train = zeros(d1, d2);
Y_train(loc_train) = Y(loc_train);   % 検証用と未観測は 0
[UU,S,VV] = svd(Y_train, 'econ'); %Yは1~5, 0
d = Y(ind_test>0); %yは1~5, nan

rhat = 1;
mll = -inf;
U00 = UU(:, 1)*sqrt(S(1, 1));
V00 = VV(:, 1)*sqrt(S(1, 1));
XX0 = U00*V00';

theta = zeros(k+1,1);
y_obs = Y(loc_train);
theta(1) = -inf;
theta(k+1) = inf;
cumfreq = cumsum(accumarray(y_obs,1,[k 1]))/nobs_train;   % 累積相対度数
theta(2:k) = norminv(cumfreq(1:k-1));

% 同じ値（または逆転）があれば、前の値より少し大きくする
delta = 1e-3;
for c = 3:k                      % theta(2) は基準、theta(3) から確認
    if theta(c) <= theta(c-1)
        theta(c) = theta(c-1) + delta;
    end
end

%% main loop to estimate r
for rank_cand = 1:numR
    % set the estimated r in this loop
    r = rSeq(rank_cand);
    % initialization according to r
    U0 = UU(:, 1:r)*sqrt(S(1:r, 1:r));
    V0 = VV(:, 1:r)*sqrt(S(1:r, 1:r));
    X0 = U0*V0';

    % some settings for the spg solver
    
    radius  = alpha * sqrt(d1*d2*r); %半径
    pq = d1*d2;
    s_theta = 1/sqrt(nobs_train); % θ のスケール（§2.4）
    delta_xi = 1e-6 / s_theta; % 閾値どうしの最小の間隔（θ の単位で 1e-6）
    funObj = @(x) logObjectiveJoint(x, y, loc_train, k, pq, s_theta, f, fprime);
    funProj = @(x,projTol,projData) projJoint(x, d1, d2, radius, delta_xi, projTol, projData);
    
    % M と θ をまとめた初期値から、spgSolver を 1 回だけ呼んで同時に最適化する
    if rank_cand == 1
        x0 = [X0(:); theta(2:k) / s_theta];   % 最初のランクだけ、SVD と累積相対度数から
    else
        x0 = xhat;                             % 前のランクの解（切り捨てる前）から続ける（M も θ も）
    end
    xhat = spgSolver(funObj, funProj, x0, options);
    Mhat = xhat(1:pq);
    theta = [-Inf; s_theta * xhat(pq+1:end); Inf];


    % % some settings for the spg solver
    % 
    % radius  = alpha * sqrt(d1*d2*r); %半径
    % % Use nuclear-norm constraint only to estimate M
    % funProj = @(x,projTol,projData) projNucnorm(x,d1,d2,radius,projTol,projData);
    % Mhat = X0(:);
    % obj_old = inf;
    % for loopOfOptimization = 1:50
    %     Mset  = Mhat(omega_train);
    %     theta = update_theta(Y, Mset, theta, k, omega_train, 1, nobs_train);
    % 
    %     funObj  = @(x) logObjectiveOrdered(x, y, loc_train, theta, f, fprime); %trainデータはrankの推定のみに用いる
    % 
    %     Mold = Mhat;
    % 
    %     [Mhat,~] = spgSolver(funObj, funProj, Mhat, options);
    %     fprintf('  |dM| = %.3e\n', norm(Mhat - Mold));
    % 
    % 
    %     obj = logObjectiveOrdered(Mhat, y, loc_train, theta, f, fprime);   % 最終推定では omega
    % 
    %     fprintf('r=%d  outer=%d  obj=%.4f  theta=%s\n', r, loopOfOptimization, obj, mat2str(theta(2:k)',3));
    % 
    %     if abs(obj_old - obj) < 1e-6 * abs(obj)
    %         break;
    %     end
    %     obj_old = obj;
    % end


    % trunct SVD to guarantee rank r
    Mhat = reshape(Mhat,d1,d2);
    [U,S2,V] = svd(Mhat, 'econ');
    Mhat = U(:,1:r)*S2(1:r,1:r)*V(:,1:r)';
    theta = newton_theta(Y(loc_train), Mhat(loc_train), theta, k, f, fprime, sigma_f, 20);
    
    outs.Mcell{rank_cand,1} = Mhat;
    outs.CVrelerr(rank_cand, 1) = (norm(Mhat-M,'fro')/norm(M,'fro'))^2; % this is the rel error on the whole matrix
    
    % compute the predictione error on the testing set
    outs.CVloglik(rank_cand, 1) = -obj_ordered(d, k, theta, Mhat(ind_test>0), f);
    
    fprintf('r=%d  CV loglik/件 = %.4f\n', r, outs.CVloglik(rank_cand)/numel(d));

    % for the overall
    if outs.CVloglik(rank_cand, 1)>mll
        rhat = r;
        mll = outs.CVloglik(rank_cand, 1);
        XX0 = Mhat;
        theta_best = theta;
    end

end

%% Now use rhat to reestimate the model（M と θ を同時に最適化）
radius = alpha * sqrt(d1*d2*rhat);
pq = d1*d2;
s_theta = 1/sqrt(nobs_all);
delta_xi = 1e-6 / s_theta;
funObj = @(x) logObjectiveJoint(x, y, omega, k, pq, s_theta, f, fprime);
funProj = @(x,projTol,projData) projJoint(x, d1, d2, radius, delta_xi, projTol, projData);
x0 = [XX0(:); theta_best(2:k) / s_theta];
xhat = spgSolver(funObj, funProj, x0, options);
Mhat = xhat(1:pq);
theta = [-Inf; s_theta * xhat(pq+1:end); Inf];

% %% Now use rhat to reestimate the model

Mhat = reshape(Mhat,d1,d2);

[U,S,V] = svd(Mhat, "econ");
Mhat_all = U(:,1:rhat)*S(1:rhat,1:rhat)*V(:,1:rhat)'; % truncated SVD
theta_all = newton_theta(Y(omega),Mhat_all(omega), theta, k, f, fprime, sigma_f, 20);

% save the outputs
err = (norm(Mhat_all-M,'fro')/norm(M,'fro'))^2;

end
