addpath(genpath('./comparison_methods'));
rng('default');

movie = dlmread('movielens100K'); %読む, [userID, movieID, rating] 943人のユーザー 1682本の映画
Y0 = zeros(max(movie(:,2)),max(movie(:,1))); %行 = 映画、列 = ユーザー
obs0 = zeros(max(movie(:,2)),max(movie(:,1)));

%movieがあればobservationを1にする
for i=1:size(movie,1)
    Y0(movie(i,2),movie(i,1)) = movie(i,3);
    obs0(movie(i,2),movie(i,1)) = 1;
end

%学習データを0.5の確率で抽出して、学習用のデータY,obsを作成する。
tmp = sum(obs0,2)>=5; %評価が少ない映画を除く。sumは列ごとの足し算
Y0 = Y0(tmp,:);
obs0 = obs0(tmp,:);
p = size(Y0,1);
q = size(Y0,2);
obs = double(obs0==1 & rand(p,q)<.5);%実データから、0.5の割合でテストにする
Y = Y0;
Y(obs==0) = NaN;
ind_omega = obs(:); %omegaの集合(indicator)
max_rank = 2; %rankは恣意的に決める
sigma = 1;

% TraceNorm_ordered
t0 = tic;
[pred_TraceNorm_ordered,Mhat_TraceNorm_ordered,rank_TraceNorm_ordered,theta_TraceNorm_ordered] = TraceNorm_ordered(Y,5,ind_omega,sigma,max_rank);
time_Trace = toc(t0);

% MaxNorm_ordered
t0 = tic;
[pred_MaxNorm_ordered,Mhat_MaxNorm_ordered,rank_MaxNorm_ordered,theta_MaxNorm_ordered] = MaxNorm_ordered(Y,5,ind_omega,sigma,max_rank);
time_Max = toc(t0);

% EB1_ordered
t0 = tic;
[SIGMA1_ordered,pred_EB1_ordered,cnt1_ordered, theta1] = EB1_ordered(Y,100,20,5);
time_EB1_ordered = toc(t0);

% EB2_ordered
t0 = tic;
[mu2_ordered,SIGMA2_ordered,pred_EB2_ordered,cnt2_ordered, theta2] = EB2_ordered(Y,100,20,5);
time_EB2_ordered = toc(t0);


pred_loss_Max_ordered = zeros(p,q);
pred_loss_Trace_ordered = zeros(p,q);
pred_loss_EB1_ordered = zeros(p,q);
pred_loss_EB2_ordered = zeros(p,q);

for i=1:p
    for j=1:q
        if Y0(i,j) > 0
            pred_loss_Max_ordered(i,j) = -log(pred_Max_ordered(i,j,Y0(i,j)));
            pred_loss_Trace_ordered(i,j) = -log(pred_Trace_ordered(i,j,Y0(i,j)));
            pred_loss_EB1_ordered(i,j) = -log(pred_EB1_ordered(i,j,Y0(i,j)));
            pred_loss_EB2_ordered(i,j) = -log(pred_EB2_ordered(i,j,Y0(i,j)));
        end
    end
end

pred_obs_Max_ordered = mean(pred_loss_Max_ordered(obs==1));
pred_unobs_Max_ordered = mean(pred_loss_Max_ordered(obs==0 & obs0==1));
pred_obs_Trace_ordered = mean(pred_loss_Trace_ordered(obs==1));
pred_unobs_Trace_ordered = mean(pred_loss_Trace_ordered(obs==0 & obs0==1));
pred_obs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==1));
pred_unobs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==0 & obs0==1));
pred_obs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==1));
pred_unobs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==0 & obs0==1));


[~, yhat_Max_ordred] = max(pred_Max_ordered, [], 3);
accuracy_Max_ordered = mean(yhat_Max_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat_Trace_ordred] = max(pred_Trace_ordered, [], 3);
accuracy_Trace_ordered = mean(yhat_Trace_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat1_ordred] = max(pred_EB1_ordered, [], 3);
accuracy_EB1_ordered = mean(yhat1_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat2_ordred] = max(pred_EB2_ordered, [], 3);
accuracy_EB2_ordered = mean(yhat2_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));


result_Max_ordered = zeros(5,5);
result_Trace_ordered = zeros(5,5);
result_EB1_ordered = zeros(5,5);
result_EB2_ordered = zeros(5,5);

for i=1:5 %observed value
    for j = 1:5
        temp = pred_Max_ordered(:,:,j);
        result_Max_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_Trace_ordered(:,:,j);
        result_Trace_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_EB1_ordered(:,:,j);
        result_EB1_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_EB1_ordered(:,:,j);
        result_EB1_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_EB2_ordered(:,:,j);
        result_EB2_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));
    end
end


%calibでは、予測確率ごとに、予測確率の和と実際に1となったものの差を求めている。
nbin = 10; %予測確率を10個に分ける(0~0.1, 0.1~0.2, ...)
calib_EB1 = zeros(1,nbin);
ans_EB1 = zeros(1,nbin);
cnt_EB1 = zeros(1,nbin);
ECE_EB1 = sum(abs(calib_EB1))/sum(cnt_EB1);
