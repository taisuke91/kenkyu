addpath(genpath('./comparison_methods'));
rng('default');

jester_data = readmatrix('jester-data-1.xls'); %xlsを読み込む 1列目は評価した個数, 99は評価していない-10から10ぐらい
Y0 = jester_data(:,2:end);
Y0(Y0==99) = NaN;
Y0((-10 <= Y0) < -6) = 1;
Y0((-6 <= Y0) < -2) = 2;
Y0((-2 <= Y0) < 2) = 3;
Y0((2 <= Y0) < 6) = 4;
Y0((6 <= Y0) <= 10) = 5;
obs0 = ~isnan(Y0);
p = size(Y0,1);
q = size(Y0,2);

%学習データを0.5の確率で抽出して、学習用のデータY,obsを作成する。
obs = double(obs0==1 & rand(p,q)<.5); %条件を満たすものを1に、そうでないものを0に
Y = Y0;
Y(obs==0) = NaN;
ind_omega = obs(:); %omegaの集合(indicator)
max_rank = 10;
sigma = 1;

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


pred_loss_EB1_ordered = zeros(p,q);
pred_loss_EB2_ordered = zeros(p,q);

for i=1:p
    for j=1:q
        if Y0(i,j) > 0
            pred_loss_EB1_ordered(i,j) = -log(pred_EB1_ordered(i,j,Y0(i,j)));
            pred_loss_EB2_ordered(i,j) = -log(pred_EB2_ordered(i,j,Y0(i,j)));
        end
    end
end

pred_obs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==1));
pred_unobs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==0 & obs0==1));
pred_obs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==1));
pred_unobs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==0 & obs0==1));


[~, yhat1_ordred] = max(pred_EB1_ordered, [], 3);
accuracy_EB1_ordered = mean(yhat1_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat2_ordred] = max(pred_EB2_ordered, [], 3);
accuracy_EB2_ordered = mean(yhat2_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));

result_EB1_ordered = zeros(5,5);
result_EB2_ordered = zeros(5,5);

for i=1:5 %observed value
    for j = 1:5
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
