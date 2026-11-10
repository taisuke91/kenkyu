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
max_rank = 10; %rankは恣意的に決める
sigma = 1;

% MaxNorm_ordered
t0 = tic;
[pred_Max_ordered,Mhat_Max_ordered,rank_Max_ordered,theta_Max_ordered] = MaxNorm_ordered(Y,5,ind_omega,sigma,max_rank);
time_Max = toc(t0);

%TraceNorm_ordered
t0 = tic;
[pred_Trace_ordered,Mhat_Trace_ordered,rank_Trace_ordered,theta_Trace_ordered] = TraceNorm_ordered(Y,5,ind_omega,sigma,max_rank);
time_Trace = toc(t0);

%MMGN_ordered
t0 = tic;
[pred_MMGN_ordered,Mhat_MMGN_ordered,rank_MMGN_ordered,theta_MMGN_ordered] = MMGN_ordered(Y,5,ind_omega,sigma,max_rank);
time_MMGN = toc(t0);

% EB1_ordered
t0 = tic;
[SIGMA1_ordered,pred_EB1_ordered,cnt1_ordered, theta1] = EB1_ordered_auto(Y,100,30,5);
time_EB1_ordered = toc(t0);

% EB2_ordered
t0 = tic;
[mu2_ordered,SIGMA2_ordered,pred_EB2_ordered,cnt2_ordered, theta2] = EB2_ordered_auto(Y,100,30,5);
time_EB2_ordered = toc(t0);


pred_loss_Max_ordered = zeros(p,q);
pred_loss_Trace_ordered = zeros(p,q);
pred_loss_MMGN_ordered = zeros(p,q);
pred_loss_EB1_ordered = zeros(p,q);
pred_loss_EB2_ordered = zeros(p,q);


for i=1:p
    for j=1:q
        if Y0(i,j) > 0
            pred_loss_Max_ordered(i,j) = -log(pred_Max_ordered(i,j,Y0(i,j)));
            pred_loss_Trace_ordered(i,j) = -log(pred_Trace_ordered(i,j,Y0(i,j)));
            pred_loss_MMGN_ordered(i,j) = -log(pred_MMGN_ordered(i,j,Y0(i,j)));
            pred_loss_EB1_ordered(i,j) = -log(pred_EB1_ordered(i,j,Y0(i,j)));
            pred_loss_EB2_ordered(i,j) = -log(pred_EB2_ordered(i,j,Y0(i,j)));
        end
    end
end

pred_obs_Max_ordered = mean(pred_loss_Max_ordered(obs==1));
pred_unobs_Max_ordered = mean(pred_loss_Max_ordered(obs==0 & obs0==1));
pred_obs_Trace_ordered = mean(pred_loss_Trace_ordered(obs==1));
pred_unobs_Trace_ordered = mean(pred_loss_Trace_ordered(obs==0 & obs0==1));
pred_obs_MMGN_ordered = mean(pred_loss_MMGN_ordered(obs==1));
pred_unobs_MMGN_ordered = mean(pred_loss_MMGN_ordered(obs==0 & obs0==1));
pred_obs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==1));
pred_unobs_EB1_ordered = mean(pred_loss_EB1_ordered(obs==0 & obs0==1));
pred_obs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==1));
pred_unobs_EB2_ordered = mean(pred_loss_EB2_ordered(obs==0 & obs0==1));


[~, yhat_Max_ordred] = max(pred_Max_ordered, [], 3);
accuracy_Max_ordered = mean(yhat_Max_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat_Trace_ordred] = max(pred_Trace_ordered, [], 3);
accuracy_Trace_ordered = mean(yhat_Trace_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat_MMGN_ordred] = max(pred_MMGN_ordered, [], 3);
accuracy_MMGN_ordered = mean(yhat_MMGN_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat1_ordred] = max(pred_EB1_ordered, [], 3);
accuracy_EB1_ordered = mean(yhat1_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));
[~, yhat2_ordred] = max(pred_EB2_ordered, [], 3);
accuracy_EB2_ordered = mean(yhat2_ordred(obs==0 & obs0==1) == Y0(obs==0 & obs0==1));


result_Max_ordered = zeros(5,5);
result_Trace_ordered = zeros(5,5);
result_MMGN_ordered = zeros(5,5);
result_EB1_ordered = zeros(5,5);
result_EB2_ordered = zeros(5,5);

for i=1:5 %observed value
    for j = 1:5
        temp = pred_Max_ordered(:,:,j);
        result_Max_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_Trace_ordered(:,:,j);
        result_Trace_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_MMGN_ordered(:,:,j);
        result_MMGN_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_EB1_ordered(:,:,j);
        result_EB1_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));

        temp = pred_EB2_ordered(:,:,j);
        result_EB2_ordered(i,j) = mean(temp(Y0 == i & obs==0 & obs0==1));
    end
end


% ECE：累積予測確率 P(Y<=c) をビンに分け、テストセルで「予測の和」と「実際の数」の差を求める（calib_ordered.m）
nbin = 10; %予測確率を10個に分ける(0~0.1, 0.1~0.2, ...)
test = (obs == 0 & obs0 == 1);   % テストセル（データはあるが、学習に使っていないもの）
C = calib_ordered(pred_Max_ordered,   Y0, test, nbin);
ECE_Max   = C.ECE';  ECE_Max_mean   = C.ECE_mean;
C = calib_ordered(pred_Trace_ordered, Y0, test, nbin);
ECE_Trace = C.ECE';  ECE_Trace_mean = C.ECE_mean;
C = calib_ordered(pred_MMGN_ordered,  Y0, test, nbin);
ECE_MMGN  = C.ECE';  ECE_MMGN_mean  = C.ECE_mean;
C = calib_ordered(pred_EB1_ordered,   Y0, test, nbin);
ECE_EB1   = C.ECE';  ECE_EB1_mean   = C.ECE_mean;
C = calib_ordered(pred_EB2_ordered,   Y0, test, nbin);
ECE_EB2   = C.ECE';  ECE_EB2_mean   = C.ECE_mean;

%% ===================== 結果の保存（表とグラフ） =====================
% 保存先：このファイルと同じフォルダの outputs の中に、実行した日時のフォルダを作る
%   例）outputs/movie_ordered_20261020_1530/
% 中身は export_results_ordered.m の説明を参照
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
outdir = fullfile(here, 'outputs', ['movie_ordered' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);

R = struct();
R.dataset = 'MovieLens100K';
R.k       = 5;
R.nbin    = nbin;
R.Y0      = Y0;
R.obs     = obs;
R.obs0    = obs0;
R.names   = {'MaxNorm', 'TraceNorm', 'MMGN', 'EB1', 'EB2'};
R.pred    = {pred_Max_ordered, pred_Trace_ordered, pred_MMGN_ordered, pred_EB1_ordered, pred_EB2_ordered};
R.time    = [time_Max, time_Trace, time_MMGN, time_EB1_ordered, time_EB2_ordered];
R.rank    = [rank_Max_ordered, rank_Trace_ordered, rank_MMGN_ordered, NaN, NaN];
% EB で選んだ EM の回数 T*（比較手法は NaN）
R.iter    = [NaN, NaN, NaN, cnt1_ordered, cnt2_ordered];
R.theta   = {theta_Max_ordered, theta_Trace_ordered, theta_MMGN_ordered, theta1, theta2};

S = export_results_ordered(R, outdir);

% 上で計算した ECE と同じ値になっているかの確認（差が 1e-10 程度なら OK）
fprintf('ECE の差（上の計算との比較）: %g\n', ...
    max(abs(S.ECE_mean - [ECE_Max_mean; ECE_Trace_mean; ECE_MMGN_mean; ECE_EB1_mean; ECE_EB2_mean])));

% 生の結果（予測確率など）も保存する。あとで図を作り直すときに使う。
% 予測確率が 5 手法分あるので数百 MB になる。いらなければ次の 2 行をコメントアウト
%save(fullfile(outdir, 'raw_results.mat'), 'R', 'Mhat_Max_ordered', 'Mhat_Trace_ordered', 'Mhat_MMGN_ordered', ...
%    'SIGMA1_ordered', 'mu2_ordered', 'SIGMA2_ordered', 'cnt1_ordered', 'cnt2_ordered', '-v7.3');
