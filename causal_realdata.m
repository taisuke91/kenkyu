% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）
rng('default');

% Causal inference on a real binary panel.
%
% Input file (long format, comma separated, one header row):
%   unit,time,y,w[,x1,...,xd]
%     unit: unit id, time: period, y: binary outcome (0/1, NaN if missing),
%     w: treatment (0/1; staggered adoption expected), x1..xd: unit covariates
%
% (1) ATT of the actual treatment with every method (EB: 95% credible interval)
% (2) Placebo check: the k_placebo periods before adoption of each treated
%     unit are treated as fake treatment periods (true effect = 0). The
%     predictions of Y(0) there are compared with the observed outcomes
%     (log loss, accuracy, ECE as in movielens.m) and the placebo ATT
%     should be close to 0.
% If panel.csv does not exist, the MovieLens user x week activity panel
% (real data without treatment) is used and only the placebo check is run.

datafile = fullfile(here, 'causal', 'panel.csv');   % 実データは causal/panel.csv に置く
max_rank = 10;
sigma = 1;
k_placebo = 5;

mopt = struct();
mopt.sigma = sigma;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 20;
mopt.ndraw = 200;
mopt.burnin = 50;

if exist(datafile,'file')
    if exist('readmatrix','file')
        A = readmatrix(datafile);
    else
        A = dlmread(datafile,',',1,0);
    end
    [Yobs,W,X] = panel_from_long(A);
else
    disp('panel.csv not found: using the MovieLens user x week activity panel (placebo check only).');
    [Yobs,W,X] = movielens_activity_panel(fullfile(here, 'movielens100K')); %movielensからpanal dataを作成
end
p = size(Yobs,1);
q = size(Yobs,2);
fprintf('units = %d, periods = %d, treated cells = %d\n',p,q,nnz(W==1));

% (1) ATT of the actual treatment
res = struct();
if any(W(:)==1)
    res = causal_methods(Yobs,W,X,mopt);
    names = fieldnames(res);
    fprintf('\n===== ATT of the actual treatment =====\n');
    for k=1:numel(names)
        o = res.(names{k});
        fprintf('%-13s ATT = %8.4f   95%% CI = [%8.4f, %8.4f]   time = %.2f\n', ...
            names{k},o.ATT,o.ci(1),o.ci(2),o.time);
    end
end

% (2) placebo check
Wpl = placebo_assign(W,k_placebo);
Ycontrol = Yobs;
Ycontrol(W==1) = NaN;
res_pl = causal_methods(Ycontrol,Wpl,X,mopt);
Dpl = struct();
Dpl.treated = (Wpl==1) & ~isnan(Ycontrol);
Dpl.ATT = 0;
Dpl.Y0 = Ycontrol;
met_pl = causal_metrics(res_pl,Dpl);
R = causal_store(struct(),met_pl,1,1,1,1);
fprintf('\n===== placebo check (true ATT = 0) =====\n');
causal_summary(R,'k_placebo',k_placebo);
% 結果は outputs/causal_realdata_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_realdata_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_realdata.mat'),'res','R','mopt','k_placebo');
% 図と表も保存する：実際の処置の ATT は outdir に、プラセボ検査は outdir/placebo に
% （中身は causal/export_causal_att.m と causal/export_causal_results.m を参照）
if ~isempty(fieldnames(res))
    export_causal_att(res, outdir, 'causal_realdata');
end
export_causal_results(R, k_placebo, 'k_placebo', 'causal_realdata_placebo', ...
                      'outdir', fullfile(outdir, 'placebo'));
fprintf('保存先: %s\n', outdir);
