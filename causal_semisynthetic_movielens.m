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

% Semi-synthetic causal study on MovieLens (data construction as in movielens.m).
% The real binary ratings (rating >= 4) are used as the control outcomes
% Y(0): rows (movies) = units, columns (users) = "periods" (the column
% order only defines the structured missing pattern; it is not time).
% A staggered treatment confounded by the leading latent factor of the rows
% is assigned (strength conf; conf = 0 is random) and a known effect delta
% is injected (Y1 = max(Y0, Bernoulli(delta))).
% Note: for these imputation estimators ATT_hat - ATT = mean(Y0 - pred) over
% the treated cells does not depend on delta (Y1 on the treated cells is
% never used for the imputation), so the errors are the same as in a
% placebo study (delta = 0); we therefore vary the confounding strength.
% The predictions of Y(0) on the treated cells are compared with the real
% ratings (log loss, accuracy, ECE as in movielens.m) and the ATT estimate
% with the known true ATT.

movie = dlmread(fullfile(here, 'movielens100K'));
Y0 = zeros(max(movie(:,2)),max(movie(:,1)));
obs0 = zeros(max(movie(:,2)),max(movie(:,1)));
for i=1:size(movie,1)
    if movie(i,3)>=4
        Y0(movie(i,2),movie(i,1)) = 1;
    else
        Y0(movie(i,2),movie(i,1)) = 0;
    end
    obs0(movie(i,2),movie(i,1)) = 1;
end
tmp = sum(obs0,2)>=5; %評価が少ない映画を除く（movielens.m と同じ）
Y0 = Y0(tmp,:);
obs0 = obs0(tmp,:);
Y0(obs0==0) = NaN;
p = size(Y0,1);
q = size(Y0,2);
max_rank = 10;
sigma = 1;

nmc = 10;                   % number of random treatment assignments
confs = [0 1 2];            % strength of confounding (0 = random assignment)
delta = 0.1;                % injected effect (0 = placebo)
conf_on = 'factor';         % 'factor' | 'level'
frac_treated = 0.3;
T0 = floor(q/2);
design = 'staggered';

mopt = struct();
mopt.sigma = sigma;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 20;
mopt.ndraw = 200;
mopt.burnin = 50;

R = struct();
for ic=1:length(confs)
    for mc=1:nmc
        fprintf('conf = %g, mc = %d\n', confs(ic), mc);
        rng(mc);
        [Yobs,W,D] = semisyn_assign(Y0,confs(ic),conf_on,frac_treated,T0,design,delta);
        res = causal_methods(Yobs,W,[],mopt);
        met = causal_metrics(res,D);
        R = causal_store(R,met,ic,mc,length(confs),nmc);
    end
end
causal_summary(R,'conf',confs);
% 結果は outputs/causal_semisynthetic_movielens_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_semisynthetic_movielens_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_semisynthetic_movielens.mat'),'R','confs','delta','conf_on','mopt');
% 図と表も同じフォルダに保存する（順序版の export_sim_results と同じ並び。中身は causal/export_causal_results.m を参照）
export_causal_results(R, confs, 'conf', 'causal_semisynthetic_movielens', 'outdir', outdir, 'tableAt', 1);
fprintf('保存先: %s\n', outdir);
