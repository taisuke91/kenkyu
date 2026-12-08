% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）

% Causal inference with ordinal panel data (synthetic data, one setting).
% Ordered probit version of causal_demo.m: k ordered categories, staggered
% adoption confounded through the interactive factor (parallel trends
% fail). The ATT on the category scale, mean(Y - E[Y(0)]), and the
% cumulative ATTs, mean(1{Y>=c} - P(Y(0)>=c)), are estimated by completing
% the category probabilities of Y(0) on the treated cells with each method.
% （関数は causal/ の *_ordered.m。手法の一覧は causal/causal_methods_ordered.m）

nmc = 100;
p = 1000;
q = 100;
r = 5;
k = 5;                      % number of categories
max_rank = 10;
sigma = 1;

gopt = struct();
gopt.s = 1;                 % scale of the interactive (factor) part
gopt.a = 1;                 % scale of the unit effects alpha_i
gopt.b = 1;                 % scale of the time effects beta_t
gopt.sigma = sigma;
gopt.tau = 0.5;             % treatment effect on the latent index
gopt.conf = 1;              % strength of confounding
gopt.conf_on = 'factor';    % 'factor' | 'level' | 'covariate'
gopt.frac_treated = 0.3;    % expected fraction of treated units
gopt.T0 = floor(q/2);       % adoption in periods T0+1,...,q
gopt.design = 'staggered';  % 'staggered' | 'block'
% gopt.theta = [...];       % thresholds (default: equal category frequencies under control)

mopt = struct();
mopt.sigma = sigma;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 30;          % EB: maximum number of EM iterations (EB_auto = true)
mopt.EB_auto = true;        % EB1/EB2/EB3: number of EM iterations chosen on a hold-out
mopt.ndraw = 200;           % posterior draws for the EB credible interval
mopt.burnin = 50;

R = struct();
for mc=1:nmc
    fprintf('mc = %d\n', mc);
    rng(mc);
    D = gen_causal_panel_ordered(p,q,r,k,gopt);
    res = causal_methods_ordered(D.Yobs,D.W,D.X,k,mopt);
    met = causal_metrics_ordered(res,D);
    R = causal_store_ordered(R,met,1,mc,1,nmc);
end
causal_summary_ordered(R,'conf',gopt.conf);
% 結果は outputs/causal_demo_ordered_日時/ に保存する
outdir = fullfile(here, 'outputs', ['causal_demo_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_demo_ordered.mat'),'R','gopt','mopt','k');
% 図と表も同じフォルダに保存する（二値版と同じ causal/export_causal_results.m）
export_causal_results(R, gopt.conf, 'conf', 'causal_demo_ordered', 'outdir', outdir);
fprintf('保存先: %s\n', outdir);
