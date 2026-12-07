% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）

% Causal inference with binary panel data (synthetic data, one setting).
% Units x periods, staggered adoption confounded through the interactive
% factor (parallel trends fail). The ATT is estimated by completing the
% control outcomes Y(0) on the treated cells with each method.

nmc = 100;
p = 1000;
q = 100;
r = 5;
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

mopt = struct();
mopt.sigma = sigma;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 20;
mopt.ndraw = 200;           % posterior draws for the EB credible interval
mopt.burnin = 50;

R = struct();
for mc=1:nmc
    fprintf('mc = %d\n', mc);
    rng(mc);
    D = gen_causal_panel(p,q,r,gopt);
    res = causal_methods(D.Yobs,D.W,D.X,mopt);
    met = causal_metrics(res,D);
    R = causal_store(R,met,1,mc,1,nmc);
end
causal_summary(R,'conf',gopt.conf);
% 結果は outputs/causal_demo_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_demo_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_demo.mat'),'R','gopt','mopt');
% 図と表も同じフォルダに保存する（順序版の export_sim_results と同じ並び。中身は causal/export_causal_results.m を参照）
export_causal_results(R, gopt.conf, 'conf', 'causal_demo', 'outdir', outdir);
fprintf('保存先: %s\n', outdir);
