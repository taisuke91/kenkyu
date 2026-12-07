% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）

% Synthetic data: vary the number of units p (rows).
% The EB methods treat the rows as i.i.d. draws, so a larger p gives a
% better estimate of SIGMA (stronger benefit of shrinkage).

nmc = 100;
ps = 200:200:1000;
q = 100;
r = 5;
max_rank = 10;
sigma = 1;

gopt = struct();
gopt.s = 1;                 % scale of the interactive (factor) part
gopt.a = 1;                 % scale of the unit effects alpha_i
gopt.b = 1;                 % scale of the time effects beta_t
gopt.sigma = sigma;
gopt.tau = 0.5;
gopt.conf = 1;
gopt.conf_on = 'factor';
gopt.frac_treated = 0.3;
gopt.T0 = floor(q/2);
gopt.design = 'staggered';

mopt = struct();
mopt.sigma = sigma;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 20;
mopt.ndraw = 200;
mopt.burnin = 50;

R = struct();
for ip=1:length(ps)
    p = ps(ip);
    for mc=1:nmc
        fprintf('p = %d, mc = %d\n', p, mc);
        rng(mc);
        D = gen_causal_panel(p,q,r,gopt);
        res = causal_methods(D.Yobs,D.W,D.X,mopt);
        met = causal_metrics(res,D);
        R = causal_store(R,met,ip,mc,length(ps),nmc);
    end
end
causal_summary(R,'p',ps);
% 結果は outputs/causal_varying_p_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_varying_p_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_varying_p.mat'),'R','ps','gopt','mopt');
% 図と表も同じフォルダに保存する（順序版の export_sim_results と同じ並び。中身は causal/export_causal_results.m を参照）
export_causal_results(R, ps, 'p', 'causal_varying_p', 'outdir', outdir, 'tableAt', 1000);
fprintf('保存先: %s\n', outdir);
