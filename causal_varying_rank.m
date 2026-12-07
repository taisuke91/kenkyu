% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）

% Synthetic data: vary the rank r of the interactive factor part.
% DiD only uses the rank-2 additive structure a_i + b_t, whereas matrix
% completion methods use a general low-rank structure.

nmc = 100;
p = 1000;
q = 100;
rs = 1:2:15;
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
for ir=1:length(rs)
    r = rs(ir);
    for mc=1:nmc
        fprintf('r = %d, mc = %d\n', r, mc);
        rng(mc);
        D = gen_causal_panel(p,q,r,gopt);
        res = causal_methods(D.Yobs,D.W,D.X,mopt);
        met = causal_metrics(res,D);
        R = causal_store(R,met,ir,mc,length(rs),nmc);
    end
end
causal_summary(R,'r',rs);
% 結果は outputs/causal_varying_rank_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_varying_rank_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_varying_rank.mat'),'R','rs','gopt','mopt');
% 図と表も同じフォルダに保存する（順序版の export_sim_results と同じ並び。中身は causal/export_causal_results.m を参照）
export_causal_results(R, rs, 'r', 'causal_varying_rank', 'outdir', outdir, 'tableAt', 5);
fprintf('保存先: %s\n', outdir);
