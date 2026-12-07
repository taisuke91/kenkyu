% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);                        % EB1.m, MMGN.m, trandnorm.m など
addpath(fullfile(here, 'causal'));    % causal_methods.m など（causal/ の関数）

% Synthetic data with observed covariates that confound the treatment.
%   xtype = 'time' (default): time-varying covariates X_it with unit-specific
%       trends, effect X_it'*gamma; treated units have a large trend, so the
%       covariate term trends differently in the treated group.
%   xtype = 'unit': unit covariates X_i with time-varying effects X_i'*Gam_t.
% We vary gx, the strength of the covariate effect. Compare
%   DiD vs DiDX, DiDprobit vs DiDprobitX   (parallel vs conditional parallel trends)
%   EB2 vs EB3                             (constant vs covariate-dependent prior mean)
%   MMGN vs MMGN_FE, etc.                  (the *_FE methods use the covariates)

nmc = 100;
p = 1000;
q = 100;
r = 5;
d = 2;
max_rank = 10;
sigma = 1;
gxs = 0:0.5:2;

gopt = struct();
gopt.s = 1;                 % scale of the interactive (factor) part
gopt.a = 1;                 % scale of the unit effects alpha_i
gopt.b = 1;                 % scale of the time effects beta_t
gopt.sigma = sigma;
gopt.d = d;
gopt.xtype = 'time';        % 'time' (X_it'*gamma) or 'unit' (X_i'*Gam_t)
gopt.tau = 0.5;
gopt.conf = 1;
gopt.conf_on = 'covariate';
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
for ig=1:length(gxs)
    gopt.gx = gxs(ig);
    for mc=1:nmc
        fprintf('gx = %g, mc = %d\n', gxs(ig), mc);
        rng(mc);
        D = gen_causal_panel(p,q,r,gopt);
        res = causal_methods(D.Yobs,D.W,D.X,mopt);
        met = causal_metrics(res,D);
        R = causal_store(R,met,ig,mc,length(gxs),nmc);
    end
end
causal_summary(R,'gx',gxs);
% 結果は outputs/causal_varying_covariate_日時/ に保存する（movie_ordered.m などと同じ置き場所）
outdir = fullfile(here, 'outputs', ['causal_varying_covariate_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_varying_covariate.mat'),'R','gxs','gopt','mopt');
% 図と表も同じフォルダに保存する（順序版の export_sim_results と同じ並び。中身は causal/export_causal_results.m を参照）
export_causal_results(R, gxs, 'gx', 'causal_varying_covariate', 'outdir', outdir);
fprintf('保存先: %s\n', outdir);
