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

% Real data with a randomized treatment, ordinal outcome
% (ordinal version of causal/causal_schizophrenia.m; the 4 levels are used as they are):
% NIMH Schizophrenia Collaborative Study (Hedeker and Gibbons, 2006).
% 437 patients x weeks 0,1,3,6; drug (3 drugs pooled) vs placebo,
% treatment starts after week 0 (block design, one pre-treatment period).
%
% Input file causal/schizophrenia_ordinal4.csv (long format, one header row): unit,time,y,w
%   y: severity of illness, 1 = normal/borderline, 2 = mildly/moderately,
%      3 = markedly, 4 = severely/extremely ill
%
% (0) Benchmark: because the treatment is randomized, the difference
%     between drug and placebo patients in the same week (mean category,
%     and P(y >= c)) estimates the ATT without bias.
% (1) ATT and cumulative ATTs of the actual treatment with every method
%     (EB: credible interval), compared with the benchmark.
% (2) Placebo check: half of the placebo patients are chosen at random and
%     marked as "treated" from week 1 (true effect = 0). The predicted
%     category probabilities of Y(0) on these cells are compared with the
%     observed categories (log loss, accuracy, ECE, RPS), and the placebo
%     ATT should be close to 0. Repeated n_placebo times.

datafile = fullfile(here, 'causal', 'schizophrenia_ordinal4.csv');
k = 4;
max_rank = 2;       % only q = 4 periods
n_placebo = 20;     % repetitions of the placebo check

mopt = struct();
mopt.sigma = 1;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 50;
mopt.EB_auto = true;
mopt.ndraw = 200;
mopt.burnin = 50;

A = readmatrix(datafile);
[Yobs,W,X] = panel_from_long(A);
[p,q] = size(Yobs);
trt = any(W==1,2);
fprintf('units = %d (drug %d, placebo %d), periods = %d, treated cells = %d\n', ...
    p,nnz(trt),nnz(~trt),q,nnz(W==1));

% (0) benchmark from the randomization
treated = (W==1) & ~isnan(Yobs);
ytr = Yobs(treated);
cm = zeros(1,q);
cs = zeros(k-1,q);
for t=1:q
    yc = Yobs(~trt,t);
    yc = yc(~isnan(yc));
    cm(t) = mean(yc);
    for c=2:k
        cs(c-1,t) = mean(yc >= c);
    end
end
CM = ones(p,1)*cm;
bench = mean(ytr-CM(treated));
bench_cum = zeros(k-1,1);
for c=2:k
    CS = ones(p,1)*cs(c-1,:);
    bench_cum(c-1) = mean((ytr >= c)-CS(treated));
end
fprintf('benchmark ATT (difference in mean category by week) = %.4f\n',bench);
fprintf('benchmark cumulative ATTs P(y>=c), c=2..%d: %s\n',k,mat2str(bench_cum',4));

% (1) ATT of the actual treatment
res = causal_methods_ordered(Yobs,W,X,k,mopt);
names = fieldnames(res);
fprintf('\n===== ATT of the actual treatment (benchmark %.4f) =====\n',bench);
for j=1:numel(names)
    o = res.(names{j});
    fprintf('%-13s ATT = %8.4f   diff = %8.4f   95%% CI = [%8.4f, %8.4f]   cum.err = %.4f   rank = %3g   time = %.2f\n', ...
        names{j},o.ATT,o.ATT-bench,o.ci(1),o.ci(2),mean(abs(o.ATT_cum-bench_cum)),o.rank,o.time);
end

% (2) placebo check within the placebo group
ctrl = find(~trt);
Ycontrol = Yobs;
Ycontrol(W==1) = NaN;
popt = mopt;
popt.ndraw = 100;
R = struct();
for rep=1:n_placebo
    fprintf('placebo %d/%d\n',rep,n_placebo);
    % 繰り返しごとに乱数の種を置く。手法の中（*_auto, ord_split など）で rng(seed) が
    % 呼ばれるため、置かないと 2 回目以降の偽の処置群がすべて同じになる
    rng(rep);
    fake = ctrl(randperm(numel(ctrl),floor(numel(ctrl)/2)));
    Wpl = zeros(p,q);
    Wpl(fake,2:q) = 1;
    res_pl = causal_methods_ordered(Ycontrol,Wpl,X,k,popt);
    Dpl = struct();
    Dpl.treated = (Wpl==1) & ~isnan(Ycontrol);
    Dpl.ATT = 0;
    Dpl.ATT_cum = zeros(k-1,1);
    Dpl.Y0 = Ycontrol;
    met_pl = causal_metrics_ordered(res_pl,Dpl);
    R = causal_store_ordered(R,met_pl,1,rep,1,n_placebo);
end
fprintf('\n===== placebo check (true ATT = 0, %d repetitions) =====\n',n_placebo);
causal_summary_ordered(R,'k',k);

outdir = fullfile(here, 'outputs', ['causal_schizophrenia_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_schizophrenia_ordered.mat'),'res','bench','bench_cum','R','mopt','k');
% 実際の処置の ATT は outdir に、プラセボ検査は outdir/placebo に保存する
export_causal_att(res, outdir, 'causal_schizophrenia_ordered');
export_causal_results(R, k, 'k', 'causal_schizophrenia_ordered_placebo', ...
                      'outdir', fullfile(outdir, 'placebo'));
fprintf('保存先: %s\n', outdir);
