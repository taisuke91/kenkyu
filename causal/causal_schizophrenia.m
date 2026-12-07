addpath(genpath('./../comparison_methods'));
addpath('./..');
rng('default');

% Real data with a randomized treatment:
% NIMH Schizophrenia Collaborative Study (Hedeker and Gibbons, 2006).
% 437 patients x weeks 0,1,3,6; drug (3 drugs pooled) vs placebo,
% treatment starts after week 0 (block design, one pre-treatment period).
%
% Input file (long format, one header row): unit,time,y,w
%   y: severity of illness, 4 ordered levels (1 = normal/borderline, ...,
%      4 = severely/extremely ill). The methods are for binary outcomes,
%      so y is dichotomized as 1{y >= cut}.
%
% (0) Benchmark: because the treatment is randomized, the difference in
%     means between drug and placebo patients in the same week estimates
%     the ATT without bias.
% (1) ATT of the actual treatment with every method (EB: credible interval),
%     compared with the benchmark.
% (2) Placebo check: half of the placebo patients are chosen at random and
%     marked as "treated" from week 1 (true effect = 0). The predictions of
%     Y(0) on these cells are compared with the observed outcomes, and the
%     placebo ATT should be close to 0. Repeated n_placebo times.

datafile = 'schizophrenia_ordinal4.csv';
cut = 3;            % y >= 3 (markedly ill or worse) -> 1
max_rank = 2;       % only q = 4 periods
n_placebo = 20;     % repetitions of the placebo check

mopt = struct();
mopt.sigma = 1;
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 50;
mopt.ndraw = 200;
mopt.burnin = 50;

if exist('readmatrix','file')
    A = readmatrix(datafile);
else
    A = dlmread(datafile,',',1,0);
end
A(:,3) = double(A(:,3) >= cut);
[Yobs,W,X] = panel_from_long(A);
[p,q] = size(Yobs);
trt = any(W==1,2);
fprintf('units = %d (drug %d, placebo %d), periods = %d, treated cells = %d\n', ...
    p,nnz(trt),nnz(~trt),q,nnz(W==1));

% (0) benchmark from the randomization
treated = (W==1) & ~isnan(Yobs);
cm = zeros(1,q);
for t=1:q
    yc = Yobs(~trt,t);
    cm(t) = mean(yc(~isnan(yc)));
end
CM = ones(p,1)*cm;
bench = mean(Yobs(treated)-CM(treated));
fprintf('benchmark ATT (difference in means by week) = %.4f\n',bench);

% (1) ATT of the actual treatment
res = causal_methods(Yobs,W,X,mopt);
names = fieldnames(res);
fprintf('\n===== ATT of the actual treatment (benchmark %.4f) =====\n',bench);
for k=1:numel(names)
    o = res.(names{k});
    fprintf('%-13s ATT = %8.4f   diff = %8.4f   95%% CI = [%8.4f, %8.4f]   rank = %3g   time = %.2f\n', ...
        names{k},o.ATT,o.ATT-bench,o.ci(1),o.ci(2),o.rank,o.time);
end

% (2) placebo check within the placebo group
ctrl = find(~trt);
Ycontrol = Yobs;
Ycontrol(W==1) = NaN;
popt = mopt;
popt.ndraw = 100;
R = struct();
for rep=1:n_placebo
    fake = ctrl(randperm(numel(ctrl),floor(numel(ctrl)/2)));
    Wpl = zeros(p,q);
    Wpl(fake,2:q) = 1;
    res_pl = causal_methods(Ycontrol,Wpl,X,popt);
    Dpl = struct();
    Dpl.treated = (Wpl==1) & ~isnan(Ycontrol);
    Dpl.ATT = 0;
    Dpl.Y0 = Ycontrol;
    met_pl = causal_metrics(res_pl,Dpl);
    R = causal_store(R,met_pl,1,rep,1,n_placebo);
    fprintf('placebo %d/%d done\n',rep,n_placebo);
end
fprintf('\n===== placebo check (true ATT = 0, %d repetitions) =====\n',n_placebo);
causal_summary(R,'cut',cut);
save('results_causal_schizophrenia.mat','res','bench','R','mopt','cut');
