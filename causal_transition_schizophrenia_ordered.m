% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);
addpath(genpath(fullfile(here, 'causal')));   % causal/ とその下の *_ordered_FE/
% 必要な関数が見つかるか確認する（見つからなければ、どこに何が足りないかを表示して止める）
need = {'gen_causal_panel_ordered', 'ord_compare_methods', 'did_ordered', 'ord_probs', ...
        'gen_causal_panel', 'newton_theta', 'MMGN_ordered_FE', 'TraceNorm_ordered_FE', ...
        'MaxNorm_ordered_FE', 'EB1_ordered_auto', 'EB2_ordered_auto', 'panel_from_long'};
miss = need(cellfun(@(f) ~any(exist(f, 'file') == [2 3]), need));
if ~isempty(miss)
    error(['次の関数が見つかりません: %s\n（here = %s。選択した行だけを実行すると here = pwd になります。' ...
           'リポジトリのルートに cd するか、スクリプト全体を実行してください）'], strjoin(miss, ', '), here);
end

% ATT and the transitions Y(0) -> Y(1) on the treated cells, real data:
% NIMH Schizophrenia Collaborative Study (causal/schizophrenia_ordinal4.csv,
% 437 patients x weeks 0,1,3,6, k = 4 levels; drug vs placebo, the treatment
% starts after week 0; see causal_schizophrenia_ordered.m).
%
% Y(0) is not observed on the treated cells, so the truth of the synthetic
% version (causal_transition_synthetic_ordered.m) is replaced by the
% randomized benchmark: for each treated cell (patient i, week t),
%   P_bench(Y(0)=c) = share of the placebo patients in category c in week t.
% Its ATT, mean(Y - sum_c c P_bench(c)), is the benchmark of
% causal_schizophrenia_ordered.m (difference in mean category by week).
%   (a) ATT of each method (ord_compare_methods: the treated cells are set to
%       NaN and P(Y(0)=c) is predicted there) and its difference from the benchmark
%   (b) transitions Y(0) -> Y(1): P_hat(Y(0)=c) (soft, expected counts) against
%       the observed Y(1), for the benchmark and for each method, shown as
%       P(Y(1)=d | Y(0)=c) and as flows
% Note: as in the synthetic version, only the rows (distribution of Y(0)) and
% the columns (observed Y(1)) of the tables can be compared; how Y(0) and Y(1)
% are coupled in each cell is not identified. The bias of the methods over
% repeated fake treatments is in causal_mask_eval_schizophrenia_ordered.m.
%
% Output: outputs/causal_transition_schizophrenia_ordered_日時/ (figures, CSV, .mat)

k = 4;

mopt = struct();              % 手法の設定（causal/ord_compare_methods.m）
mopt.max_rank = 2;          % q = 4 periods
mopt.nmc_EB = 100;
mopt.iter_EB = 30;
mopt.EB_auto = true;
mopt.quiet = true;
mopt.methods = {'DiD','MaxNorm','TraceNorm','MMGN','EB1','EB2', ...
                'MaxNorm_FE','TraceNorm_FE','MMGN_FE'};

A = readmatrix(fullfile(here, 'causal', 'schizophrenia_ordinal4.csv'));
[Yobs,W] = panel_from_long(A);
[p,q] = size(Yobs);
trt = any(W==1,2);                  % 薬の群
treated = (W==1) & ~isnan(Yobs);
ytr = Yobs(treated);
fprintf('units = %d (drug %d, placebo %d), periods = %d, treated cells = %d\n', ...
    p,nnz(trt),nnz(~trt),q,nnz(treated));

% ベンチマーク：同じ週のプラセボ群のカテゴリの割合を、処置セルの P(Y(0)=c) とする
Pb = zeros(p,q,k);
for t=1:q
    yc = Yobs(~trt,t);
    yc = yc(~isnan(yc));
    for c=1:k
        Pb(:,t,c) = mean(yc == c);
    end
end
Pb2 = reshape(Pb,[],k);
Pb2 = Pb2(treated(:),:);
S = struct();
S.k = k;
S.ntreated = numel(ytr);
S.bench = mean(ytr-Pb2*(1:k)');
S.bench_cum = zeros(k-1,1);
for c=2:k
    S.bench_cum(c-1) = mean((ytr >= c)-sum(Pb2(:,c:k),2));
end
S.Tbench = ord_joint(Pb2,ytr,k);
fprintf('benchmark ATT = %.4f\n',S.bench);

% 各手法：処置セルを NaN にして P(Y(0)=c) を予測する
rng(1);
res = ord_compare_methods(Yobs,W,k,mopt);
S.names = fieldnames(res);
J = numel(S.names);
S.ATT = nan(J,1);
S.ATT_cum = nan(k-1,J);
S.That = zeros(k,k,J);
S.npred = nan(J,1);
for j=1:J
    o = res.(S.names{j});
    P = reshape(o.pred,[],k);
    P = P(treated(:),:);
    S.ATT(j) = o.ATT;
    S.ATT_cum(:,j) = o.ATT_cum;
    S.That(:,:,j) = ord_joint(P,ytr,k);   % 予測できないセル（NaN）は数えない
    S.npred(j) = o.n_pred;
end

outdir = fullfile(here, 'outputs', ['causal_transition_schizophrenia_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_transition_schizophrenia_ordered.mat'),'S','res','mopt');
export_transition_real_ordered(S, outdir, 'causal_transition_schizophrenia_ordered');
fprintf('保存先: %s\n', outdir);
