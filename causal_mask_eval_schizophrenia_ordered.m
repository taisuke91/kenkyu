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

% Performance comparison on hidden Y(0) cells, real data: NIMH Schizophrenia
% Collaborative Study (causal/schizophrenia_ordinal4.csv, 4 levels; see
% causal_schizophrenia_ordered.m). The treatment starts after week 0 (only one
% pre-treatment period), so the placebo design is used:
%   the fraction frac of the placebo patients gets a fake treatment from week 1
%   (mask_near_treatment(...,'placebo',frac)); their observed Y(0) from then on
%   is hidden, predicted by the methods of ord_compare_methods and compared
%   with the actual categories (true effect = 0).
% frac = 0.5 is the placebo check of causal_schizophrenia_ordered.m.
% Output (collected over all hidden cells and repetitions):
%   - k x k table: of the cells with actual Y(0)=c, the share predicted as d
%     (soft: expected counts; hard: most probable category)
%   - flows actual Y(0) -> predicted Y(0)
%   - placebo ATT = mean(y - E_hat[Y(0)]) (true value 0, i.e. the bias),
%     accuracy, log loss, RPS
% The synthetic-data version is causal_mask_eval_synthetic_ordered.m.
%
% Output: outputs/causal_mask_eval_schizophrenia_ordered_日時/ (figures, CSV, .mat)

frac = 0.5;                 % fraction of the placebo patients with a fake treatment
nrep = 20;                  % repetitions
k = 4;
mask_type = 'placebo';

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

S = struct();
S.k = k;
S.data = 'schizophrenia';
S.mask = mask_type;
S.frac = frac;
S.nrep = nrep;
S.has_Y1 = false;            % 実データでは隠したセルの Y(1) は分からない
for rep=1:nrep
    fprintf('rep = %d/%d\n', rep, nrep);
    rng(rep);           % 手法の中で rng が呼ばれるので、偽の処置群を変えるため毎回置く
    [Wm,mask,info] = mask_near_treatment(Yobs,W,mask_type,frac);
    res = ord_compare_methods(Yobs,Wm,k,mopt);
    ev = mask & ~isnan(Yobs);
    y = Yobs(ev);                       % 隠した実際の Y(0)
    if rep == 1
        nm = fieldnames(res);
        S.names = nm;
        J = numel(nm);
        S.Csoft = zeros(k,k,nrep,J);
        S.Chard = zeros(k,k,nrep,J);
        S.acc = nan(J,nrep);
        S.logloss = nan(J,nrep);
        S.rps = nan(J,nrep);
        S.patt = nan(J,nrep);
        S.mae = nan(J,nrep);
        S.ncell = nan(1,nrep);
        S.npred = nan(J,nrep);
    end
    S.ncell(rep) = numel(y);
    for j=1:J
        P = reshape(res.(S.names{j}).pred,[],k);
        P = P(ev(:),:);
        ok = all(isfinite(P),2);                % 予測できないセル（観測のない個体など）は除く
        P = max(P(ok,:),1e-12);                 % causal_metrics_ordered と同じ扱い
        P = P./sum(P,2);
        yj = y(ok);
        [~,yh] = max(P,[],2);
        E = P*(1:k)';
        S.Csoft(:,:,rep,j) = ord_joint(yj,P,k);
        S.Chard(:,:,rep,j) = ord_joint(yj,yh,k);
        S.acc(j,rep) = mean(yh == yj);
        S.logloss(j,rep) = -mean(log(P(sub2ind(size(P),(1:numel(yj))',yj))));
        F = cumsum(P,2);
        S.rps(j,rep) = mean(sum((F(:,1:k-1)-((1:k-1) >= yj)).^2,2))/(k-1);
        S.patt(j,rep) = mean(yj-E);
        S.mae(j,rep) = mean(abs(yj-E));
        S.npred(j,rep) = numel(yj);
    end
end

outdir = fullfile(here, 'outputs', ['causal_mask_eval_schizophrenia_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_mask_eval_schizophrenia_ordered.mat'),'S','mopt');
export_mask_eval_ordered(S, outdir, 'causal_mask_eval_schizophrenia_ordered');
fprintf('保存先: %s\n', outdir);
