% パスは、このファイルのあるフォルダ（リポジトリのルート）を基準にする。
% 今いるフォルダがどこでも（ルートでも causal/ でも）cd せずに動く。
here = fileparts(mfilename('fullpath'));
if isempty(here)            % 選択した行だけを実行したときなど
    here = pwd;
end
addpath(genpath(fullfile(here, 'comparison_methods')));
addpath(here);
addpath(fullfile(here, 'causal'));

% Performance comparison on hidden Y(0) cells close to the treated cells.
% Some observed Y(0) cells near the Y(1) cells are hidden (mask_near_treatment),
% the methods of ord_compare_methods predict P(Y(0)=c) there, and the
% predictions are compared with the actual categories:
%   mask = 'pre'      the fraction frac of the pre-treatment periods of each
%                     treated unit that are closest to its adoption
%                     (at least one pre period stays observed)
%   mask = 'placebo'  the fraction frac of the never-treated units gets a fake
%                     adoption time (drawn from those of the treated units)
% Output (collected over all hidden cells and repetitions):
%   - k x k table: of the cells with actual Y(0)=c, the share predicted as d
%     (soft: expected counts sum_i 1{y_i=c} P_hat_i(d); hard: most probable category)
%   - flows actual Y(0) -> predicted Y(0)
%   - placebo ATT = mean(y - E_hat[Y(0)]) (true value 0, i.e. the bias),
%     accuracy, log loss, RPS
%   - synthetic data only (Y(1) is known everywhere): transitions Y(0) -> Y(1)
%     on the hidden cells, true and with the predicted Y(0)
% data = 'schizophrenia': only one pre-treatment period, so use mask = 'placebo'
% (frac = 0.5 is the placebo check of causal_schizophrenia_ordered.m).
%
% Output: outputs/causal_mask_eval_ordered_日時/ (figures, CSV, .mat)

data = 'synthetic';         % 'synthetic' | 'schizophrenia'
mask_type = 'pre';          % 'pre' | 'placebo'
frac = 0.3;                 % fraction hidden
nrep = 10;                  % repetitions

% 人工データの設定（causal_transition_ordered.m と同じ）
p = 500;
q = 50;
r = 3;
k = 5;
gopt = struct();
gopt.s = 1;
gopt.a = 1;
gopt.b = 1;
gopt.tau = 0.5;
gopt.conf = 1;
gopt.conf_on = 'factor';
gopt.frac_treated = 0.3;
gopt.T0 = floor(q/2);
gopt.design = 'staggered';

mopt = struct();              % 手法の設定（causal/ord_compare_methods.m）
mopt.max_rank = 5;
mopt.nmc_EB = 100;
mopt.iter_EB = 30;
mopt.EB_auto = true;
mopt.quiet = true;
mopt.methods = {'DiD','MaxNorm','TraceNorm','MMGN','EB1','EB2', ...
                'MaxNorm_FE','TraceNorm_FE','MMGN_FE'};

if strcmp(data,'schizophrenia')
    A = readmatrix(fullfile(here, 'causal', 'schizophrenia_ordinal4.csv'));
    [Yreal,Wreal] = panel_from_long(A);
    k = 4;
    mopt.max_rank = 2;          % q = 4 periods
end

S = struct();
S.k = k;
S.data = data;
S.mask = mask_type;
S.frac = frac;
S.nrep = nrep;
S.has_Y1 = strcmp(data,'synthetic');
for rep=1:nrep
    fprintf('rep = %d/%d\n', rep, nrep);
    rng(rep);
    if strcmp(data,'synthetic')
        D = gen_causal_panel_ordered(p,q,r,k,gopt);
        Yobs = D.Yobs;
        W = D.W;
    else
        Yobs = Yreal;
        W = Wreal;
    end
    [Wm,mask,info] = mask_near_treatment(Yobs,W,mask_type,frac);
    res = ord_compare_methods(Yobs,Wm,k,mopt);
    ev = mask & ~isnan(Yobs);
    y = Yobs(ev);                       % 隠した実際の Y(0)
    if S.has_Y1
        res.Oracle = struct('pred',D.P0);
        y1 = D.Y1(ev);
    end
    if rep == 1
        nm = fieldnames(res);
        if S.has_Y1
            nm = [{'Oracle'}; setdiff(nm,{'Oracle'},'stable')];
        end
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
        if S.has_Y1
            S.Ttrue = zeros(k,k,nrep);
            S.That = zeros(k,k,nrep,J);
        end
    end
    S.ncell(rep) = numel(y);
    if S.has_Y1
        S.Ttrue(:,:,rep) = ord_joint(y,y1,k);
    end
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
        if S.has_Y1
            S.That(:,:,rep,j) = ord_joint(P,y1(ok),k);
        end
    end
end

outdir = fullfile(here, 'outputs', ['causal_mask_eval_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_mask_eval_ordered.mat'),'S','gopt','mopt');
export_mask_eval_ordered(S, outdir, 'causal_mask_eval_ordered');
fprintf('保存先: %s\n', outdir);
