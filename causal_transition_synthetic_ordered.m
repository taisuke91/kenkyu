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
        'MaxNorm_ordered_FE', 'EB1_ordered_auto', 'EB2_ordered_auto'};
miss = need(cellfun(@(f) ~any(exist(f, 'file') == [2 3]), need));
if ~isempty(miss)
    error(['次の関数が見つかりません: %s\n（here = %s。選択した行だけを実行すると here = pwd になります。' ...
           'リポジトリのルートに cd するか、スクリプト全体を実行してください）'], strjoin(miss, ', '), here);
end

% ATT, bias, and the transitions Y(0) -> Y(1) on the treated cells
% (synthetic ordinal panel: both potential outcomes are known).
%
% For every repetition the data are generated with gen_causal_panel_ordered
% and the methods of ord_compare_methods predict P(Y(0)=c) on the treated
% cells. Collected over all treated cells and repetitions:
%   (a) ATT and bias = mean(ATT_hat - ATT) (ATT = sample ATT of the repetition), RMSE
%   (b) true transitions: count of cells with Y(0)=c and Y(1)=d,
%       shown as P(Y(1)=d | Y(0)=c) ("of the cells in category c, what
%       share moved to d") and as flows Y(0) -> Y(1)
%   (c) transitions implied by each method: the unknown Y(0) is replaced by
%       the predicted P_hat(Y(0)=c) (assign = 'soft': expected counts
%       sum_i P_hat_i(c) 1{Y_i(1)=d}) or by the most probable category
%       (assign = 'hard'); Y(1) is the observed outcome
%   (d) true Y(0) x predicted Y(0) (how the predicted categories are spread)
% Note: the methods predict only the distribution of Y(0) for each cell, not
% how Y(0) and Y(1) are coupled. The rows (predicted Y(0)) and the columns
% (observed Y(1)) of (c) can match the truth, but the table itself is not
% identified: even 'Oracle' (true P(Y(0)=c)) shows downward moves, while the
% truth has none when tau >= 0 (common noise for Y(0) and Y(1)).
%
% The real-data version is causal_transition_schizophrenia_ordered.m.
%
% Output: outputs/causal_transition_synthetic_ordered_日時/ (figures, CSV, .mat)

nmc = 20;                   % repetitions
p = 500;
q = 50;
r = 3;
k = 5;                      % number of categories
max_rank = 5;
assign = 'soft';            % 'soft' | 'hard'

gopt = struct();
gopt.s = 1;                 % scale of the interactive (factor) part
gopt.a = 1;                 % unit effects
gopt.b = 1;                 % time effects
gopt.tau = 0.5;             % treatment effect on the latent index
gopt.conf = 1;              % strength of confounding
gopt.conf_on = 'factor';    % 'factor' | 'level' | 'covariate'
gopt.frac_treated = 0.3;
gopt.T0 = floor(q/2);
gopt.design = 'staggered';

mopt = struct();              % 手法の設定（causal/ord_compare_methods.m）
mopt.max_rank = max_rank;
mopt.nmc_EB = 100;
mopt.iter_EB = 30;
mopt.EB_auto = true;
mopt.quiet = true;
mopt.methods = {'DiD','MaxNorm','TraceNorm','MMGN','EB1','EB2', ...
                'MaxNorm_FE','TraceNorm_FE','MMGN_FE'};

S = struct();
S.k = k;
S.assign = assign;
for mc=1:nmc
    fprintf('mc = %d/%d\n', mc, nmc);
    rng(mc);
    D = gen_causal_panel_ordered(p,q,r,k,gopt);
    res = ord_compare_methods(D.Yobs,D.W,k,mopt);
    % Oracle: 真の P(Y(0)=c)
    res.Oracle = struct('pred',D.P0);
    E0 = ord_mean(D.P0);
    tr = D.treated;
    res.Oracle.ATT = mean(D.Yobs(tr)-E0(tr));
    if mc == 1
        S.names = [{'Oracle'}; setdiff(fieldnames(res),{'Oracle'},'stable')];
        J = numel(S.names);
        S.ATT = nan(J,nmc);
        S.ATT_true = nan(1,nmc);
        S.Ttrue = zeros(k,k,nmc);
        S.That = zeros(k,k,nmc,J);
        S.C = zeros(k,k,nmc,J);
    end
    y0 = D.Y0(tr);
    y1 = D.Yobs(tr);                    % = D.Y1(tr)
    S.ATT_true(mc) = D.ATT;
    S.Ttrue(:,:,mc) = ord_joint(y0,y1,k);
    for j=1:J
        o = res.(S.names{j});
        P = reshape(o.pred,[],k);
        P = P(tr(:),:);
        if strcmp(assign,'hard')
            bad = ~all(isfinite(P),2);          % 予測できないセルは数えない
            [~,P] = max(P,[],2);
            P(bad) = NaN;
        end
        S.ATT(j,mc) = o.ATT;
        S.That(:,:,mc,j) = ord_joint(P,y1,k);
        S.C(:,:,mc,j) = ord_joint(y0,P,k);
    end
end

outdir = fullfile(here, 'outputs', ['causal_transition_synthetic_ordered_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
if ~isfolder(outdir)
    mkdir(outdir);
end
save(fullfile(outdir, 'results_causal_transition_synthetic_ordered.mat'),'S','gopt','mopt','p','q','r');
export_transition_ordered(S, outdir, 'causal_transition_synthetic_ordered');
fprintf('保存先: %s\n', outdir);
