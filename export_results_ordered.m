function S = export_results_ordered(R, outdir)
% 順序データの行列補完の結果を、論文（EB 1bit matrix completion）と同じ形の表とグラフにして保存する。
% movie_test.m（MovieLens）と jester_ordered.m（Jester）のどちらからでも使える。
%
% --INPUTS--
% R : 構造体。次のフィールドを持つ
%     dataset : データの名前（例 'MovieLens100K'）。図のタイトルとファイルに使う
%     names   : 手法の名前（1×J の cell。例 {'MaxNorm','TraceNorm','MMGN','EB1','EB2'}）
%     pred    : 予測確率（1×J の cell。それぞれ p×q×k、pred(i,j,c) = P(Y_ij = c)）
%     time    : 計算時間（1×J、秒）
%     rank    : 選ばれたランク（1×J。ない手法は NaN）
%     iter    : EM の回数（1×J。ない手法は NaN。省略してよい）
%     theta   : 推定した閾値（1×J の cell。ない手法は []）
%     Y0      : 元のデータ（p×q、1..k。観測なしは 0）
%     obs     : 学習に使った観測（p×q、1 か 0）
%     obs0    : 元のデータの観測（p×q、1 か 0）
%     k       : カテゴリの数
%     nbin    : ECE と信頼性図のビンの数（論文は 10）
% outdir : 保存先のフォルダ（なければ作る）
%
% --OUTPUT--
% S : 計算した指標をまとめた構造体（outdir/metrics.mat にも保存する）
%
% 保存するもの（outdir の中）
%   表（.csv、主な表は .tex も）
%     table_main              : Accuracy, Accuracy(±1), P(|Y-y|<=1), Cross-entropy（テスト・学習）,
%                               LIK（正解の予測確率の平均。テスト・学習）, ECE, MAE, RMSE, Time, Rank, EM_iter
%     table_ECE_by_threshold  : 閾値 k ごとの ECE（P(Y<=k) について）
%     table_CE_by_true_rating : 真の評価ごとの Cross-entropy
%     table_prob_pm1_by_true_rating : 実際の値 y との差が 1 以下になる予測確率 P(|Y-y|<=1)（y = 1..k ごとと、テスト全体の平均）
%     table_theta             : 推定した閾値
%     table_rating_distribution : 評価の分布（真の分布・予測確率の平均・最頻値予測の分布）
%     table_reliability_bins  : 信頼性図の元の数値（手法・閾値・ビンごと）
%     meanprob_by_true_<手法> : 真の評価ごとの予測確率の平均（5×5）
%     confusion_<手法>         : 最頻値予測の混同行列（件数）
%   図（.png、.pdf、.fig）
%     fig_reliability_by_threshold : 閾値ごとの信頼性図（2×2）
%     fig_reliability_pooled       : 全閾値をまとめた信頼性図（論文の Fig. 6, 7 にあたる）
%     fig_metrics_bar              : Accuracy, LIK, Cross-entropy, ECE, Time の棒グラフ（2×3）
%     fig_ECE_by_threshold         : 閾値ごとの ECE
%     fig_CE_by_true_rating        : 真の評価ごとの Cross-entropy
%     fig_prob_pm1_by_true_rating  : P(|Y-y|<=1) の実際の値 y ごとの値と平均（グループ化した棒）
%     fig_rating_distribution      : 評価の分布
%     fig_meanprob_heatmap         : 真の評価ごとの予測確率の平均（ヒートマップ）
%     fig_confusion_heatmap        : 混同行列（行ごとに割合にしたもの）
%   summary.txt（表を文字で）と metrics.mat（S）

if ~exist(outdir, 'dir')
    mkdir(outdir);
end

names = R.names(:)';
J     = numel(names);
k     = R.k;
nbin  = R.nbin;
tag   = R.dataset;

% 手法ごとの色（どの図でも同じ手法は同じ色）とマーカー
cols = [ 42 120 214;    % 青
        235 104  52;    % 橙
         27 175 122;    % 緑みの青
        237 161   0;    % 黄
        232 123 164;    % 赤紫
          0 131   0;    % 緑
        ] / 255;
cols = cols(mod(0:J-1, size(cols,1)) + 1, :);
mks  = {'o', 's', '^', 'd', 'v', 'p'};
mks  = mks(mod(0:J-1, numel(mks)) + 1);

%% テストデータと学習データ
test  = (R.obs(:) == 0) & (R.obs0(:) == 1);   % 元は観測されていて、学習に使っていないもの
train = (R.obs(:) == 1);
yt  = R.Y0(test);    yt = yt(:);
ytr = R.Y0(train);   ytr = ytr(:);
nt  = numel(yt);

%% 指標の計算
S = struct();
S.names = names;
S.accuracy   = nan(J,1);  S.accuracy1 = nan(J,1);
S.CE_test    = nan(J,1);  S.CE_train  = nan(J,1);
S.LIK_test   = nan(J,1);  S.LIK_train = nan(J,1);   % 正解のカテゴリの予測確率の平均
S.ECE        = nan(J,k-1); S.ECE_mean = nan(J,1);
S.MAE        = nan(J,1);  S.RMSE      = nan(J,1);
S.nInf       = nan(J,1);                     % 予測確率が 0 で CE が Inf になった件数
S.CE_by_true = nan(J,k);
S.prob_pm1         = nan(J,1);               % P(|Y-y|<=1) のテスト全体の平均
S.prob_pm1_by_true = nan(J,k);               % P(|Y-y|<=1) の実際の値 y ごとの平均
S.meanprob   = cell(J,1);
S.confusion  = cell(J,1);
S.rel_cnt    = zeros(J,k-1,nbin);            % 信頼性図：件数
S.rel_pred   = nan(J,k-1,nbin);              %           予測確率の平均
S.rel_real   = nan(J,k-1,nbin);              %           実際の割合
S.dist_true  = accumarray(yt, 1, [k 1])' / nt;
S.dist_prob  = nan(J,k);                     % 予測確率の平均
S.dist_mode  = nan(J,k);                     % 最頻値予測の分布
S.time = R.time(:);
S.rank = R.rank(:);
if isfield(R, 'iter')
    S.iter = R.iter(:);          % EB で使った EM の回数（ない手法は NaN）
else
    S.iter = nan(J, 1);          % iter を渡さないスクリプトでも動くように
end

for j = 1:J
    P  = reshape(R.pred{j}, [], k);          % (p*q)×k
    Pt = P(test, :);
    Ptr = P(train, :);

    % 正解のカテゴリの予測確率 P(Y = y)（CE と LIK の両方に使う）
    pt   = Pt(sub2ind(size(Pt), (1:nt)', yt));
    ptr  = Ptr(sub2ind(size(Ptr), (1:numel(ytr))', ytr));

    % Cross-entropy（正解のカテゴリの -log 確率の平均）
    ce   = -log(pt);
    cetr = -log(ptr);
    S.CE_test(j)  = mean(ce);
    S.CE_train(j) = mean(cetr);

    % LIK（正解のカテゴリの予測確率の平均。大きいほど良い）
    S.LIK_test(j)  = mean(pt);
    S.LIK_train(j) = mean(ptr);
    S.nInf(j)     = sum(isinf(ce));
    S.CE_by_true(j,:) = accumarray(yt, ce, [k 1], @mean, NaN)';

    % Accuracy（最頻値の予測）、±1 まで正解とした Accuracy
    [~, yhat] = max(Pt, [], 2);
    S.accuracy(j)  = mean(yhat == yt);
    S.accuracy1(j) = mean(abs(yhat - yt) <= 1);

    % 実際の値 y との差が 1 以下になる予測確率 P(|Y-y|<=1)
    % （y-1, y, y+1 のカテゴリの予測確率の和。y = 1 と y = k は端なので 2 カテゴリの和）
    near = abs((1:k) - yt) <= 1;             % nt×k の logical（各セルで足すカテゴリ）
    pp1  = sum(Pt .* near, 2);               % セルごとの P(|Y-y|<=1)
    S.prob_pm1(j) = mean(pp1);                                         % テスト全体の平均
    S.prob_pm1_by_true(j,:) = accumarray(yt, pp1, [k 1], @mean, NaN)'; % 実際の値 y ごとの平均

    % 期待値 E[Y] による MAE と RMSE
    Ey = Pt * (1:k)';
    S.MAE(j)  = mean(abs(Ey - yt));
    S.RMSE(j) = sqrt(mean((Ey - yt).^2));

    % 真の評価ごとの予測確率の平均（行：真の評価、列：予測のカテゴリ）
    mp = nan(k,k);
    for c = 1:k
        if any(yt == c)
            mp(c,:) = mean(Pt(yt == c, :), 1);
        end
    end
    S.meanprob{j}  = mp;
    S.confusion{j} = accumarray([yt yhat], 1, [k k]);

    % 評価の分布
    S.dist_prob(j,:) = mean(Pt, 1);
    S.dist_mode(j,:) = accumarray(yhat, 1, [k 1])' / nt;

    % ECE と信頼性図（累積確率 F = P(Y <= c) と、実際に Y <= c だったか）
    % ビンの切り方は movie_test.m と同じ（ceil(F*nbin)）
    F = cumsum(Pt, 2);
    for c = 1:k-1
        Fc  = F(:,c);
        a   = double(yt <= c);
        bin = min(nbin, max(1, ceil(Fc*nbin)));
        cnt = accumarray(bin, 1,  [nbin 1]);
        sF  = accumarray(bin, Fc, [nbin 1]);
        sA  = accumarray(bin, a,  [nbin 1]);
        S.ECE(j,c) = sum(abs(sF - sA)) / nt;
        S.rel_cnt(j,c,:)  = cnt;
        S.rel_pred(j,c,:) = sF ./ cnt;       % 件数 0 のビンは NaN になる
        S.rel_real(j,c,:) = sA ./ cnt;
    end
    S.ECE_mean(j) = mean(S.ECE(j,:));
end

%% 表
% (1) 主な表（論文の Table 3, 4 の形に、順序データ用の列を足したもの）
hdr  = {'Method','Rank','EM_iter','Accuracy','Accuracy_pm1','Prob_pm1', ...
        'CrossEntropy_test','CrossEntropy_train','LIK_test','LIK_train', ...
        'ECE_mean','MAE','RMSE','Time_sec','nInf_test'};
data = [S.rank S.iter S.accuracy S.accuracy1 S.prob_pm1 S.CE_test S.CE_train ...
        S.LIK_test S.LIK_train S.ECE_mean S.MAE S.RMSE S.time S.nInf];
writeCSV(fullfile(outdir, 'table_main.csv'), hdr, names, data);
writeTeX(fullfile(outdir, 'table_main.tex'), ...
    {'Accuracy','Cross-entropy','LIK','ECE','Time'}, names, ...
    [S.accuracy S.CE_test S.LIK_test S.ECE_mean S.time], {'%.4f','%.4f','%.4f','%.4f','%.2f'}, ...
    sprintf('Performance of ordinal matrix completion algorithms on the %s dataset. Computation time is given in seconds.', tag), ...
    ['tab:' lower(regexprep(tag, '\W', ''))]);

% (2) 閾値ごとの ECE
hdr = [{'Method'}, arrayfun(@(c) sprintf('ECE_Yle%d', c), 1:k-1, 'UniformOutput', false), {'ECE_mean'}];
writeCSV(fullfile(outdir, 'table_ECE_by_threshold.csv'), hdr, names, [S.ECE S.ECE_mean]);
writeTeX(fullfile(outdir, 'table_ECE_by_threshold.tex'), ...
    [arrayfun(@(c) sprintf('$P(Y\\le %d)$', c), 1:k-1, 'UniformOutput', false), {'Mean'}], names, ...
    [S.ECE S.ECE_mean], repmat({'%.4f'}, 1, k), ...
    sprintf('ECE for each cumulative probability on the %s dataset.', tag), ...
    ['tab:ece_' lower(regexprep(tag, '\W', ''))]);

% (3) 真の評価ごとの Cross-entropy
hdr = [{'Method'}, arrayfun(@(c) sprintf('CE_Y%d', c), 1:k, 'UniformOutput', false)];
writeCSV(fullfile(outdir, 'table_CE_by_true_rating.csv'), hdr, names, S.CE_by_true);

% (3b) 実際の値との差が 1 以下になる予測確率 P(|Y-y|<=1)：y = 1..k ごとと、テスト全体の平均
hdr = [{'Method'}, arrayfun(@(c) sprintf('Prob_pm1_Y%d', c), 1:k, 'UniformOutput', false), {'Prob_pm1_mean'}];
writeCSV(fullfile(outdir, 'table_prob_pm1_by_true_rating.csv'), hdr, names, [S.prob_pm1_by_true S.prob_pm1]);
writeTeX(fullfile(outdir, 'table_prob_pm1_by_true_rating.tex'), ...
    [arrayfun(@(c) sprintf('$y=%d$', c), 1:k, 'UniformOutput', false), {'Mean'}], names, ...
    [S.prob_pm1_by_true S.prob_pm1], repmat({'%.4f'}, 1, k+1), ...
    sprintf(['Predicted probability that the rating is within one of the true rating $y$, ' ...
             '$P(|Y-y|\\le 1)$, averaged over the test entries with each true rating ' ...
             'and over all test entries (Mean), on the %s dataset.'], tag), ...
    ['tab:pm1_' lower(regexprep(tag, '\W', ''))]);

% (4) 閾値
TH = nan(J, k-1);
for j = 1:J
    th = R.theta{j};
    if isempty(th), continue; end
    th = th(:)';
    th = th(isfinite(th));                   % ±Inf を除く
    nn = min(numel(th), k-1);
    TH(j,1:nn) = th(1:nn);
end
hdr = [{'Method'}, arrayfun(@(c) sprintf('theta_%d', c), 1:k-1, 'UniformOutput', false)];
writeCSV(fullfile(outdir, 'table_theta.csv'), hdr, names, TH);
S.theta = TH;

% (5) 評価の分布
rn  = [{'True(test)'}, strcat(names, '_meanprob'), strcat(names, '_argmax')];
hdr = [{'Source'}, arrayfun(@(c) sprintf('Y%d', c), 1:k, 'UniformOutput', false)];
writeCSV(fullfile(outdir, 'table_rating_distribution.csv'), hdr, rn, ...
         [S.dist_true; S.dist_prob; S.dist_mode]);

% (6) 信頼性図の元の数値（縦長の表）
fid = fopen(fullfile(outdir, 'table_reliability_bins.csv'), 'w');
fprintf(fid, 'Method,Threshold,Bin,BinLower,BinUpper,Count,MeanPredicted,ObservedFreq\n');
for j = 1:J
    for c = 1:k-1
        for b = 1:nbin
            fprintf(fid, '%s,%d,%d,%.2f,%.2f,%d,%.6f,%.6f\n', names{j}, c, b, (b-1)/nbin, b/nbin, ...
                    S.rel_cnt(j,c,b), S.rel_pred(j,c,b), S.rel_real(j,c,b));
        end
    end
end
fclose(fid);

% (7) 手法ごとの 5×5 の表
rowN = arrayfun(@(c) sprintf('true_%d', c), 1:k, 'UniformOutput', false);
colP = [{'TrueRating'}, arrayfun(@(c) sprintf('P_%d', c), 1:k, 'UniformOutput', false)];
colC = [{'TrueRating'}, arrayfun(@(c) sprintf('pred_%d', c), 1:k, 'UniformOutput', false)];
for j = 1:J
    writeCSV(fullfile(outdir, sprintf('meanprob_by_true_%s.csv', names{j})), colP, rowN, S.meanprob{j});
    writeCSV(fullfile(outdir, sprintf('confusion_%s.csv', names{j})), colC, rowN, S.confusion{j});
end

%% 図
% (1) 閾値ごとの信頼性図
fh = newFig([900 820]);
for c = 1:k-1
    subplot(2, 2, c); hold on;
    plot([0 1], [0 1], '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1);
    for j = 1:J
        x = squeeze(S.rel_pred(j,c,:));  y = squeeze(S.rel_real(j,c,:));
        ok = ~isnan(x);
        plot(x(ok), y(ok), '-', 'Color', cols(j,:), 'LineWidth', 1.5, ...
             'Marker', mks{j}, 'MarkerSize', 6, 'MarkerFaceColor', cols(j,:));
    end
    styleAxes(gca);
    axis([0 1 0 1]); axis square;
    xlabel(sprintf('Mean predicted P(Y \\leq %d)', c));
    ylabel(sprintf('Observed proportion of Y \\leq %d', c));
    title(sprintf('Y \\leq %d', c));
    if c == 1, legend([{'Perfect'}, names], 'Location', 'northwest', 'Box', 'off'); end
end
saveFig(fh, fullfile(outdir, 'fig_reliability_by_threshold'));

% (2) すべての閾値をまとめた信頼性図（論文の Fig. 6, 7）
fh = newFig([560 520]); hold on;
plot([0 1], [0 1], '--', 'Color', [0.55 0.55 0.55], 'LineWidth', 1);
for j = 1:J
    cnt = squeeze(sum(S.rel_cnt(j,:,:), 2));
    sF  = squeeze(nansumLocal(S.rel_pred(j,:,:) .* S.rel_cnt(j,:,:), 2));
    sA  = squeeze(nansumLocal(S.rel_real(j,:,:) .* S.rel_cnt(j,:,:), 2));
    ok  = cnt > 0;
    plot(sF(ok)./cnt(ok), sA(ok)./cnt(ok), '-', 'Color', cols(j,:), 'LineWidth', 1.5, ...
         'Marker', mks{j}, 'MarkerSize', 7, 'MarkerFaceColor', cols(j,:));
end
styleAxes(gca);
axis([0 1 0 1]); axis square;
xlabel('Mean predicted probability  P(Y \leq k)');
ylabel('Observed proportion');
title(sprintf('Reliability diagram (%s, all thresholds)', tag));
legend([{'Perfect'}, names], 'Location', 'northwest', 'Box', 'off');
saveFig(fh, fullfile(outdir, 'fig_reliability_pooled'));

% (3) 指標の棒グラフ（指標ごとに別のパネル。2×3 に 5 枚）
% 4 列目：確率（0〜1）の指標なら true（縦軸を 0 から始め、上限を 1 までにする）
fh = newFig([1400 700]);
panels = {S.accuracy, 'Accuracy (higher is better)',     '%.3f', true;
          S.LIK_test, 'LIK (higher is better)',          '%.3f', true;
          S.CE_test,  'Cross-entropy (lower is better)', '%.3f', false;
          S.ECE_mean, 'ECE (lower is better)',           '%.3f', false;
          S.time,     'Time [s]',                        '%.0f', false};
for a = 1:size(panels, 1)
    subplot(2, 3, a); hold on;
    v = panels{a,1};
    for j = 1:J
        if isfinite(v(j))
            barOne(j, v(j), 0.6, cols(j,:));
            text(j, v(j), sprintf([' ' panels{a,3}], v(j)), 'HorizontalAlignment', 'center', ...
                 'VerticalAlignment', 'bottom', 'FontSize', 9, 'Color', [0.2 0.2 0.2]);
        else
            text(j, 0, ' Inf', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
                 'FontSize', 9, 'Color', [0.2 0.2 0.2]);
        end
    end
    styleAxes(gca);
    set(gca, 'XTick', 1:J, 'XTickLabel', names, 'XLim', [0.4 J+0.6]);
    vf = v(isfinite(v));
    if ~isempty(vf) && max(vf) > 0
        if panels{a,4}     % 確率の指標（Accuracy, LIK）は 0 から、上限は 1 まで
            ylim([0 min(1, max(vf)*1.15)]);
        else
            ylim([0 max(vf)*1.18]);
        end
    end
    title(panels{a,2});
end
saveFig(fh, fullfile(outdir, 'fig_metrics_bar'));

% (4) 閾値ごとの ECE（グループ化した棒）
fh = newFig([820 460]); hold on;
w = 0.8 / J;
hh = cell(1, J);
for j = 1:J
    x = (1:k-1) - 0.4 + w*(j-0.5);
    for c = 1:k-1
        barOne(x(c), S.ECE(j,c), w*0.9, cols(j,:));
    end
    hh{j} = plot(nan, nan, 's', 'MarkerFaceColor', cols(j,:), 'MarkerEdgeColor', 'none', 'MarkerSize', 9);
end
styleAxes(gca);
set(gca, 'XLim', [0.5 k-0.5], 'XTick', 1:k-1, 'XTickLabel', arrayfun(@(c) sprintf('P(Y \\leq %d)', c), 1:k-1, 'UniformOutput', false));
ylabel('ECE');
title(sprintf('ECE by threshold (%s)', tag));
legend([hh{:}], names, 'Location', 'northeast', 'Box', 'off');
saveFig(fh, fullfile(outdir, 'fig_ECE_by_threshold'));

% (5) 真の評価ごとの Cross-entropy
fh = newFig([640 460]); hold on;
for j = 1:J
    plot(1:k, S.CE_by_true(j,:), '-', 'Color', cols(j,:), 'LineWidth', 2, ...
         'Marker', mks{j}, 'MarkerSize', 7, 'MarkerFaceColor', cols(j,:));
end
styleAxes(gca);
set(gca, 'XTick', 1:k, 'XLim', [0.7 k+0.3]);
xlabel('True rating');
ylabel('Cross-entropy (test)');
title(sprintf('Cross-entropy by true rating (%s)', tag));
legend(names, 'Location', 'best', 'Box', 'off');
saveFig(fh, fullfile(outdir, 'fig_CE_by_true_rating'));

% (5b) 実際の値との差が 1 以下になる予測確率 P(|Y-y|<=1)：y = 1..k ごとと、テスト全体の平均（グループ化した棒）
fh = newFig([860 500]); hold on;
xg   = [1:k, k+1.5];                         % グループの位置（Mean は少し離す）
vals = [S.prob_pm1_by_true S.prob_pm1];      % J×(k+1)
w  = 0.8 / J;
hh = cell(1, J);
plot([k+0.75 k+0.75], [0 1], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);   % y ごとと Mean の区切り
for j = 1:J
    x = xg - 0.4 + w*(j-0.5);
    for c = 1:k+1
        if isfinite(vals(j,c))               % テストに無い評価（NaN）は描かない
            barOne(x(c), vals(j,c), w*0.9, cols(j,:));
        end
    end
    hh{j} = plot(nan, nan, 's', 'MarkerFaceColor', cols(j,:), 'MarkerEdgeColor', 'none', 'MarkerSize', 9);
end
styleAxes(gca);
set(gca, 'XLim', [0.5 k+2], 'YLim', [0 1], 'XTick', xg, ...
    'XTickLabel', [arrayfun(@(c) sprintf('y=%d', c), 1:k, 'UniformOutput', false), {'Mean'}]);
xlabel('True rating y');
ylabel('P(|Y - y| \leq 1)');
title(sprintf('Probability within \\pm1 of the true rating (%s)', tag));
legend([hh{:}], names, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');   % 棒は上の方に集まるので凡例は下に
saveFig(fh, fullfile(outdir, 'fig_prob_pm1_by_true_rating'));

% (6) 評価の分布：真の分布（灰色の棒）と、各手法の予測確率の平均（線）
fh = newFig([640 460]); hold on;
for c = 1:k
    barOne(c, S.dist_true(c), 0.6, [0.82 0.82 0.80]);
end
hTrue = plot(nan, nan, 's', 'MarkerFaceColor', [0.82 0.82 0.80], 'MarkerEdgeColor', 'none', 'MarkerSize', 9);
hM = cell(1, J);
for j = 1:J
    hM{j} = plot(1:k, S.dist_prob(j,:), '-', 'Color', cols(j,:), 'LineWidth', 2, ...
         'Marker', mks{j}, 'MarkerSize', 7, 'MarkerFaceColor', cols(j,:));
end
styleAxes(gca);
set(gca, 'XTick', 1:k, 'XLim', [0.4 k+0.6]);
xlabel('Rating');
ylabel('Proportion (test)');
title(sprintf('Rating distribution (%s)', tag));
legend([hTrue, hM{:}], [{'True'}, names], 'Location', 'northwest', 'Box', 'off');
saveFig(fh, fullfile(outdir, 'fig_rating_distribution'));

% (7) ヒートマップ：真の評価ごとの予測確率の平均、(8) 混同行列（行ごとの割合）
cmap = interp1([0 1], [255 255 255; 16 66 129]/255, linspace(0, 1, 256));
heat = {S.meanprob, 'Mean predicted probability', 'fig_meanprob_heatmap', 'Category';
        cellfun(@(C) C ./ max(sum(C,2), 1), S.confusion, 'UniformOutput', false), ...
        'Confusion (row-normalized)', 'fig_confusion_heatmap', 'Predicted (argmax)'};
for h = 1:2
    fh = newFig([300*J 340]);
    for j = 1:J
        subplot(1, J, j);
        Mj = heat{h,1}{j};
        imagesc(1:k, 1:k, Mj, [0 1]); colormap(cmap);
        for r = 1:k
            for c = 1:k
                if isnan(Mj(r,c)), continue; end
                tc = [0.1 0.1 0.1]; if Mj(r,c) > 0.55, tc = [1 1 1]; end
                text(c, r, sprintf('%.2f', Mj(r,c)), 'HorizontalAlignment', 'center', ...
                     'FontSize', 8, 'Color', tc);
            end
        end
        axis square;
        set(gca, 'XTick', 1:k, 'YTick', 1:k, 'TickLength', [0 0], 'FontSize', 9);
        xlabel(heat{h,4}); ylabel('True rating');
        title(names{j});
    end
    pos = get(gca, 'Position');      % colorbar で最後のパネルが縮まないように
    cb = colorbar; set(cb, 'Position', [0.93 0.2 0.012 0.6]);
    set(gca, 'Position', pos);
    saveFig(fh, fullfile(outdir, heat{h,3}));
end

%% 文字の要約と、指標の保存
fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
fprintf(fid, '%s : %d test entries, %d train entries\n\n', tag, nt, numel(ytr));
fprintf(fid, '%-10s %5s %6s %9s %9s %9s %10s %10s %9s %9s %8s %7s %7s %9s\n', ...
        'Method', 'Rank', 'EMiter', 'Accuracy', ...
        'Acc(+-1)', 'P(+-1)', 'CE_test', 'CE_train', 'LIK_test', 'LIK_tr', 'ECE', 'MAE', 'RMSE', 'Time[s]');
for j = 1:J
    fprintf(fid, '%-10s %5g %6g %9.4f %9.4f %9.4f %10.4f %10.4f %9.4f %9.4f %8.4f %7.4f %7.4f %9.2f\n', ...
            names{j}, S.rank(j), S.iter(j), ...
            S.accuracy(j), S.accuracy1(j), S.prob_pm1(j), S.CE_test(j), S.CE_train(j), ...
            S.LIK_test(j), S.LIK_train(j), S.ECE_mean(j), S.MAE(j), S.RMSE(j), S.time(j));
end
fprintf(fid, '(Rank = 選ばれたランク, EMiter = EB で使った EM の回数。ない手法は NaN)\n');
fprintf(fid, '(LIK = 正解のカテゴリの予測確率の平均 mean(P(Y = y))。大きいほど良い。_tr は学習セル)\n');
fprintf(fid, '\nECE by threshold P(Y<=c):\n');
for j = 1:J
    fprintf(fid, '%-10s %s\n', names{j}, sprintf(' %.4f', S.ECE(j,:)));
end
fprintf(fid, '\nP(|Y-y|<=1) by true rating y (Mean = all test entries):\n');
ylab = arrayfun(@(c) sprintf('y=%d', c), 1:k, 'UniformOutput', false);
fprintf(fid, '%-10s%s %7s\n', '', sprintf(' %7s', ylab{:}), 'Mean');
for j = 1:J
    fprintf(fid, '%-10s%s %7.4f\n', names{j}, sprintf(' %7.4f', S.prob_pm1_by_true(j,:)), S.prob_pm1(j));
end
fprintf(fid, '\nTheta:\n');
for j = 1:J
    fprintf(fid, '%-10s %s\n', names{j}, sprintf(' %8.4f', S.theta(j,:)));
end
fclose(fid);
type(fullfile(outdir, 'summary.txt'));      % コマンドウィンドウにも表示

save(fullfile(outdir, 'metrics.mat'), 'S');
fprintf('\n保存先: %s\n', outdir);
end


%% ===== ここから下は、このファイルの中だけで使う関数 =====

function fh = newFig(sz)
% 画面に出さずに図を作る（長い計算の最後でも邪魔にならない）
fh = figure('Visible', 'off', 'Color', 'w');
pos = get(fh, 'Position');
set(fh, 'Position', [pos(1) pos(2) sz(1) sz(2)], 'PaperPositionMode', 'auto');
end

function barOne(x, v, w, col)
% 棒を 1 本描く（bar は 1 本だけだと幅の扱いが版によって違うので、patch で描く）
patch([x-w/2 x+w/2 x+w/2 x-w/2], [0 0 v v], col, 'EdgeColor', 'none');
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 10, ...
        'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3]);
grid(ax, 'on');
try
    set(ax, 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
catch
end
end

function saveFig(fh, base)
% .png（300dpi）、.pdf（ベクター）、.fig を保存して閉じる
if exist('exportgraphics', 'file') == 2 || exist('exportgraphics', 'builtin') == 5
    exportgraphics(fh, [base '.png'], 'Resolution', 300);
    exportgraphics(fh, [base '.pdf'], 'ContentType', 'vector');
else
    print(fh, [base '.png'], '-dpng', '-r300');
    print(fh, [base '.pdf'], '-dpdf');
end
if exist('savefig', 'file') == 2
    savefig(fh, [base '.fig']);      % 開くときは openfig(..., 'visible')
end
close(fh);
end

function s = nansumLocal(x, dim)
x(isnan(x)) = 0;
s = sum(x, dim);
end

function writeCSV(fname, header, rownames, data)
% 1 列目が名前、残りが数値の CSV（table を使わないので、どの版でも動く）
fid = fopen(fname, 'w');
fprintf(fid, '%s\n', strjoin(header, ','));
for r = 1:size(data, 1)
    fprintf(fid, '%s', rownames{r});
    fprintf(fid, ',%.6g', data(r,:));
    fprintf(fid, '\n');
end
fclose(fid);
end

function writeTeX(fname, colnames, rownames, data, fmts, caption, label)
% 論文の表と同じ形の LaTeX の表（booktabs を使う）。各列で一番良い値を太字にはしない（自分で判断）
fid = fopen(fname, 'w');
fprintf(fid, '%% \\usepackage{booktabs} が必要\n');
fprintf(fid, '\\begin{table}[t]\n\\centering\n');
fprintf(fid, '\\caption{%s}\n\\label{%s}\n', caption, label);
fprintf(fid, '\\begin{tabular}{l%s}\n\\toprule\n', repmat('r', 1, numel(colnames)));
fprintf(fid, ' & %s \\\\\n\\midrule\n', strjoin(colnames, ' & '));
for r = 1:size(data, 1)
    cells = cell(1, size(data, 2));
    for c = 1:size(data, 2)
        if isinf(data(r,c))
            cells{c} = '$\infty$';
        elseif isnan(data(r,c))
            cells{c} = '--';
        else
            cells{c} = sprintf(fmts{c}, data(r,c));
        end
    end
    fprintf(fid, '%s & %s \\\\\n', rownames{r}, strjoin(cells, ' & '));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n\\end{table}\n');
fclose(fid);
end
