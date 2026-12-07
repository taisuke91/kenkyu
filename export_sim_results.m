function S = export_sim_results(xvals, xname, tag, varargin)
% 人工データ実験（varying_p, varying_q, varying_rank, varying_rho, varying_s）の結果を、
% 論文（EB 1bit matrix completion）の Fig. 1〜5 と Table 1 と同じ形の図と表にして保存する。
% 1bit 版と順序版のどちらのスクリプトでも使える（変数の名前が同じなので）。
%
% 使い方（各スクリプトの最後に 1 行足す）
%   export_sim_results(ps,   'p',   'varying_p_ordered', 'tableAt', 1000);
%   export_sim_results(rs,   'r',   'varying_rank',      'tableAt', 5);
%   export_sim_results(rhos, 'rho', 'varying_rho',       'tableAt', 0.5);
%   export_sim_results(ss,   's',   'varying_s',         'tableAt', 1);
%
% 結果の変数は、呼び出したスクリプトのワークスペースから名前で読む。
%   <指標>_<手法>  例）hellinger_unobs_MMGN、KL_Trace、time_EB1（大きさは length(xvals)×nmc）
%   指標：MSE, hellinger, hellinger_unobs, KL, KL_unobs, time
%         CE_unobs, LIK_unobs（正解の予測確率の平均）, ECE_unobs, ECEtrue_unobs
%         accuracy_unobs（予測確率が最大のカテゴリが正解と一致した割合）
%         rank（選ばれたランク）、iter（検証で選んだ EM の回数 T*）
%   手法：MMGN, Trace, Max, EB1, EB2（ほかに LMF, EB, EB0 もあれば読む）
%
% 手法をコメントアウトして回さなかった場合、その変数は zeros のままなので、自動的に除外する。
% 途中で止めた場合も、まだ計算していない所（0 のまま）は除いて平均する。
% ただし rank と iter は 0 も正しい値になりうるので、スクリプトで nan で用意し、0 は除かない。
% この 2 つは summary.txt に、条件ごとのすべての値と度数も書く。
%
% --INPUTS--
% xvals : 変えた値（ps, rs, rhos, ss など）
% xname : 'p', 'q', 'r', 'rho', 's'（図の横軸の名前に使う）
% tag   : 保存先のフォルダ名の頭（例 'varying_p_ordered'）
% オプション（名前と値の組）
%   'outdir'   : 保存先（既定：今のフォルダの outputs/<tag>_日時）
%   'tableAt'  : Table 1 の形の表を作る x の値（既定：xvals の真ん中）
%   'errorbar' : true なら平均 ± 標準誤差のエラーバーを描く（既定 false。論文の図はなし）
%   'methods'  : 読む手法（既定 {'MMGN','Trace','Max','EB1','EB2','LMF','EB','EB0'}）
%   'bar'      : 棒グラフでも保存する指標（既定 {'accuracy_unobs'}。例 {'accuracy_unobs','LIK_unobs'}）
%
% --OUTPUT--
% S : 平均・標準偏差・件数などをまとめた構造体（outdir/summary.mat にも保存）
%
% 保存するもの
%   fig_paper_<tag>            : 論文の Fig. 1〜5 と同じ形（左：Hellinger、右：計算時間）
%   fig_<指標>_vs_<x>          : 指標ごとの図（hellinger_unobs, KL_unobs, MSE, time, hellinger, KL）
%   fig_bar_<指標>_vs_<x>      : 'bar' の指標の棒グラフ（x の値ごとに手法の棒を並べる。高さは平均）
%   table_mean_<指標>.csv      : 指標ごとの平均（行：手法、列：x）。_sd、_n も同じ形
%   table_hellinger_unobs.tex  : Hellinger（観測していないセル）の平均の LaTeX の表（列：x）
%   table_at_<x>=<値>.csv/.tex : 論文の Table 1 と同じ形（KL, Hellinger, time）
%   summary.txt、summary.mat

%% オプション
opt.outdir   = '';
opt.tableAt  = [];
opt.errorbar = false;
opt.methods  = {'Trace','Max','MMGN','EB1','EB2','TrueProb'};
opt.bar      = {'accuracy_unobs'};   % 棒グラフでも保存する指標
for a = 1:2:numel(varargin)
    opt.(varargin{a}) = varargin{a+1};
end
if isempty(opt.outdir)
    opt.outdir = fullfile(pwd, 'outputs', [tag '_' datestr(now, 'yyyymmdd_HHMM')]);
end
if ~exist(opt.outdir, 'dir'), mkdir(opt.outdir); end
outdir = opt.outdir;
xvals  = xvals(:)';
nx     = numel(xvals);
if isempty(opt.tableAt)
    opt.tableAt = xvals(ceil(nx/2));
end
[~, iTab] = min(abs(xvals - opt.tableAt));

metrics = {'hellinger_unobs', 'KL_unobs', 'MSE', 'time', 'hellinger', 'KL', ...
           'accuracy_unobs', 'CE_unobs', 'LIK_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'rank', 'iter'};
mlabel  = {'Hellinger (unobserved)', 'KL (unobserved)', 'Relative MSE of M', 'Time [s]', ...
           'Hellinger (all entries)', 'KL (all entries)', ...
           'Accuracy (unobserved)', ...
           'Cross-entropy (unobserved)', 'LIK = mean P(Y = y) (unobserved)', ...
           'ECE (unobserved, vs labels)', ...
           'ECE (unobserved, vs true prob.)', ...
           'Selected rank', 'Selected number of EM iterations'};
% 回数の指標：0 も正しい値になりうる（EM の回数 T* = 0）ので、「0 = 回していない」の扱いをしない
cmetrics = {'rank', 'iter'};
clabel   = {'選ばれたランク', '検証で選んだ EM の回数 T*'};
switch lower(xname)
    case 'rho', xlab = '|\Omega|/pq';
    case 'r',   xlab = 'r';
    otherwise,  xlab = xname;
end

%% 呼び出し元から変数を読む
vars = evalin('caller', 'who');
S = struct();
S.x = xvals;  S.xname = xname;  S.methods = {};
for a = 1:numel(opt.methods)
    m = opt.methods{a};
    found = false;
    for b = 1:numel(metrics)
        vn = [metrics{b} '_' m];
        if ~any(strcmp(vars, vn)), continue; end
        V = evalin('caller', vn);
        if size(V, 1) ~= nx
            warning('%s の行の数が xvals の長さと違うので、読み飛ばします', vn);
            continue;
        end
        if ~any(strcmp(metrics{b}, cmetrics))
            V(V == 0) = NaN;                   % 回していない所（zeros のまま）は除く
        end
        if all(isnan(V(:))), continue; end     % コメントアウトした手法
        found = true;
        Vf = V;  Vf(isinf(Vf)) = NaN;
        S.(m).(metrics{b}).raw  = V;
        S.(m).(metrics{b}).mean = meanNaN(V);                 % Inf を含めば Inf
        S.(m).(metrics{b}).sd   = stdNaN(Vf);
        S.(m).(metrics{b}).n    = sum(~isnan(V), 2)';
        S.(m).(metrics{b}).nInf = sum(isinf(V), 2)';
    end
    if found
        S.methods{end+1} = m;
    end
end
J = numel(S.methods);
if J == 0
    error('結果の変数が見つかりません。スクリプトの最後（ループの後）で呼んでください');
end
names = cellfun(@dispName, S.methods, 'UniformOutput', false);
[cols, mks] = methodStyle(S.methods);

%% 表（CSV）：指標ごとに平均・標準偏差・件数
xhdr = arrayfun(@(v) sprintf('%s=%g', xname, v), xvals, 'UniformOutput', false);
for b = 1:numel(metrics)
    [Mmean, Msd, Mn] = deal(nan(J, nx));
    for j = 1:J
        if isfield(S.(S.methods{j}), metrics{b})
            Mmean(j,:) = S.(S.methods{j}).(metrics{b}).mean;
            Msd(j,:)   = S.(S.methods{j}).(metrics{b}).sd;
            Mn(j,:)    = S.(S.methods{j}).(metrics{b}).n;
        end
    end
    if all(isnan(Mmean(:))), continue; end
    writeCSV(fullfile(outdir, ['table_mean_' metrics{b} '.csv']), [{'Method'}, xhdr], names, Mmean);
    writeCSV(fullfile(outdir, ['table_sd_'   metrics{b} '.csv']), [{'Method'}, xhdr], names, Msd);
    writeCSV(fullfile(outdir, ['table_n_'    metrics{b} '.csv']), [{'Method'}, xhdr], names, Mn);
    if strcmp(metrics{b}, 'hellinger_unobs')
        writeTeX(fullfile(outdir, 'table_hellinger_unobs.tex'), ...
            arrayfun(@(v) sprintf('$%s=%g$', xlab, v), xvals, 'UniformOutput', false), ...
            names, Mmean, repmat({'%.4f'}, 1, nx), ...
            sprintf('Average Hellinger distance on unobserved entries for each value of $%s$ (%s).', xlab, strrep(tag, '_', '\_')), ...
            ['tab:' tag]);
    end
end

% 論文の Table 1 の形（指定した x での KL, Hellinger, time）に、CE と ECE を加える
tm   = {'KL_unobs', 'hellinger_unobs', 'accuracy_unobs', 'CE_unobs', 'LIK_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'time'};
thdr = {'KL_unobs', 'Hellinger_unobs', 'Accuracy_unobs', 'CE_unobs', 'LIK_unobs', 'ECE_unobs', 'ECEtrue_unobs', 'Time_sec'};
ttex = {'KL', 'Hellinger', 'Accuracy', 'CE', 'LIK', 'ECE', 'ECE (true)', 'time'};
tfmt = {'%.3f', '%.3f', '%.4f', '%.3f', '%.4f', '%.4f', '%.4f', '%.2f'};
T = nan(J, numel(tm));
for j = 1:J
    for c = 1:numel(tm)
        if isfield(S.(S.methods{j}), tm{c})
            T(j,c) = S.(S.methods{j}).(tm{c}).mean(iTab);
        end
    end
end
base = sprintf('table_at_%s=%g', xname, xvals(iTab));
writeCSV(fullfile(outdir, [base '.csv']), [{'Method'}, thdr], names, T);
cap = sprintf(['Performance of the algorithms for $%s = %g$ (%s). ' ...
               'Computation time is given in seconds.'], xlab, xvals(iTab), strrep(tag, '_', '\_'));
writeTeX(fullfile(outdir, [base '.tex']), ttex, names, T, tfmt, cap, ['tab:' tag '_at']);

%% 図 (1) 論文の Fig. 1〜5 と同じ形：左 Hellinger（観測していないセル）、右 計算時間
fh = newFig([980 400]);
pm = {'hellinger_unobs', 'Hellinger'; 'time', 'time'};
for a = 1:2
    subplot(1, 2, a); hold on;
    set(gca, 'Position', [0.08 + 0.49*(a-1), 0.24, 0.40, 0.70]);   % 下に凡例の場所をあける
    [labs, hs] = drawLines(S, pm{a,1}, J, cols, mks, opt.errorbar, names);
    styleAxes(gca);
    xlabel(xlab);  ylabel(pm{a,2});
    set(gca, 'XLim', xlimPad(xvals));
end
hl = legend(hs, labs, 'Orientation', 'horizontal', 'Box', 'off');
try
    set(hl, 'Units', 'normalized', 'Position', [0.15 0.01 0.7 0.07]);
catch
end
saveFig(fh, fullfile(outdir, ['fig_paper_' tag]));

%% 図 (2) 指標ごとの図
for b = 1:numel(metrics)
    if ~any(cellfun(@(m) isfield(S.(m), metrics{b}), S.methods)), continue; end
    fh = newFig([560 440]); hold on;
    [labs, hs] = drawLines(S, metrics{b}, J, cols, mks, opt.errorbar, names);
    styleAxes(gca);
    xlabel(xlab);  ylabel(mlabel{b});
    set(gca, 'XLim', xlimPad(xvals));
    title(tag, 'Interpreter', 'none');
    legend(hs, labs, 'Location', 'best', 'Box', 'off');
    saveFig(fh, fullfile(outdir, sprintf('fig_%s_vs_%s', metrics{b}, xname)));
end

%% 図 (3) 棒グラフ（opt.bar の指標。x の値ごとに、手法の棒を横に並べる）
for a = 1:numel(opt.bar)
    mb = opt.bar{a};
    ib = find(strcmp(metrics, mb), 1);
    if isempty(ib)
        warning('棒グラフの指標 %s は metrics にないので、読み飛ばします', mb);
        continue;
    end
    if ~any(cellfun(@(m) isfield(S.(m), mb), S.methods)), continue; end   % どの手法にも結果がない
    fh = newFig([max(760, 110*nx + 260) 460]); hold on;   % x の値が多いときは横に広げる
    set(gca, 'Position', [0.09 0.25 0.88 0.66]);           % 下に凡例の場所をあける
    [labs, hs] = drawBars(S, mb, J, cols, opt.errorbar, names);
    styleAxes(gca);
    set(gca, 'XTick', 1:nx, 'XLim', [0.4 nx+0.6], ...
             'XTickLabel', arrayfun(@(v) sprintf('%g', v), xvals, 'UniformOutput', false));
    xlabel(xlab);  ylabel(mlabel{ib});
    title(tag, 'Interpreter', 'none');
    hl = legend(hs, labs, 'Orientation', 'horizontal', 'Box', 'off');
    try
        set(hl, 'Units', 'normalized', 'Position', [0.05 0.01 0.9 0.07]);
    catch
    end
    saveFig(fh, fullfile(outdir, sprintf('fig_bar_%s_vs_%s', mb, xname)));
end

%% 要約
fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
fprintf(fid, '%s : %s = %s\n', tag, xname, mat2str(xvals));
for b = 1:numel(metrics)
    fprintf(fid, '\n[%s] 平均（件数）\n', metrics{b});
    for j = 1:J
        if ~isfield(S.(S.methods{j}), metrics{b}), continue; end
        R = S.(S.methods{j}).(metrics{b});
        fprintf(fid, '%-10s', names{j});
        for ix = 1:nx
            fprintf(fid, ' %10.4g(%d)', R.mean(ix), R.n(ix));
        end
        fprintf(fid, '\n');
    end
end
% 回数の指標（選ばれたランク・EM の回数）は、条件ごとにすべての値も書く
for b = 1:numel(cmetrics)
    cm = cmetrics{b};
    if ~any(cellfun(@(m) isfield(S.(m), cm), S.methods)), continue; end
    fprintf(fid, '\n[%s] %s：中央値・範囲・度数（値:回数）と、すべての値（mc の順）\n', ...
            cm, clabel{b});
    for j = 1:J
        if ~isfield(S.(S.methods{j}), cm), continue; end
        V = S.(S.methods{j}).(cm).raw;                % 条件の数 × nmc
        fprintf(fid, '%s\n', names{j});
        for ix = 1:nx
            v = V(ix, :);
            w = v(~isnan(v));                          % 回した所だけ
            if isempty(w), continue; end
            fprintf(fid, '  %-9s 中央値 %g, 範囲 [%g, %g], 度数 %s\n', xhdr{ix}, ...
                    median(w), min(w), max(w), countStr(w));
            for a = 1:25:numel(v)                      % 25 個ずつ改行して、すべての値を書く
                fprintf(fid, '  %-9s%s\n', '', sprintf(' %g', v(a:min(a+24, end))));
            end
        end
    end
end
fclose(fid);
type(fullfile(outdir, 'summary.txt'));
save(fullfile(outdir, 'summary.mat'), 'S');
fprintf('\n保存先: %s\n', outdir);
end


%% ===== このファイルの中だけで使う関数 =====

function [labs, hs] = drawLines(S, metric, J, cols, mks, useEB, names)
% 手法ごとに平均の線を描く。Inf を含む x は描かず、凡例に * をつける
labs = {};  hs = [];
for j = 1:J
    m = S.methods{j};
    if ~isfield(S.(m), metric), continue; end
    R = S.(m).(metric);
    y = R.mean;  y(isinf(y)) = NaN;
    if useEB
        se = R.sd ./ sqrt(max(R.n, 1));
        h = errorbar(S.x, y, se, '-');
    else
        h = plot(S.x, y, '-');
    end
    set(h, 'Color', cols(j,:), 'LineWidth', 2, 'Marker', mks{j}, 'MarkerSize', 7, ...
           'MarkerFaceColor', cols(j,:));
    lab = names{j};
    if any(R.nInf > 0), lab = [lab ' *']; end
    labs{end+1} = lab; %#ok<AGROW>
    hs = [hs; h];      %#ok<AGROW>
end
if any(cellfun(@(l) ~isempty(strfind(l, '*')), labs))
    text(0.99, 0.02, '* \infty at some x (not plotted)', 'Units', 'normalized', ...
         'HorizontalAlignment', 'right', 'FontSize', 8, 'Color', [0.4 0.4 0.4]);
end
end

function [labs, hs] = drawBars(S, metric, J, cols, useEB, names)
% x の値ごとに、手法の棒を横に並べて描く（グループ化した棒グラフ。高さは平均）
% Inf や NaN の所は描かない。凡例用に、手法ごとに棒のハンドルを 1 つ返す
nx = numel(S.x);
w  = 0.8 / J;                                  % 棒 1 本の幅（1 つの x で、全手法あわせて幅 0.8）
labs = {};  hs = [];
top = 0;                                       % 縦軸の上限を決めるための最大値
for j = 1:J
    m = S.methods{j};
    if ~isfield(S.(m), metric), continue; end
    R  = S.(m).(metric);
    xc = (1:nx) + (j - (J+1)/2) * w;           % この手法の棒の中心（x の値ごとに 1 本）
    h  = [];
    for ix = 1:nx
        v = R.mean(ix);
        if ~isfinite(v), continue; end
        hp = barOne(xc(ix), v, w*0.9, cols(j,:));
        if isempty(h), h = hp; end
        top = max(top, v);
        if useEB && R.n(ix) > 1                % 平均 ± 標準誤差
            se = R.sd(ix) / sqrt(R.n(ix));
            plot([xc(ix) xc(ix)], [v-se v+se], '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 1);
            top = max(top, v + se);
        end
    end
    if isempty(h), continue; end
    labs{end+1} = names{j}; %#ok<AGROW>
    hs = [hs; h];           %#ok<AGROW>
end
if top > 0
    if top <= 1
        ylim([0, min(1, top*1.15)]);           % 確率の指標（Accuracy など）は 1 までにする
    else
        ylim([0, top*1.15]);
    end
end
end

function h = barOne(x, v, w, col)
% 棒を 1 本描く（export_results_ordered.m と同じく patch で描く。bar は版によって幅の扱いが違うため）
h = patch([x-w/2 x+w/2 x+w/2 x-w/2], [0 0 v v], col, 'EdgeColor', 'none');
end

function lim = xlimPad(x)
d = (max(x) - min(x)) * 0.05;
if d == 0, d = 1; end
lim = [min(x) - d, max(x) + d];
end

function n = dispName(m)
switch m
    case 'Trace', n = 'TraceNorm';
    case 'Max',   n = 'MaxNorm';
    case 'TrueProb', n = 'True prob.';   % 真の確率で予測した場合（ECE と交差エントロピーの下限の目安）
    otherwise,    n = m;
end
end

function [cols, mks] = methodStyle(methods)
% 手法ごとに決まった色とマーカー（どの図でも同じ手法は同じ色）
tbl = {
       'Max',   [ 42 120 214], 'o';
       'Trace', [235 104  52], 's';
       'MMGN',  [ 27 175 122], '^';
       'EB1',   [237 161   0], 'd';
       'EB2',   [232 123 164], 'v';
       'TrueProb',[ 11  11  11], 'x'};
cols = zeros(numel(methods), 3);  mks = cell(1, numel(methods));
for j = 1:numel(methods)
    k = find(strcmp(tbl(:,1), methods{j}), 1);
    cols(j,:) = tbl{k,2} / 255;
    mks{j}    = tbl{k,3};
end
end

function v = meanNaN(V)
n = sum(~isnan(V), 2);
W = V;  W(isnan(W)) = 0;
v = (sum(W, 2) ./ n)';
v(n == 0) = NaN;
end

function v = stdNaN(V)
v = nan(1, size(V,1));
for i = 1:size(V,1)
    x = V(i, ~isnan(V(i,:)));
    if numel(x) > 1, v(i) = std(x); end
end
end

function fh = newFig(sz)
fh = figure('Visible', 'off', 'Color', 'w');
pos = get(fh, 'Position');
set(fh, 'Position', [pos(1) pos(2) sz(1) sz(2)], 'PaperPositionMode', 'auto');
end

function styleAxes(ax)
set(ax, 'Box', 'off', 'TickDir', 'out', 'FontSize', 11, ...
        'XColor', [0.3 0.3 0.3], 'YColor', [0.3 0.3 0.3]);
grid(ax, 'on');
try
    set(ax, 'GridColor', [0.85 0.85 0.85], 'GridAlpha', 1);
catch
end
end

function saveFig(fh, base)
if exist('exportgraphics', 'file') == 2 || exist('exportgraphics', 'builtin') == 5
    exportgraphics(fh, [base '.png'], 'Resolution', 300);
    exportgraphics(fh, [base '.pdf'], 'ContentType', 'vector');
else
    print(fh, [base '.png'], '-dpng', '-r300');
    print(fh, [base '.pdf'], '-dpdf');
end
if exist('savefig', 'file') == 2
    savefig(fh, [base '.fig']);
end
close(fh);
end

function writeCSV(fname, header, rownames, data)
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

function s = countStr(w)
% 値ごとの回数を「値:回数」の形で並べた文字列にする（例 '4:3  5:94  6:3'）
u = unique(w(:))';                                     % 出てきた値（小さい順、横ベクトル）
c = arrayfun(@(a) sum(w == a), u);                     % それぞれの回数
s = strjoin(arrayfun(@(a, n) sprintf('%g:%d', a, n), u, c, 'UniformOutput', false), '  ');
end
