function A = export_causal_att(res, outdir, tag, level)
%
% 実データの ATT の推定（causal_realdata.m の (1)：実際の処置の ATT）を、
% 表と図にして保存する。プラセボ検査のほうは export_causal_results で保存する。
%
% 使い方（causal_realdata.m の最後）
%   export_causal_att(res, outdir, 'causal_realdata');
% 保存した .mat から作り直すとき
%   addpath('causal');
%   d = 'outputs/causal_realdata_20261203_1211';
%   load(fullfile(d, 'results_causal_realdata.mat'));   % res, R, mopt, k_placebo
%   export_causal_att(res, d, 'causal_realdata');
%
% --INPUTS--
% res    : causal_methods の出力（res.(手法).ATT, .ci, .time, .rank）
% outdir : 保存先のフォルダ（なければ作る）
% tag    : 図のタイトルと表の名前に使う [ 'causal_realdata' ]
% level  : 信用区間の水準（図のタイトルと表の説明に使う） [0.95]
%
% --OUTPUT--
% A : 手法ごとの [ATT, 区間の下限, 区間の上限, 計算時間, ランク]（手法の数 × 5）
%
% 保存するもの（outdir の中）
%   table_ATT.csv / .tex : 手法ごとの ATT、信用区間（EB だけ）、計算時間、ランク
%   fig_ATT_forest       : 手法ごとの ATT の点と信用区間の線（.png, .pdf, .fig）。破線が 0
%

    if nargin < 3 || isempty(tag)
        tag = 'causal_realdata';
    end
    if nargin < 4 || isempty(level)
        level = 0.95;
    end
    if ~isfolder(outdir)
        mkdir(outdir);
    end
    names = fieldnames(res)';
    J = numel(names);
    if J == 0
        warning('res に手法がないので、ATT の表と図は作りません');
        A = zeros(0, 5);
        return;
    end

    %% 表
    A = nan(J, 5);
    for j = 1:J
        o = res.(names{j});
        A(j,1) = o.ATT;
        if isfield(o, 'ci') && numel(o.ci) == 2
            A(j,2:3) = o.ci(:)';
        end
        if isfield(o, 'time') && ~isempty(o.time)
            A(j,4) = o.time;
        end
        if isfield(o, 'rank') && ~isempty(o.rank)
            A(j,5) = o.rank;
        end
    end
    writeCSV(fullfile(outdir, 'table_ATT.csv'), ...
             {'Method', 'ATT', 'CI_lower', 'CI_upper', 'Time_sec', 'Rank'}, names, A);
    cap = sprintf(['ATT of the actual treatment (%s). The %g\\%% credible interval is given ' ...
                   'for the empirical Bayes methods only. Computation time is given in seconds.'], ...
                  strrep(tag, '_', '\_'), 100*level);
    writeTeX(fullfile(outdir, 'table_ATT.tex'), {'ATT', 'lower', 'upper', 'time', 'rank'}, ...
             strrep(names, '_', '\_'), A, {'%.4f', '%.4f', '%.4f', '%.2f', '%.0f'}, cap, ['tab:' tag]);

    %% 図：手法ごとの ATT（点）と信用区間（線）。破線は ATT = 0
    [cols, mks, fills] = methodStyle(names);
    fh = newFig([760 max(360, 30*J+120)]);
    ax = axes('Position', [0.20 0.12 0.76 0.80]);
    hold(ax, 'on');
    plot(ax, [0 0], [0.4 J+0.6], '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
    for j = 1:J
        if all(isfinite(A(j,2:3)))
            plot(ax, A(j,2:3), [j j], '-', 'Color', cols(j,:), 'LineWidth', 2.5);
        end
        if isfinite(A(j,1))
            plot(ax, A(j,1), j, mks{j}, 'MarkerSize', 8, 'Color', cols(j,:), ...
                 'MarkerFaceColor', fills{j}, 'LineWidth', 1.5);
        end
    end
    set(ax, 'YTick', 1:J, 'YTickLabel', names, 'YDir', 'reverse', ...
            'YLim', [0.4 J+0.6], 'TickLabelInterpreter', 'none');
    styleAxes(ax);
    xlabel(ax, 'ATT');
    title(ax, sprintf('%s: ATT (line: %g%% credible interval, EB only)', tag, 100*level), ...
          'Interpreter', 'none');
    saveFig(fh, fullfile(outdir, 'fig_ATT_forest'));
end


%% ===== このファイルの中だけで使う関数（export_causal_results.m と同じもの） =====

function [cols, mks, fills] = methodStyle(methods)
% 手法ごとに決まった色とマーカー（export_causal_results.m の methodStyle と同じ表）
    tbl = {
        'Naive',        [120 120 120], 'x', '-';
        'DiD',          [140  86  75], 'p', '-';
        'DiDX',         [140  86  75], 'p', '--';
        'DiDprobit',    [ 23 160 180], 'h', '-';
        'DiDprobitX',   [ 23 160 180], 'h', '--';
        'MCNNM',        [ 31  63 117], '>', '-';
        'MaxNorm',      [ 42 120 214], 'o', '-';
        'TraceNorm',    [235 104  52], 's', '-';
        'MMGN',         [ 27 175 122], '^', '-';
        'MaxNorm_FE',   [ 42 120 214], 'o', '--';
        'TraceNorm_FE', [235 104  52], 's', '--';
        'MMGN_FE',      [ 27 175 122], '^', '--';
        'EB1',          [237 161   0], 'd', '-';
        'EB2',          [232 123 164], 'v', '-';
        'EB3',          [148 103 189], '<', '-';
        'Oracle',       [ 11  11  11], '*', ':'};
    J = numel(methods);
    cols = zeros(J, 3);
    mks = cell(1, J);
    fills = cell(1, J);
    other = lines(max(J, 1));              % 表に無い手法の色
    for j = 1:J
        k = find(strcmp(tbl(:,1), methods{j}), 1);
        if isempty(k)
            cols(j,:) = other(j,:);
            mks{j} = 'o';
            lsty = '-';
        else
            cols(j,:) = tbl{k,2}/255;
            mks{j} = tbl{k,3};
            lsty = tbl{k,4};
        end
        if strcmp(lsty, '-')
            fills{j} = cols(j,:);
        else
            fills{j} = 'w';                % *_FE と *X は白抜き
        end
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
