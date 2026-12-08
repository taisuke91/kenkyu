function S = export_causal_results(R, xvals, xname, tag, varargin)
%
% 因果推論のシミュレーション（causal_demo.m, causal_varying_*.m,
% causal_semisynthetic_*.m）と、実データのプラセボ検査（causal_realdata.m）の
% 結果を、図と表にして保存する。
% 順序変数版（causal_demo_ordered.m など。R は causal_store_ordered で作る）にも
% そのまま使える（順序版だけにある指標 ATTcum_err, LIK_unobs, RPS_unobs も表と図にする）。
% 順序版の export_sim_results.m と同じ並び（table_mean_*.csv, table_at_*.csv/.tex,
% fig_*_vs_*, summary.txt, summary.mat）にしてある。
%
% 使い方（各スクリプトの最後。outdir はスクリプトで作った保存先）
%   export_causal_results(R, confs, 'conf', 'causal_varying_conf', 'outdir', outdir);
% 保存した .mat から作り直すとき（シミュレーションを回し直さなくてよい）
%   addpath('causal');
%   d = 'outputs/causal_varying_rank_20261204_0930';
%   load(fullfile(d, 'results_causal_varying_rank.mat'));   % R, rs, gopt, mopt
%   export_causal_results(R, rs, 'r', 'causal_varying_rank', 'outdir', d, 'tableAt', 5);
%
% --INPUTS--
% R     : causal_store で作った構造体 R.(手法).(指標)(パラメータの番号, mc)
% xvals : 変えた値（confs, rs, ps, gxs など。1 つだけでもよい）
% xname : 'conf', 'r', 'p', 'gx' など（図の横軸と表の列の名前に使う）
% tag   : 図のタイトルと表の名前に使う（例 'causal_varying_conf'）
% オプション（名前と値の組）
%   'outdir'  : 保存先（既定：今のフォルダの outputs/<tag>_日時）
%   'tableAt' : Table 1 の形の表と、ATT の誤差の点の図を作る x の値（既定：xvals の真ん中）
%   'methods' : 図と表に入れる手法（既定：R にあるもの全部。R の並びのまま）
%   'level'   : 信用区間の水準（被覆率の図に引く線。既定 0.95）
%
% --OUTPUT--
% S : 平均・標準偏差・件数をまとめた構造体（outdir/summary.mat にも保存）
%
% 指標（R の指標から作る。どの手法でも NaN の指標は、表も図も作らない）
%   bias  = ATT_hat - ATT の平均        RMSE = sqrt( (ATT_hat - ATT)^2 の平均 )
%   ATT   = ATT_hat の平均（table_mean_ATT.csv の最初の行に、真の ATT の平均も書く）
%   KL_unobs, hellinger_unobs : 真の確率 P0 との距離（処置セル。人工データだけ）
%   logloss_unobs, accuracy_unobs, ECE_unobs : Y0 との比べ（処置セル）
%   MSE_unobs : 潜在指標の相対誤差       cover, len : 信用区間の被覆率と長さ（EB だけ）
%   ATTcum_err : 累積 ATT（1{Y>=c} ごと）の誤差の絶対値の平均（順序版だけ）
%   LIK_unobs, RPS_unobs : 正解のカテゴリの予測確率の平均、ranked probability score（順序版だけ）
%   time : 計算時間（秒）               rank : 選ばれたランク
%
% 保存するもの（outdir の中）
%   table_mean_<指標>.csv, table_sd_<指標>.csv, table_n_<指標>.csv : 行が手法、列が x
%   table_RMSE.tex                : ATT の RMSE の LaTeX の表（列：x）
%   table_at_<x>=<値>.csv / .tex  : その x での全部の指標（論文の Table 1 の形）
%   fig_main_<tag>                : bias, RMSE, 被覆率（なければ ECE）, 計算時間 の 2×2
%   fig_<指標>_vs_<x>             : 指標ごとの図（x が 1 つだけのときは fig_<指標>：手法ごとの横棒）
%   fig_ATT_err_at_<x>=<値>       : ATT_hat - ATT を繰り返しごとに点で描いた図（黒い縦線が平均）
%   summary.txt, summary.mat
% 図は .png, .pdf, .fig の 3 つで保存する（export_sim_results と同じ）。
%

    %% オプション
    opt.outdir  = '';
    opt.tableAt = [];
    opt.methods = fieldnames(R)';
    opt.level   = 0.95;
    for a = 1:2:numel(varargin)
        opt.(varargin{a}) = varargin{a+1};
    end
    if isempty(opt.outdir)
        opt.outdir = fullfile(pwd, 'outputs', [tag '_' char(datetime('now', 'Format', 'yyyyMMdd_HHmm'))]);
    end
    if ~isfolder(opt.outdir)
        mkdir(opt.outdir);
    end
    outdir = opt.outdir;
    xvals = xvals(:)';
    nx = numel(xvals);
    if isempty(opt.tableAt)
        opt.tableAt = xvals(ceil(nx/2));
    end
    [~, iTab] = min(abs(xvals - opt.tableAt));

    %% 指標の名前と、図の軸の名前
    metrics = {'bias', 'RMSE', 'ATT', 'ATTcum_err', 'KL_unobs', 'hellinger_unobs', 'logloss_unobs', ...
               'LIK_unobs', 'accuracy_unobs', 'ECE_unobs', 'RPS_unobs', 'MSE_unobs', ...
               'cover', 'len', 'time', 'rank'};
    mlabel  = {'Bias of ATT (estimate - true)', 'RMSE of ATT', 'ATT estimate', ...
               'Mean abs. error of cumulative ATTs', ...
               'KL (treated cells)', 'Hellinger (treated cells)', 'Log loss (treated cells)', ...
               'Prob. of the true category (treated cells)', ...
               'Accuracy (treated cells)', 'ECE (treated cells)', 'RPS (treated cells)', ...
               'Relative MSE of the latent index', ...
               'Coverage of the credible interval', 'Length of the credible interval', ...
               'Time [s] (log scale)', 'Selected rank'};
    switch lower(xname)
        case 'conf', xlab = 'conf (strength of confounding)';
        case 'gx',   xlab = 'gx (strength of the covariate effect)';
        otherwise,   xlab = xname;
    end
    if numel(xname) == 1
        texX = xname;
    else
        texX = ['\mathrm{' strrep(xname, '_', '\_') '}'];
    end

    %% R から読む（NaN は「計算していない・その手法には無い」なので除いて平均する）
    S = struct();
    S.x = xvals;
    S.xname = xname;
    S.methods = {};
    for a = 1:numel(opt.methods)
        m = opt.methods{a};
        if ~isfield(R, m)
            warning('手法 %s は R にないので、読み飛ばします', m);
            continue;
        end
        found = false;
        for b = 1:numel(metrics)
            V = rawValues(R.(m), metrics{b});
            if isempty(V)
                continue;
            end
            if size(V, 1) ~= nx
                warning('%s の %s の行の数が xvals の長さと違うので、読み飛ばします', m, metrics{b});
                continue;
            end
            if all(isnan(V(:)))
                continue;
            end
            found = true;
            Vf = V;
            Vf(isinf(Vf)) = NaN;
            T = struct();
            T.raw = V;
            T.n = sum(~isnan(V), 2)';
            if strcmp(metrics{b}, 'RMSE')
                T.mean = sqrt(meanNaN(V.^2));
                T.sd = nan(1, nx);
            else
                T.mean = meanNaN(V);
                T.sd = stdNaN(Vf);
            end
            S.(m).(metrics{b}) = T;
        end
        if found
            S.methods{end+1} = m;
        end
    end
    J = numel(S.methods);
    if J == 0
        error('R に結果がありません（どの手法も NaN です）');
    end
    names = S.methods;
    [cols, mks, lss, fills, alphas] = methodStyle(names);

    % 真の ATT の平均（ATT_hat - ATT_err。どの手法から計算しても同じ値）
    S.trueATT = nan(1, nx);
    for j = 1:J
        Rm = R.(names{j});
        if isfield(Rm, 'ATT') && isfield(Rm, 'ATT_err')
            V = Rm.ATT - Rm.ATT_err;
            if any(~isnan(V(:)))
                S.trueATT = meanNaN(V);
                break;
            end
        end
    end

    %% 表（CSV）：指標ごとに平均・標準偏差・件数（行：手法、列：x）
    xhdr = arrayfun(@(v) sprintf('%s=%g', xname, v), xvals, 'UniformOutput', false);
    for b = 1:numel(metrics)
        [Mmean, Msd, Mn] = deal(nan(J, nx));
        for j = 1:J
            if isfield(S.(names{j}), metrics{b})
                T = S.(names{j}).(metrics{b});
                Mmean(j,:) = T.mean;
                Msd(j,:)   = T.sd;
                Mn(j,:)    = T.n;
            end
        end
        if all(isnan(Mmean(:)))
            continue;
        end
        if strcmp(metrics{b}, 'ATT')
            % 推定値の平均の表には、真の ATT の平均を最初の行に入れる
            writeCSV(fullfile(outdir, 'table_mean_ATT.csv'), [{'Method'}, xhdr], ...
                     [{'True ATT'}, names], [S.trueATT; Mmean]);
        else
            writeCSV(fullfile(outdir, ['table_mean_' metrics{b} '.csv']), [{'Method'}, xhdr], names, Mmean);
        end
        if ~all(isnan(Msd(:)))           % RMSE は標準偏差が無いので作らない
            writeCSV(fullfile(outdir, ['table_sd_' metrics{b} '.csv']), [{'Method'}, xhdr], names, Msd);
        end
        writeCSV(fullfile(outdir, ['table_n_' metrics{b} '.csv']), [{'Method'}, xhdr], names, Mn);
        if strcmp(metrics{b}, 'RMSE')
            writeTeX(fullfile(outdir, 'table_RMSE.tex'), ...
                arrayfun(@(v) sprintf('$%s=%g$', texX, v), xvals, 'UniformOutput', false), ...
                strrep(names, '_', '\_'), Mmean, repmat({'%.4f'}, 1, nx), ...
                sprintf('RMSE of the ATT estimates for each value of $%s$ (%s).', texX, strrep(tag, '_', '\_')), ...
                ['tab:' tag]);
        end
    end

    % 論文の Table 1 の形（指定した x での全部の指標）
    tm   = {'ATT', 'bias', 'RMSE', 'ATTcum_err', 'KL_unobs', 'hellinger_unobs', 'logloss_unobs', ...
            'accuracy_unobs', 'ECE_unobs', 'RPS_unobs', 'cover', 'len', 'time', 'rank'};
    thdr = {'ATT', 'Bias', 'RMSE', 'CumATT_err', 'KL_unobs', 'Hellinger_unobs', 'Logloss_unobs', ...
            'Accuracy_unobs', 'ECE_unobs', 'RPS_unobs', 'Coverage', 'CI_length', 'Time_sec', 'Rank'};
    ttex = {'ATT', 'bias', 'RMSE', 'cum. ATT err.', 'KL', 'Hellinger', 'log loss', ...
            'accuracy', 'ECE', 'RPS', 'coverage', 'length', 'time', 'rank'};
    tfmt = {'%.4f', '%.4f', '%.4f', '%.4f', '%.4f', '%.4f', '%.4f', ...
            '%.4f', '%.4f', '%.4f', '%.3f', '%.3f', '%.2f', '%.1f'};
    Tab = nan(J, numel(tm));
    for j = 1:J
        for c = 1:numel(tm)
            if isfield(S.(names{j}), tm{c})
                Tab(j,c) = S.(names{j}).(tm{c}).mean(iTab);
            end
        end
    end
    base = sprintf('table_at_%s=%g', xname, xvals(iTab));
    writeCSV(fullfile(outdir, [base '.csv']), [{'Method'}, thdr], names, Tab);
    keep = any(~isnan(Tab), 1);          % TeX の表では、どの手法も NaN の列を省く
    cap = sprintf(['Results for $%s = %g$ (%s; the true ATT is %.4f on average). ' ...
                   'Coverage and length refer to the %g\\%% credible interval (EB only). ' ...
                   'Computation time is given in seconds.'], ...
                  texX, xvals(iTab), strrep(tag, '_', '\_'), S.trueATT(iTab), 100*opt.level);
    writeTeX(fullfile(outdir, [base '.tex']), ttex(keep), strrep(names, '_', '\_'), ...
             Tab(:, keep), tfmt(keep), cap, ['tab:' tag '_at']);

    %% 図 (1) 主な 4 つの指標（2×2）：bias, RMSE, 被覆率（EB が無ければ ECE）, 計算時間
    pm = {'bias', 'RMSE', 'cover', 'time'};
    if ~anyField(S, 'cover')
        pm{3} = 'ECE_unobs';
    end
    fh = newFig([1180 760]);
    hsL = [];
    labsL = {};
    for a = 1:4
        c = mod(a-1, 2);
        r = floor((a-1)/2);
        if nx > 1
            ax = axes('Position', [0.07+0.40*c, 0.55-0.47*r, 0.33, 0.36]);   % 右に凡例の場所をあける
        else
            ax = axes('Position', [0.13+0.49*c, 0.55-0.47*r, 0.35, 0.36]);   % 左に手法の名前の場所をあける
        end
        hold(ax, 'on');
        ib = find(strcmp(metrics, pm{a}), 1);
        if ~anyField(S, pm{a})
            axis(ax, 'off');
            continue;
        end
        if nx > 1
            drawRef(ax, pm{a}, opt.level, xlimPad(xvals), true);
            [labs, hs] = drawLines(ax, S, pm{a}, cols, mks, lss, fills);
            styleAxes(ax);
            set(ax, 'XLim', xlimPad(xvals));
            if strcmp(pm{a}, 'time')
                set(ax, 'YScale', 'log');
            end
            xlabel(ax, xlab, 'Interpreter', 'none');
            ylabel(ax, mlabel{ib});
            if numel(labs) > numel(labsL)    % 手法がいちばん多くそろった図の凡例を使う
                labsL = labs;
                hsL = hs;
            end
        else
            drawHBars(ax, S, pm{a}, 1, cols, alphas, opt.level);
            xlabel(ax, strrep(mlabel{ib}, ' (log scale)', ''));   % 横棒は普通の目盛り
        end
    end
    if nx > 1 && ~isempty(hsL)
        hl = legend(hsL, labsL, 'Interpreter', 'none', 'Box', 'off');
        try
            set(hl, 'Units', 'normalized', 'Position', [0.82 0.15 0.17 0.70]);
        catch
        end
    end
    try
        if nx > 1
            sgtitle(fh, tag, 'Interpreter', 'none');
        else
            sgtitle(fh, sprintf('%s (%s = %g)', tag, xname, xvals(1)), 'Interpreter', 'none');
        end
    catch
    end
    saveFig(fh, fullfile(outdir, ['fig_main_' tag]));

    %% 図 (2) 指標ごとの図
    for b = 1:numel(metrics)
        if ~anyField(S, metrics{b})
            continue;
        end
        if nx > 1
            % 横軸が x の線グラフ（手法ごとに 1 本）
            fh = newFig([860 460]);
            ax = axes('Position', [0.09 0.13 0.62 0.78]);
            hold(ax, 'on');
            drawRef(ax, metrics{b}, opt.level, xlimPad(xvals), true);
            [labs, hs] = drawLines(ax, S, metrics{b}, cols, mks, lss, fills);
            styleAxes(ax);
            set(ax, 'XLim', xlimPad(xvals));
            if strcmp(metrics{b}, 'time')
                set(ax, 'YScale', 'log');
            end
            xlabel(ax, xlab, 'Interpreter', 'none');
            ylabel(ax, mlabel{b});
            title(ax, tag, 'Interpreter', 'none');
            hl = legend(hs, labs, 'Interpreter', 'none', 'Box', 'off');
            try
                set(hl, 'Units', 'normalized', 'Position', [0.74 0.13 0.24 0.78]);
            catch
            end
            saveFig(fh, fullfile(outdir, sprintf('fig_%s_vs_%s', metrics{b}, xname)));
        else
            % x が 1 つだけ：手法ごとの横棒
            fh = newFig([720 max(360, 30*J+120)]);
            ax = axes('Position', [0.22 0.12 0.72 0.80]);
            hold(ax, 'on');
            drawHBars(ax, S, metrics{b}, 1, cols, alphas, opt.level);
            xlabel(ax, strrep(mlabel{b}, ' (log scale)', ''));     % 横棒は普通の目盛り
            title(ax, sprintf('%s (%s = %g)', tag, xname, xvals(1)), 'Interpreter', 'none');
            saveFig(fh, fullfile(outdir, sprintf('fig_%s', metrics{b})));
        end
    end

    %% 図 (3) tableAt の x での ATT_hat - ATT（繰り返しごとの点と、その平均）
    have = {};
    for j = 1:J
        if isfield(S.(names{j}), 'bias') && any(~isnan(S.(names{j}).bias.raw(iTab,:)))
            have{end+1} = names{j}; %#ok<AGROW>
        end
    end
    if ~isempty(have)
        nh = numel(have);
        fh = newFig([760 max(360, 30*nh+120)]);
        ax = axes('Position', [0.20 0.12 0.76 0.80]);
        hold(ax, 'on');
        plot(ax, [0 0], [0.4 nh+0.6], '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
        for y = 1:nh
            j = find(strcmp(names, have{y}), 1);
            e = S.(have{y}).bias.raw(iTab,:);
            e = e(~isnan(e));
            % 点が重ならないように縦に少しずらす（黄金比の列。乱数は使わない）
            jit = 0.6*(mod((0:numel(e)-1)*0.618034, 1) - 0.5);
            jit = jit - mean(jit);           % 1 個だけのときは真ん中に置く
            plot(ax, e, y+jit, 'o', 'MarkerSize', 4, 'Color', cols(j,:), 'LineStyle', 'none');
            mu = mean(e);
            plot(ax, [mu mu], y+[-0.4 0.4], '-', 'Color', [0.1 0.1 0.1], 'LineWidth', 2.5);
        end
        set(ax, 'YTick', 1:nh, 'YTickLabel', have, 'YDir', 'reverse', ...
                'YLim', [0.4 nh+0.6], 'TickLabelInterpreter', 'none');
        styleAxes(ax);
        xlabel(ax, 'ATT estimate - true ATT');
        title(ax, sprintf('%s, %s = %g (dots: replications, black bar: mean)', tag, xname, xvals(iTab)), ...
              'Interpreter', 'none');
        saveFig(fh, fullfile(outdir, sprintf('fig_ATT_err_at_%s=%g', xname, xvals(iTab))));
    end

    %% 要約（summary.txt）と、まとめた構造体（summary.mat）
    fid = fopen(fullfile(outdir, 'summary.txt'), 'w');
    fprintf(fid, '%s : %s = %s\n', tag, xname, mat2str(xvals));
    fprintf(fid, '真の ATT の平均 :%s\n', sprintf(' %.4f', S.trueATT));
    for b = 1:numel(metrics)
        if ~anyField(S, metrics{b})
            continue;
        end
        fprintf(fid, '\n[%s] 平均（件数）\n', metrics{b});
        for j = 1:J
            if ~isfield(S.(names{j}), metrics{b})
                continue;
            end
            T = S.(names{j}).(metrics{b});
            fprintf(fid, '%-13s', names{j});
            for ix = 1:nx
                fprintf(fid, ' %10.4g(%d)', T.mean(ix), T.n(ix));
            end
            fprintf(fid, '\n');
        end
    end
    % 選ばれたランクは、条件ごとに中央値・範囲・度数も書く（export_sim_results と同じ）
    if anyField(S, 'rank')
        fprintf(fid, '\n[rank] 選ばれたランク：中央値・範囲・度数（値:回数）\n');
        for j = 1:J
            if ~isfield(S.(names{j}), 'rank')
                continue;
            end
            V = S.(names{j}).rank.raw;
            fprintf(fid, '%s\n', names{j});
            for ix = 1:nx
                w = V(ix, ~isnan(V(ix,:)));
                if isempty(w)
                    continue;
                end
                fprintf(fid, '  %-10s 中央値 %g, 範囲 [%g, %g], 度数 %s\n', xhdr{ix}, ...
                        median(w), min(w), max(w), countStr(w));
            end
        end
    end
    fclose(fid);
    save(fullfile(outdir, 'summary.mat'), 'S');
end


%% ===== このファイルの中だけで使う関数 =====

function V = rawValues(Rm, metric)
% R.(手法) から、指標のもとになる行列（パラメータの数 × nmc）をとる
    switch metric
        case {'bias', 'RMSE'}
            src = 'ATT_err';
        otherwise
            src = metric;
    end
    if isfield(Rm, src)
        V = Rm.(src);
    else
        V = [];
    end
end

function tf = anyField(S, metric)
% どれか 1 つの手法にでも、その指標の結果があるか
    tf = any(cellfun(@(m) isfield(S.(m), metric), S.methods));
end

function [labs, hs] = drawLines(ax, S, metric, cols, mks, lss, fills)
% 手法ごとに平均の線を描く（Inf は描かない。計算時間は対数の軸なので 0 以下も描かない）
    labs = {};
    hs = [];
    for j = 1:numel(S.methods)
        m = S.methods{j};
        if ~isfield(S.(m), metric)
            continue;
        end
        y = S.(m).(metric).mean;
        y(isinf(y)) = NaN;
        if strcmp(metric, 'time')
            y(y <= 0) = NaN;               % Oracle（時間 0）など
        end
        h = plot(ax, S.x, y, lss{j});
        set(h, 'Color', cols(j,:), 'LineWidth', 1.8, 'Marker', mks{j}, 'MarkerSize', 6, ...
               'MarkerFaceColor', fills{j});
        labs{end+1} = m; %#ok<AGROW>
        hs = [hs; h];    %#ok<AGROW>
    end
end

function drawHBars(ax, S, metric, ix, cols, alphas, level)
% x が 1 つだけのとき：手法ごとの横棒（上から R の並び）
    labs = {};
    for j = 1:numel(S.methods)
        m = S.methods{j};
        if ~isfield(S.(m), metric)
            continue;
        end
        v = S.(m).(metric).mean(ix);
        if ~isfinite(v)
            continue;
        end
        y = numel(labs) + 1;
        patch(ax, [0 v v 0], [y-0.35 y-0.35 y+0.35 y+0.35], cols(j,:), ...
              'EdgeColor', cols(j,:), 'FaceAlpha', alphas(j));
        labs{end+1} = m; %#ok<AGROW>
    end
    n = max(numel(labs), 1);
    drawRef(ax, metric, level, [0.4 n+0.6], false);
    set(ax, 'YTick', 1:numel(labs), 'YTickLabel', labs, 'YDir', 'reverse', ...
            'YLim', [0.4 n+0.6], 'TickLabelInterpreter', 'none');
    styleAxes(ax);
end

function drawRef(ax, metric, level, lim, horizontal)
% 基準の破線：bias は 0、被覆率は信用区間の水準（0.95）。ほかの指標では何もしない
    switch metric
        case 'bias'
            v = 0;
        case 'cover'
            v = level;
        otherwise
            return;
    end
    if horizontal                          % 線グラフ（横軸が x）：横の線
        plot(ax, lim, [v v], '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
    else                                   % 横棒：縦の線
        plot(ax, [v v], lim, '--', 'Color', [0.35 0.35 0.35], 'LineWidth', 1);
    end
end

function [cols, mks, lss, fills, alphas] = methodStyle(methods)
% 手法ごとに決まった色・マーカー・線の種類（どの図でも同じ手法は同じ見た目）。
% MaxNorm, TraceNorm, MMGN, EB1, EB2 の色は export_sim_results.m と同じ。
% 固定効果つき（*_FE）と共変量つき（*X）は、もとの手法と同じ色で、破線・白抜き・薄い棒にする。
% export_causal_att.m も同じ表を使う（変えるときは両方を変える）。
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
    lss = cell(1, J);
    fills = cell(1, J);
    alphas = ones(1, J);
    other = lines(max(J, 1));              % 表に無い手法の色
    for j = 1:J
        k = find(strcmp(tbl(:,1), methods{j}), 1);
        if isempty(k)
            cols(j,:) = other(j,:);
            mks{j} = 'o';
            lss{j} = '-';
        else
            cols(j,:) = tbl{k,2}/255;
            mks{j} = tbl{k,3};
            lss{j} = tbl{k,4};
        end
        if strcmp(lss{j}, '-')
            fills{j} = cols(j,:);
        else
            fills{j} = 'w';
            alphas(j) = 0.45;
        end
    end
end

function v = meanNaN(V)
% 行ごとの平均（NaN を除く。全部 NaN なら NaN）
    n = sum(~isnan(V), 2);
    W = V;
    W(isnan(W)) = 0;
    v = (sum(W, 2) ./ n)';
    v(n == 0) = NaN;
end

function v = stdNaN(V)
% 行ごとの標準偏差（NaN を除く。1 件以下なら NaN）
    v = nan(1, size(V,1));
    for i = 1:size(V,1)
        x = V(i, ~isnan(V(i,:)));
        if numel(x) > 1
            v(i) = std(x);
        end
    end
end

function lim = xlimPad(x)
    d = (max(x) - min(x)) * 0.05;
    if d == 0
        d = 1;
    end
    lim = [min(x) - d, max(x) + d];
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
% export_sim_results.m と同じ（.png は 300 dpi、.pdf はベクター、.fig も保存）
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
    u = unique(w(:))';
    c = arrayfun(@(a) sum(w == a), u);
    s = strjoin(arrayfun(@(a, n) sprintf('%g:%d', a, n), u, c, 'UniformOutput', false), '  ');
end
