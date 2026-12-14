function T = export_mask_eval_ordered(S,outdir,tag)
%
% Figures and tables of causal_mask_eval_ordered.m: observed Y(0) cells
% close to the treated cells are hidden (mask_near_treatment), predicted,
% and compared with the actual categories.
%
% Input:
%   S:  struct with fields
%     names        method names (J x 1 cell; 'Oracle' = true P(Y(0)=c), synthetic data only)
%     k, nrep, data, mask, frac
%     Csoft        actual Y(0) (rows) x predicted Y(0) (columns), expected counts
%                  sum_i 1{y_i=c} P_hat_i(d)                    (k x k x nrep x J)
%     Chard        the same with the most probable category      (k x k x nrep x J)
%     acc, logloss, rps, patt, mae   metrics (J x nrep):
%                  accuracy of the most probable category, -log P_hat(y),
%                  ranked probability score, placebo ATT = mean(y - E_hat[Y(0)])
%                  (true value 0), mean |y - E_hat[Y(0)]|
%     ncell        number of evaluated cells (1 x nrep)
%     has_Y1       true if Y(1) is known on the hidden cells (synthetic data)
%     Ttrue, That  (if has_Y1) transitions Y(0) -> Y(1) on the hidden cells,
%                  true (k x k x nrep) and with the predicted Y(0) (k x k x nrep x J)
%   outdir:  output folder;  tag: prefix of the file names
%
% Output (files in outdir; T = the summary table as a struct):
%   <tag>_confusion_soft     k x k: of the cells with actual Y(0)=c, the share
%                            predicted as d [%] (soft = expected counts)
%   <tag>_confusion_hard     the same with the most probable category
%   <tag>_flow_actual_pred   flows actual Y(0) -> predicted Y(0)
%   <tag>_metrics            placebo ATT (bias, +-1.96 SE), accuracy, log loss, RPS
%   <tag>_transition_heatmap / _transition_alluvial   (if has_Y1) Y(0) -> Y(1)
%                            on the hidden cells, true and with the predicted Y(0)
%   <tag>_summary.csv, <tag>_confusion_soft.csv, <tag>_confusion_hard.csv
%   (and <tag>_transition.csv)
%
    if ~isfolder(outdir)
        mkdir(outdir);
    end
    names = S.names(:);
    J = numel(names);
    k = S.k;
    nrep = size(S.acc,2);
    mn = @(V) mean(V,2);
    se = @(V) std(V,0,2)/sqrt(size(V,2));
    patt = mn(S.patt);
    patt_se = se(S.patt);
    acc = mn(S.acc);
    ll = mn(S.logloss);
    rps = mn(S.rps);
    mae = mn(S.mae);
    Cs = cell(J,1);
    Ch = cell(J,1);
    for j=1:J
        Cs{j} = sum(S.Csoft(:,:,:,j),3)/nrep;
        Ch{j} = sum(S.Chard(:,:,:,j),3)/nrep;
    end
    dsoft = cellfun(@(G) trace(G)/max(sum(G(:)),eps),Cs);
    lab = sprintf('%s, %s, frac = %.2f, %d repetitions, %.0f cells per repetition', ...
        S.data,S.mask,S.frac,nrep,mean(S.ncell));

    % ---- 表 ----
    T = struct('method',{names},'placebo_ATT',patt,'SE',patt_se,'accuracy',acc, ...
               'logloss',ll,'RPS',rps,'MAE',mae,'diag_soft',dsoft);
    fid = fopen(fullfile(outdir,[tag '_summary.csv']),'w');
    fprintf(fid,'method,placebo_ATT(bias),SE,accuracy,logloss,RPS,MAE_E,diag_soft\n');
    for j=1:J
        fprintf(fid,'%s,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n',names{j},patt(j),patt_se(j), ...
            acc(j),ll(j),rps(j),mae(j),dsoft(j));
    end
    fclose(fid);
    write_long(fullfile(outdir,[tag '_confusion_soft.csv']),names,Cs,'Y0_actual','Y0_pred');
    write_long(fullfile(outdir,[tag '_confusion_hard.csv']),names,Ch,'Y0_actual','Y0_pred');

    fprintf('\n===== hidden Y(0) cells (%s) =====\n',lab);
    fprintf('%-13s %10s %8s %8s %8s %8s %8s\n','method','placeboATT','SE','acc','logloss','RPS','diag');
    for j=1:J
        fprintf('%-13s %10.4f %8.4f %8.3f %8.3f %8.4f %8.3f\n',names{j},patt(j),patt_se(j), ...
            acc(j),ll(j),rps(j),dsoft(j));
    end

    % ---- 図: 実際の Y(0) x 予測 ----
    ttl = cell(J,1);
    for j=1:J
        ttl{j} = sprintf('%s  (diag %.0f%%)',names{j},100*dsoft(j));
    end
    o = struct('norm','row','xlabel','predicted Y(0)','ylabel','actual Y(0)  (share of cells)', ...
               'sup',['actual x predicted [% of each row], soft (expected counts); ' lab]);
    ord_save_fig(ord_panel_grid('heatmap',Cs,ttl,o),fullfile(outdir,[tag '_confusion_soft']));
    for j=1:J
        ttl{j} = sprintf('%s  (acc %.0f%%)',names{j},100*acc(j));
    end
    o.sup = ['actual x predicted [% of each row], most probable category; ' lab];
    ord_save_fig(ord_panel_grid('heatmap',Ch,ttl,o),fullfile(outdir,[tag '_confusion_hard']));
    o = struct('left','actual','right','predicted', ...
               'sup',['actual Y(0) -> predicted Y(0) (soft; width = share of cells); ' lab]);
    ord_save_fig(ord_panel_grid('alluvial',Cs,names,o),fullfile(outdir,[tag '_flow_actual_pred']));

    % ---- 図: 指標 ----
    cols = method_colors(names);
    fh = figure('Visible','off','Color','w');
    set(fh,'Position',[50 50 1200 70+28*J],'PaperPositionMode','auto');
    y = (J:-1:1)';
    vals = {patt,acc,ll,rps};
    xl = {'placebo ATT = mean(y - E_{hat}[Y(0)])  (\pm1.96 SE; true 0)','accuracy','log loss','RPS'};
    for m=1:4
        ax = subplot(1,4,m);
        hold(ax,'on');
        v = vals{m};
        for j=1:J
            if m == 1
                plot(ax,v(j)+1.96*patt_se(j)*[-1 1],[y(j) y(j)],'-','Color',cols(j,:),'LineWidth',1.5);
                plot(ax,v(j),y(j),'o','MarkerFaceColor',cols(j,:),'MarkerEdgeColor',cols(j,:));
            else
                patch(ax,[0 v(j) v(j) 0],y(j)+0.3*[-1 -1 1 1],cols(j,:),'EdgeColor','none');
            end
        end
        ylim(ax,[0.4 J+0.6]);
        if m == 1
            plot(ax,[0 0],[0.4 J+0.6],'--','Color',[0.3 0.3 0.3]);
            set(ax,'YTick',1:J,'YTickLabel',flipud(names),'TickLabelInterpreter','none');
        else
            set(ax,'YTick',1:J,'YTickLabel',[]);
        end
        xlabel(ax,xl{m});
        set(ax,'Box','off','TickDir','out','FontSize',10);
        grid(ax,'on');
    end
    ord_save_fig(fh,fullfile(outdir,[tag '_metrics']));

    % ---- 図: 隠したセルでの Y(0) -> Y(1)（人工データのみ）----
    if isfield(S,'has_Y1') && S.has_Y1
        Ms = cell(J+1,1);
        Ms{1} = sum(S.Ttrue,3)/nrep;
        Gt = Ms{1}/sum(Ms{1}(:));
        ttl = cell(J+1,1);
        ttl{1} = 'Truth (actual Y(0) -> Y(1))';
        for j=1:J
            Ms{j+1} = sum(S.That(:,:,:,j),3)/nrep;
            Gj = Ms{j+1}/sum(Ms{j+1}(:));
            ttl{j+1} = sprintf('%s  (TV %.2f)',names{j},0.5*sum(abs(Gj(:)-Gt(:))));
        end
        write_long(fullfile(outdir,[tag '_transition.csv']),[{'Truth'}; names],Ms,'Y0','Y1');
        o = struct('norm','row','xlabel','Y(1)','ylabel','Y(0)  (share of cells)', ...
                   'sup',['P(Y(1)=d | Y(0)=c) [%] on the hidden cells (Y(0) predicted, soft); ' lab]);
        ord_save_fig(ord_panel_grid('heatmap',Ms,ttl,o),fullfile(outdir,[tag '_transition_heatmap']));
        o = struct('left','Y(0)','right','Y(1)', ...
                   'sup',['Y(0) -> Y(1) on the hidden cells (Y(0) predicted, soft); ' lab]);
        ord_save_fig(ord_panel_grid('alluvial',Ms,ttl,o),fullfile(outdir,[tag '_transition_alluvial']));
    end
end

function write_long(fname,names,Ms,rlab,clab)
    fid = fopen(fname,'w');
    fprintf(fid,'method,%s,%s,count_mean,share,row_share\n',rlab,clab);
    for j=1:numel(names)
        M = Ms{j};
        tot = sum(M(:));
        rs = sum(M,2);
        for a=1:size(M,1)
            for b=1:size(M,2)
                fprintf(fid,'%s,%d,%d,%.6g,%.6g,%.6g\n',names{j},a,b,M(a,b), ...
                    M(a,b)/max(tot,eps),M(a,b)/max(rs(a),eps));
            end
        end
    end
    fclose(fid);
end
