function T = export_transition_ordered(S,outdir,tag)
%
% Figures and tables of causal_transition_ordered.m (synthetic data, where
% both Y(0) and Y(1) are known on the treated cells).
%
% Input:
%   S:  struct with fields
%     names      method names (J x 1 cell; 'Oracle' = true P(Y(0)=c))
%     k          number of categories
%     ATT        estimated ATT (J x nmc)
%     ATT_true   sample ATT of each repetition (1 x nmc)
%     Ttrue      true transitions Y(0) -> Y(1) on the treated cells (k x k x nmc, counts)
%     That       transitions implied by the predictions, P_hat(Y(0)) -> Y(1)
%                (k x k x nmc x J)
%     C          true Y(0) (rows) x predicted Y(0) (columns) (k x k x nmc x J)
%     assign     'soft' | 'hard' (how the predictions were turned into counts)
%   outdir:  output folder;  tag: prefix of the file names
%
% Output (files in outdir; T = the summary table as a struct):
%   <tag>_ATT_bias          ATT estimates and bias (mean +- 1.96 SE), RMSE
%   <tag>_transition_heatmap   k x k table P(Y(1)=d | Y(0)=c) [%], Truth + methods
%   <tag>_transition_alluvial  flows Y(0) -> Y(1), Truth + methods
%   <tag>_updown            shares of cells that move down / stay / move up
%   <tag>_confusion_Y0      true Y(0) x predicted Y(0) [% of each true category]
%   <tag>_summary.csv       method, mean ATT, true ATT, bias, SE, SD, RMSE,
%                           TV distance of the transition table, down, same, up
%   <tag>_transition.csv    long table: name, from, to, mean count, share, row share
%   <tag>_confusion_Y0.csv  long table of the confusion tables
%
    if ~isfolder(outdir)
        mkdir(outdir);
    end
    names = S.names(:);
    J = numel(names);
    k = S.k;
    nmc = size(S.ATT,2);
    err = S.ATT-ones(J,1)*S.ATT_true;
    bias = mean(err,2);
    sd = std(err,0,2);
    se = sd/sqrt(nmc);
    rmse = sqrt(mean(err.^2,2));
    mATT = mean(S.ATT,2);

    Gt = sum(S.Ttrue,3);
    Gt = Gt/sum(Gt(:));
    Ms = cell(J+1,1);
    Ms{1} = sum(S.Ttrue,3)/nmc;
    tv = nan(J,1);
    ud = zeros(J+1,3);
    ud(1,:) = updown(Gt);
    for j=1:J
        Mj = sum(S.That(:,:,:,j),3);
        Ms{j+1} = Mj/nmc;
        Gj = Mj/sum(Mj(:));
        tv(j) = 0.5*sum(abs(Gj(:)-Gt(:)));
        ud(j+1,:) = updown(Gj);
    end
    allnames = [{'Truth'}; names];

    % ---- 表 ----
    T = struct('method',{names},'ATT',mATT,'ATT_true',mean(S.ATT_true)*ones(J,1), ...
               'bias',bias,'SE',se,'SD',sd,'RMSE',rmse,'TV',tv, ...
               'down',ud(2:end,1),'same',ud(2:end,2),'up',ud(2:end,3));
    fid = fopen(fullfile(outdir,[tag '_summary.csv']),'w');
    fprintf(fid,'method,ATT_mean,ATT_true_mean,bias,SE,SD,RMSE,TV_transition,down,same,up\n');
    fprintf(fid,'Truth,,%.6g,0,,,,0,%.6g,%.6g,%.6g\n',mean(S.ATT_true),ud(1,:));
    for j=1:J
        fprintf(fid,'%s,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n',names{j}, ...
            mATT(j),mean(S.ATT_true),bias(j),se(j),sd(j),rmse(j),tv(j),ud(j+1,:));
    end
    fclose(fid);
    write_long(fullfile(outdir,[tag '_transition.csv']),allnames,Ms,'Y0','Y1');
    Cs = cell(J,1);
    for j=1:J
        Cs{j} = sum(S.C(:,:,:,j),3)/nmc;
    end
    write_long(fullfile(outdir,[tag '_confusion_Y0.csv']),names,Cs,'Y0_true','Y0_pred');

    fprintf('\n===== ATT (%d repetitions; true sample ATT = %.4f) =====\n',nmc,mean(S.ATT_true));
    fprintf('%-13s %9s %9s %9s %9s %8s %7s %7s %7s\n','method','ATT','bias','SE','RMSE','TV','down','same','up');
    fprintf('%-13s %9s %9s %9s %9s %8s %7.3f %7.3f %7.3f\n','Truth','','','','','',ud(1,:));
    for j=1:J
        fprintf('%-13s %9.4f %9.4f %9.4f %9.4f %8.4f %7.3f %7.3f %7.3f\n',names{j}, ...
            mATT(j),bias(j),se(j),rmse(j),tv(j),ud(j+1,:));
    end

    % ---- 図 1: ATT と bias ----
    cols = method_colors(names);
    fh = figure('Visible','off','Color','w');
    set(fh,'Position',[50 50 1000 60+28*J],'PaperPositionMode','auto');
    y = (J:-1:1)';
    ax = subplot(1,3,1);
    hold(ax,'on');
    lo = min(S.ATT,[],2);
    hi = max(S.ATT,[],2);
    for j=1:J
        plot(ax,[lo(j) hi(j)],[y(j) y(j)],'-','Color',1-0.4*(1-cols(j,:)),'LineWidth',3);
        plot(ax,mATT(j),y(j),'o','MarkerFaceColor',cols(j,:),'MarkerEdgeColor',cols(j,:));
    end
    set(ax,'YTick',1:J,'YTickLabel',flipud(names),'TickLabelInterpreter','none');
    ylim(ax,[0.4 J+0.6]);
    xline_(ax,mean(S.ATT_true),'true ATT');
    xlabel(ax,'ATT (mean, range over repetitions)');
    title(ax,'ATT estimate');
    style_ax(ax);
    ax = subplot(1,3,2);
    hold(ax,'on');
    for j=1:J
        plot(ax,bias(j)+1.96*se(j)*[-1 1],[y(j) y(j)],'-','Color',cols(j,:),'LineWidth',1.5);
        plot(ax,bias(j),y(j),'o','MarkerFaceColor',cols(j,:),'MarkerEdgeColor',cols(j,:));
    end
    set(ax,'YTick',1:J,'YTickLabel',[]);
    ylim(ax,[0.4 J+0.6]);
    xline_(ax,0,'');
    xlabel(ax,'bias = mean(ATT_{hat} - ATT)  (\pm1.96 SE)');
    title(ax,'Bias');
    style_ax(ax);
    ax = subplot(1,3,3);
    hold(ax,'on');
    for j=1:J
        patch(ax,[0 rmse(j) rmse(j) 0],y(j)+0.3*[-1 -1 1 1],cols(j,:),'EdgeColor','none');
    end
    set(ax,'YTick',1:J,'YTickLabel',[]);
    ylim(ax,[0.4 J+0.6]);
    xlabel(ax,'RMSE');
    title(ax,'RMSE');
    style_ax(ax);
    ord_save_fig(fh,fullfile(outdir,[tag '_ATT_bias']));

    % ---- 図 2, 3: 遷移（ヒートマップとフロー）----
    if strcmp(S.assign,'hard')
        how = 'predicted Y(0) = most probable category';
    else
        how = 'predicted Y(0) = P_hat(Y(0)=c) (expected counts)';
    end
    ttl = allnames;
    ttl{1} = 'Truth (true Y(0) -> Y(1))';
    for j=1:J
        ttl{j+1} = sprintf('%s  (TV %.2f)',names{j},tv(j));
    end
    o = struct('norm','row','xlabel','Y(1)','ylabel','Y(0)  (share of cells)', ...
               'sup',['P(Y(1)=d | Y(0)=c) [%] on the treated cells; ' how]);
    ord_save_fig(ord_panel_grid('heatmap',Ms,ttl,o),fullfile(outdir,[tag '_transition_heatmap']));
    o = struct('left','Y(0)','right','Y(1)', ...
               'sup',['Y(0) -> Y(1) on the treated cells (width = share of cells); ' how]);
    ord_save_fig(ord_panel_grid('alluvial',Ms,ttl,o),fullfile(outdir,[tag '_transition_alluvial']));

    % ---- 図 4: 下がった / 同じ / 上がった の割合 ----
    fh = figure('Visible','off','Color','w');
    set(fh,'Position',[50 50 700 80+26*(J+1)],'PaperPositionMode','auto');
    ax = axes(fh);
    hold(ax,'on');
    cud = [0.27 0.46 0.71; 0.75 0.75 0.75; 0.86 0.37 0.34];
    yy = (J+1:-1:1)';
    for i=1:J+1
        left = 0;
        for c=1:3
            patch(ax,left+[0 ud(i,c) ud(i,c) 0],yy(i)+0.35*[-1 -1 1 1],cud(c,:),'EdgeColor','w');
            if ud(i,c) > 0.06
                text(ax,left+ud(i,c)/2,yy(i),sprintf('%.0f%%',100*ud(i,c)),'HorizontalAlignment','center', ...
                    'FontSize',8,'Color',[1 1 1]*(c~=2));
            end
            left = left+ud(i,c);
        end
    end
    set(ax,'YTick',1:J+1,'YTickLabel',flipud(allnames),'TickLabelInterpreter','none');
    xlim(ax,[0 1]);
    ylim(ax,[0.4 J+1.6]);
    xlabel(ax,'share of treated cells');
    title(ax,'Y(1) < Y(0) (blue) / Y(1) = Y(0) (grey) / Y(1) > Y(0) (red)');
    style_ax(ax);
    ord_save_fig(fh,fullfile(outdir,[tag '_updown']));

    % ---- 図 5: 真の Y(0) と予測した Y(0) ----
    ttl = cell(J,1);
    for j=1:J
        G = Cs{j};
        ttl{j} = sprintf('%s  (diag %.0f%%)',names{j},100*trace(G)/max(sum(G(:)),eps));
    end
    o = struct('norm','row','xlabel','predicted Y(0)','ylabel','true Y(0)  (share of cells)', ...
               'sup',['true Y(0) x predicted Y(0) on the treated cells [% of each row]; ' how]);
    ord_save_fig(ord_panel_grid('heatmap',Cs,ttl,o),fullfile(outdir,[tag '_confusion_Y0']));
end

function v = updown(G)
% 下がった（下三角）・同じ（対角）・上がった（上三角）の割合
    G = G/max(sum(G(:)),eps);
    v = zeros(1,3);
    v(1) = sum(sum(tril(G,-1)));
    v(2) = trace(G);
    v(3) = sum(sum(triu(G,1)));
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

function xline_(ax,x,lab)
    yl = ylim(ax);
    plot(ax,[x x],yl,'--','Color',[0.3 0.3 0.3]);
    if ~isempty(lab)
        text(ax,x,yl(2),[' ' lab],'VerticalAlignment','top','FontSize',8,'Color',[0.3 0.3 0.3]);
    end
end

function style_ax(ax)
    set(ax,'Box','off','TickDir','out','FontSize',10);
    grid(ax,'on');
end
