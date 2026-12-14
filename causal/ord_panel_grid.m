function fh = ord_panel_grid(type,Ms,titles,opts)
%
% One figure with a k x k table per panel (one panel per method), drawn as
%   'heatmap'   colored table with the percentages written in the cells
%   'alluvial'  flows from the categories on the left to those on the right
%               (the width of a flow = the share of the cells)
% Used by export_transition_ordered and export_mask_eval_ordered.
%
% Input:
%   type:    'heatmap' | 'alluvial'
%   Ms:      cell array of k x k count tables (rows = left/row variable)
%   titles:  cell array of panel titles
%   opts:    struct with optional fields
%     norm     'row': percentages within each row (P(column | row)),
%              'all': percentages of all cells               ['row']
%     xlabel, ylabel   axis labels of the heatmap             ['', '']
%     left, right      labels over the two bars of the alluvial ['', '']
%     ncol     number of panels per row                       [4]
%     sup      title of the whole figure                      ['']
%
% Output:
%   fh:      figure handle (invisible; save it with ord_save_fig)
%
    if nargin < 4
        opts = struct();
    end
    if ~isfield(opts,'norm'),   opts.norm = 'row'; end
    if ~isfield(opts,'xlabel'), opts.xlabel = ''; end
    if ~isfield(opts,'ylabel'), opts.ylabel = ''; end
    if ~isfield(opts,'left'),   opts.left = ''; end
    if ~isfield(opts,'right'),  opts.right = ''; end
    if ~isfield(opts,'ncol'),   opts.ncol = 4; end
    if ~isfield(opts,'sup'),    opts.sup = ''; end
    n = numel(Ms);
    ncol = min(opts.ncol,n);
    nrow = ceil(n/ncol);
    if strcmp(type,'heatmap')
        w = 300; h = 290;
    else
        w = 300; h = 330;
    end
    top = 0;
    if ~isempty(opts.sup)
        top = 40;
    end
    fh = figure('Visible','off','Color','w');
    set(fh,'Position',[50 50 w*ncol h*nrow+top],'PaperPositionMode','auto');
    for j=1:n
        ax = subplot(nrow,ncol,j);
        switch type
            case 'heatmap'
                draw_heatmap(ax,Ms{j},titles{j},opts);
            case 'alluvial'
                draw_alluvial(ax,Ms{j},titles{j},opts);
            otherwise
                error('ord_panel_grid: unknown type %s',type);
        end
    end
    if ~isempty(opts.sup)
        if exist('sgtitle','file') == 2 || exist('sgtitle','builtin') == 5
            sgtitle(fh,opts.sup,'FontSize',13,'Interpreter','none');
        else
            annotation(fh,'textbox',[0 0.95 1 0.05],'String',opts.sup, ...
                'EdgeColor','none','HorizontalAlignment','center','FontSize',13, ...
                'Interpreter','none');
        end
    end
end

function draw_heatmap(ax,M,ttl,opts)
    k = size(M,1);
    tot = sum(M(:));
    rs = sum(M,2);
    if strcmp(opts.norm,'row')
        Z = 100*M./max(rs,eps);
        Z(rs == 0,:) = NaN;
        clim = [0 100];
    else
        Z = 100*M/max(tot,eps);
        clim = [0 max(max(Z(:)),1e-6)];
    end
    Zd = Z;
    Zd(isnan(Zd)) = 0;
    imagesc(ax,Zd,clim);
    try
        colormap(ax,heat_map());
    catch
        colormap(heat_map());
    end
    axis(ax,'image');
    hi = clim(1)+0.6*(clim(2)-clim(1));
    for a=1:k
        for b=1:k
            if isnan(Z(a,b))
                s = '-';
            elseif Z(a,b) < 0.5 && Z(a,b) > 0
                s = '<1';
            else
                s = sprintf('%.0f',Z(a,b));
            end
            if ~isnan(Z(a,b)) && Z(a,b) > hi
                tc = [1 1 1];
            else
                tc = [0.15 0.15 0.15];
            end
            text(ax,b,a,s,'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontSize',9,'Color',tc);
        end
    end
    % 行ラベルに各行の割合（何割のうち）を書く
    yl = cell(k,1);
    for a=1:k
        yl{a} = sprintf('%d (%.0f%%)',a,100*rs(a)/max(tot,eps));
    end
    set(ax,'XTick',1:k,'YTick',1:k,'YTickLabel',yl,'TickLength',[0 0],'FontSize',9);
    xlabel(ax,opts.xlabel,'Interpreter','none');
    ylabel(ax,opts.ylabel,'Interpreter','none');
    title(ax,ttl,'Interpreter','none','FontSize',11);
end

function draw_alluvial(ax,M,ttl,opts)
    k = size(M,1);
    tot = sum(M(:));
    hold(ax,'on');
    if tot <= 0
        axis(ax,'off');
        title(ax,ttl,'Interpreter','none');
        return
    end
    J = M/tot;
    g = 0.02;                       % 区画の間のすき間
    H = 1-(k-1)*g;
    bw = 0.12;                      % 棒の幅
    hl = sum(J,2)*H;
    hr = sum(J,1)'*H;
    lb = cumsum([0; hl(1:end-1)])+(0:k-1)'*g;     % 下から 1, 2, ..., k
    rb = cumsum([0; hr(1:end-1)])+(0:k-1)'*g;
    cols = cat_colors(k);
    offL = zeros(k,1);
    offR = zeros(k,1);
    t = linspace(0,1,40);
    s = 3*t.^2-2*t.^3;
    x = bw+(1-2*bw)*t;
    % 左の区画の中は行き先の小さい順、右の区画の中は出どころの小さい順に下から積む
    for a=1:k
        for b=1:k
            f = J(a,b)*H;
            if f <= 0
                continue
            end
            yl0 = lb(a)+offL(a);
            yr0 = rb(b)+offR(b);
            offL(a) = offL(a)+f;
            offR(b) = offR(b)+f;
            ybot = yl0+(yr0-yl0)*s;
            ytop = ybot+f;
            patch(ax,[x fliplr(x)],[ybot fliplr(ytop)],cols(a,:), ...
                'FaceAlpha',0.45,'EdgeColor','none');
        end
    end
    for c=1:k
        draw_block(ax,0,bw,lb(c),hl(c),cols(c,:),c,100*sum(J(c,:)),'left');
        draw_block(ax,1-bw,1,rb(c),hr(c),cols(c,:),c,100*sum(J(:,c)),'right');
    end
    text(ax,bw/2,1.05,opts.left,'HorizontalAlignment','center','FontSize',9,'Interpreter','none');
    text(ax,1-bw/2,1.05,opts.right,'HorizontalAlignment','center','FontSize',9,'Interpreter','none');
    xlim(ax,[-0.3 1.3]);
    ylim(ax,[-0.02 1.1]);
    axis(ax,'off');
    title(ax,ttl,'Interpreter','none','FontSize',11);
    hold(ax,'off');
end

function draw_block(ax,x0,x1,y0,h,col,c,pct,side)
    if h <= 0
        return
    end
    patch(ax,[x0 x1 x1 x0],[y0 y0 y0+h y0+h],col,'EdgeColor','w');
    if h > 0.035
        if sum(col.*[0.299 0.587 0.114]) < 0.5
            tc = [1 1 1];
        else
            tc = [0 0 0];
        end
        text(ax,(x0+x1)/2,y0+h/2,sprintf('%d',c),'HorizontalAlignment','center', ...
            'FontSize',9,'Color',tc,'FontWeight','bold');
    end
    if h > 0.02
        if strcmp(side,'left')
            text(ax,x0-0.02,y0+h/2,sprintf('%.0f%%',pct),'HorizontalAlignment','right','FontSize',8);
        else
            text(ax,x1+0.02,y0+h/2,sprintf('%.0f%%',pct),'HorizontalAlignment','left','FontSize',8);
        end
    end
end

function C = cat_colors(k)
% 順序カテゴリの色（低いカテゴリ = 濃い紫、高いカテゴリ = 黄、viridis に近い）
    anchors = [0.27 0.00 0.33; 0.23 0.32 0.55; 0.13 0.57 0.55; 0.37 0.79 0.38; 0.99 0.91 0.14];
    if k == 1
        C = anchors(3,:);
        return
    end
    C = interp1(linspace(0,1,5),anchors,linspace(0,1,k));
end

function cmap = heat_map()
    n = 256;
    c0 = [1 1 1];
    c1 = [0.05 0.25 0.55];
    t = linspace(0,1,n)';
    cmap = (1-t)*c0+t*c1;
end
