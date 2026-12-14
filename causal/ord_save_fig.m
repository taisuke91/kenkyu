function ord_save_fig(fh,base)
%
% Save a figure as base.png (300 dpi), base.pdf (vector) and base.fig,
% the same way as export_causal_results / export_sim_results, and close it.
%
    if exist('exportgraphics','file') == 2 || exist('exportgraphics','builtin') == 5
        exportgraphics(fh,[base '.png'],'Resolution',300);
        exportgraphics(fh,[base '.pdf'],'ContentType','vector');
    else
        print(fh,[base '.png'],'-dpng','-r300');
        try
            print(fh,[base '.pdf'],'-dpdf');
        catch
            warning('ord_save_fig: %s.pdf was not written', base);
        end
    end
    if exist('savefig','file') == 2
        savefig(fh,[base '.fig']);
    end
    close(fh);
end
