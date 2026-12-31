function po_viewqc(Q, target)
%PO_VIEWQC  Library size, genes found and median correlation per sample; red: to check.
    if nargin < 2
        target = '';
    end
    [p, f] = po_canvas(target, 'QC per sample', [1100 650]);
    t = {'Library size (million reads)','Genes found (count above 0)', ...
        'Median correlation with the other samples'};
    k = [1 3 5];
    n = numel(Q.Cols);
    for j = 1:3
        a = po_axes(p, [.07 1-.32*j+.06 .91 .19]);
        v = Q.Table(:,k(j));
        if j == 1
            v = v/1e6;
        end
        l = Q.Low(:,j);
        bar(a, find(~l), v(~l), .8, 'FaceColor',[.13 .4 .67], 'EdgeColor','none');
        if any(l)
            w = NaN(n,1);
            w(l) = v(l);
            bar(a, 1:n, w, .8, 'FaceColor',[.75 .22 .17], 'EdgeColor','none');
        end
        plot(a, [0 n+1], median(v)*[1 1], ':', 'Color',[.33 .33 .33]);
        y = [0 1.08*max(v)];
        if j == 3
            y = [max(0, min(v)-.3*(max(v)-min(v))) max(v)+.05*(max(v)-min(v))+eps];
        end
        set(a, 'YLim',y);
        title(a, t{j});
        if j == 3
            po_ticks(a, Q.Cols);
        else
            set(a, 'XTick',[], 'XLim',[0 n+1]);
        end
    end
    po_finish(p, f);
end
