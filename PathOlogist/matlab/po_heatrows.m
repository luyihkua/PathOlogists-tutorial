function ix = po_heatrows(A, C, useA, useC, mode_, pct, sel)
%PO_HEATROWS  Rows of the two stacked metrics to show in the heatmap.
%   mode_ 'variable' keeps the top pct % most variable pathways of EACH metric
%   (the original index arithmetic showed wrong rows when both were ticked).
    n = max(size(A,1), size(C,1));
    ix = [];
    X = {A, C};
    use = [useA useC];
    for k = 1:2
        if ~use(k) || isempty(X{k})
            continue;
        end
        switch mode_
            case 'variable'
                if ~(pct >= 0 && pct <= 100)
                    error('Percent must be between 0 and 100.');
                end
                v = var(X{k},0,2);
                i = find(~isnan(v));
                [q, o] = sort(-v(i));  %#ok<ASGLU>
                i = i(o);
                i = i(1:round(pct*numel(i)/100));
            case 'selected'
                i = sel(:);
            otherwise
                i = (1:n)';
        end
        ix = [ix; i(~any(isnan(X{k}(i,:)),2)) + (k-1)*n];  %#ok<AGROW>
    end
end
