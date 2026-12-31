function po_writegsea(file, G)
%PO_WRITEGSEA  All gene sets, strongest |NES| first; the columns of the usual GSEA
%   result table plus the symbols of the core genes.
    fid = fopen(file, 'w', 'n', 'UTF-8');
    fprintf(fid, 'ID\tDirection\tsetSize\tenrichmentScore\tNES\tpvalue\tp.adjust\tqvalue\trank\tCount\tGeneRatio\tleading_edge\tcore_enrichment\tcore_symbols\n');
    t = {'suppressed','activated'};
    for i = 1:numel(G.Names)
        v = G.Values(i,:);
        fprintf(fid, '%s\t%s\t%d', G.Names{i}, t{1+(v(3) > 0)}, v(1));
        fprintf(fid, '\t%s', num(v(2:6)));
        fprintf(fid, '\t%d\t%d\t%.6g\t%s\t%s\t%s\n', v(7), v(8), v(9), G.Leading{i}, ...
            strjoin(G.Genes(G.Core{i})','/'), strjoin(G.Symbols(G.Core{i})','/'));
    end
    fclose(fid);
end

function s = num(v)
    s = strrep(strjoin(arrayfun(@(x) sprintf('%.6g',x), v, 'UniformOutput', false), ...
        sprintf('\t')), 'NaN', 'nan');
end
