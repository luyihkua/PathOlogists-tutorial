function [names, sets, ids, kind] = po_setsfor(D, file, P)
%PO_SETSFOR  Gene sets, and the ID of every tested gene that matches them.
%   file: '' for the pathway annotation P of PO_LOADDB (Entrez IDs), or a .gmt file with Entrez
%   IDs, gene symbols or the row names of the count matrix (the best match is used).
    if isempty(file)
        [names, g] = po_genesets(P);
        sets = cell(size(g));
        for i = 1:numel(g)
            sets{i} = arrayfun(@(x) sprintf('%d',x), reshape(g{i},[],1), 'UniformOutput', false);
        end
        ids = D.Entrez;
        kind = 'Entrez';
        return
    end
    [names, sets] = po_readgmt(file);  %#ok<ASGLU>
    all_ = unique(vertcat(sets{:}));
    y = upper(D.Symbols);
    c = [sum(ismember(D.Entrez, all_) & ~cellfun('isempty',D.Entrez)), ...
        sum(ismember(D.Genes, all_)), sum(ismember(D.InFile, all_)), ...
        sum(ismember(y, upper(all_)) & ~cellfun('isempty',y))];
    [q, k] = max(c);  %#ok<ASGLU>
    t = {'Entrez','row names','names in the file','symbols'};
    kind = t{k};
    switch k
        case 1
            ids = D.Entrez;
        case 2
            ids = D.Genes;
        case 3
            ids = D.InFile;
        otherwise
            ids = y;
            for i = 1:numel(sets)
                sets{i} = unique(upper(sets{i}));
            end
    end
end
