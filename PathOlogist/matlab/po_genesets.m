function [names, genes] = po_genesets(P)
%PO_GENESETS  Entrez gene IDs per pathway.
%   Reads the table original_gene_sets instead of PwNames.mat/PwGenes.mat, which hold
%   garbled accented names and six gene lists with unreadable entries.
%   P (of PO_LOADDB, optional): includes the own pathway annotation.  For the other
%   databases the genes come from the rows of the pathways.
    if nargin < 1
        P = po_loaddb();
    end
    % the original database has its own lists of genes
    if P.Old
        own = P.Own;
        nums = P.OwnNums;
    else
        own = P.Names;
        nums = P.Nums;
    end
    if P.Old && P.BuiltIn
        [names, genes] = built_in();
        k = ~po_excluded(names);
        names = names(k);
        genes = genes(k);
    else
        names = {};
        genes = {};
    end
    if isempty(own)
        return;
    end
    g = cell(numel(own),1);
    [q, o] = sort(P.PwNum);  %#ok<ASGLU>
    [u, a] = unique(q, 'first');  %#ok<ASGLU>
    e = [a(2:end)-1; numel(q)];
    [tf, i] = ismember(nums, u);  %#ok<ASGLU>
    a = a(i);
    b = e(i);
    for i = 1:numel(g)
        r = sort(o(a(i):b(i)));
        e = regexp(strjoin(P.DB(r,6)', ' '), 'LL:([A-Za-z0-9]+)', 'tokens');
        v = zeros(1,numel(e));
        for k = 1:numel(e)
            v(k) = str2double(e{k}{1});
        end
        g{i} = unique(v(~isnan(v)));
    end
    names = [names; own];
    genes = [genes; g];
end

function [names, genes] = built_in()
    T = po_pathdb('table', 'original_gene_sets', 2);
    names = T(2:end,1);
    genes = cell(numel(names),1);
    for i = 1:numel(names)
        genes{i} = unique(str2double(regexp(T{i+1,2}, '\d+', 'match')));
    end
end
