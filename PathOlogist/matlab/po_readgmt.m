function [names, sets] = po_readgmt(file)
%PO_READGMT  Gene sets of a .gmt file: name, description, genes (tab separated).
    fid = fopen(file, 'r', 'n', 'UTF-8');
    if fid < 0
        error('Cannot open %s', file);
    end
    c = fread(fid, '*char')';
    fclose(fid);
    L = regexp(strrep(c, sprintf('\r'), ''), '\n', 'split');
    names = {};
    sets = {};
    for i = 1:numel(L)
        q = strtrim(regexp(L{i}, '\t', 'split'));
        if numel(q) > 2 && ~isempty(q{1})
            names{end+1,1} = q{1};
            g = q(3:end);
            sets{end+1,1} = unique(g(~cellfun('isempty',g)))';
        end
    end
    if isempty(names)
        error('No gene set found. A .gmt file has one set per line: name, description, genes, separated by tabs.');
    end
end
