function ids = po_parselink(str)
%PO_PARSELINK  Entrez Gene IDs in a link such as 'LL:841,LL:842' (get_parsedlink).
%   Also reads the notation for gene families, 'LL:5,(LL:7|LL:8)', see PO_JOINGENES.
%   HUMAN: marks a human gene without ortholog, NOID: a molecule without an Entrez Gene ID.
    ids = {};
    if any(str == '|') || ~isempty(regexp(str, 'HUMAN:|NOID:', 'once'))
        q = regexp(str, 'LL:([A-Za-z0-9]+)', 'tokens');
        ids = cellfun(@(x) x{1}, q, 'UniformOutput', false);
        return
    end
    s = strfind(str, 'LL:');
    c = strfind(str, ',');
    if isempty(s)
        return;
    end
    ids = cell(1, numel(s));
    for i = 1:numel(s)
        if numel(c) >= i
            ids{i} = str(s(i)+3:c(i)-1);
        else
            ids{i} = str(s(i)+3:end);
        end
    end
end
