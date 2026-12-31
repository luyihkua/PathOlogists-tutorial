function k = po_excluded(names)
%PO_EXCLUDED  Which pathways belong to diseases or drugs?  They are not used.
%   k = po_excluded(names)   names: cell of pathway names;  k: logical, same size
%   s = po_excluded(number)  number: number of a KEGG map (text);  s: its section if it holds
%                            diseases or drugs, otherwise ''
%   Two tables in data/pathway_database.txt (PO_PATHDB):  excluded lists the pathways by name,
%   with the reason (section of the database, or name and content);  excluded_terms holds words
%   at the beginning of which a name is recognized, for pathways that come with updates or own
%   files.  Both can be extended with a text editor; the Python program reads them too.
    persistent key list words
    if ischar(names)
        k = '';
        if strncmp(names,'07',2)
            k = 'Drug Development';
        elseif ~isempty(regexp(names, '^(05|0493|0494|0495|0150|0152)', 'once'))
            k = 'Human Diseases';
        end
        return;
    end
    now_ = po_pathdb('stamp');
    if ~strcmp(key, now_)
        T = po_pathdb('table', 'excluded');
        list = plain(T(2:end,2));
        T = po_pathdb('table', 'excluded_terms');
        T = cellfun(@(t) regexptranslate('escape',lower(strtrim(t))), T(2:end,1), ...
            'UniformOutput', false);
        words = ['(?<![a-z])(' strjoin(T(:)','|') ')'];
        key = now_;
    end
    [u, q, at] = unique(names(:));  %#ok<ASGLU>
    u = plain(u);
    k = ismember(u, list) | ~cellfun('isempty', regexp(u, words, 'once'));
    k = reshape(k(at), size(names));
end

function t = plain(t)
    % Name for the comparison: lower case, without the mark of mouse and rat.
    t = regexprep(lower(strtrim(t(:))), '-inferred\)$', ')');
end
