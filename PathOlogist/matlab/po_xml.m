function X = po_xml(file, skip)
%PO_XML  Small XML reader for pathway files (KEGG KGML, BioPAX).
%   skip: names of elements to leave out with all they contain (saves memory).
%   Works on text alone, so no Java or toolbox is needed.  Returns one entry per
%   element, in document order:  X.Tag (without name space), X.Attr (text between
%   the brackets; read it with po_attr), X.Parent (0 for the root), X.Depth
%   (1 for the root) and X.Text.  A large file (the complete Reactome) is read in pieces,
%   each up to the end of an element below the root, as the indentation shows.
    size_ = 3e7;
    d = dir(file);
    if nargin < 2 || isempty(d) || d(1).bytes < 2*size_ || strcmpi(file(max(1,end-2):end), '.gz')
        if nargin < 2
            skip = {};
        end
        X = join_({parse(prepare(po_readtext(file), skip, {}), zeros(1,200), 0, 0)});
        return;
    end
    h = fopen(file, 'r');
    if h < 0
        error('Cannot open file: %s', file);
    end
    tidy = onCleanup(@() fclose(h));
    P = {};
    rest = '';
    up = zeros(1,200);
    at = 0;
    m = 0;
    e = {};
    while true
        b = fread(h, size_, 'uint8=>uint8')';
        t = [rest char(b(b ~= 13))];
        rest = '';
        if ~feof(h) && ~isempty(b)
            k = strfind(t, sprintf('\n  </'));
            if isempty(k)
                rest = t;
                continue;
            end
            j = k(end)+find(t(k(end)+1:end) == '>', 1);
            if isempty(j)
                j = k(end-1)+find(t(k(end-1)+1:end) == '>', 1);
            end
            rest = t(j+1:end);
            t = t(1:j);
        end
        t = native2unicode(uint8(t), 'UTF-8');
        if m == 0 && ~isempty(t) && double(t(1)) == 65279
            t = t(2:end);
        end
        [t, e] = prepare(t, skip, e);
        [P{end+1}, up, at, m] = parse(t, up, at, m);  %#ok<AGROW>
        if isempty(b) || (feof(h) && isempty(rest))
            break;
        end
    end
    X = join_(P);
end

function [t, e] = prepare(t, skip, e)
    % Text without comments and the elements to skip.  e: entities of the DOCTYPE line.
    t = regexprep(t, '<!--.*?-->|<\?.*?\?>', '');
    if ~isempty(skip)
        k = strjoin(skip, '|');
        t = regexprep(t, ['<(\w+:(?:' k '))(?=[\s>])(?:[^>]*/>|[^>]*>.*?</\1>)\s*'], '');
        t = regexprep(t, '\s\w+:datatype="[^"]*"', '');
    end
    d = regexp(t, '<!DOCTYPE[^\[>]*(\[.*?\])?\s*>', 'match', 'once');
    if ~isempty(d)
        e = regexp(d, '<!ENTITY\s+(\S+)\s+["'']([^"'']*)["'']', 'tokens');
        t = strrep(t, d, '');
    end
    for k = 1:numel(e)
        t = strrep(t, ['&' e{k}{1} ';'], e{k}{2});
    end
end

function [X, up, at, m] = parse(t, up, at, m)
    % Elements of one piece.  up, at: open elements; m: number of elements before it.
    [tok, txt] = regexp(t, '<(/?)([^\s/>]+)((?:[^>"'']|"[^"]*"|''[^'']*'')*)>', 'tokens', 'split');
    n = numel(tok);
    X = struct('Tag',{cell(n,1)}, 'Attr',{cell(n,1)}, 'Parent',zeros(n,1), 'Depth',zeros(n,1), ...
        'Text',{repmat({''},n,1)});
    i = 0;
    for k = 1:n
        q = tok{k};
        % empty tokens can be left out
        if numel(q) < 3
            q = [repmat({''},1,3-numel(q)) q];
        end
        if strcmp(q{1}, '/')
            at = max(0, at-1);
        else
            a = q{3};
            i = i+1;
            X.Tag{i} = q{2};
            X.Depth(i) = at+1;
            if at > 0
                X.Parent(i) = up(at);
            end
            if ~isempty(a) && a(end) == '/'
                X.Attr{i} = a(1:end-1);
            else
                X.Attr{i} = a;
                at = at+1;
                up(at) = m+i;
                if ~isempty(strtrim(txt{k+1}))
                    X.Text{i} = po_plain(txt{k+1});
                end
            end
        end
    end
    for f = {'Tag','Attr','Text','Parent','Depth'}
        X.(f{1}) = X.(f{1})(1:i);
    end
    if i > 0
        [u, a, b] = unique(X.Tag);  %#ok<ASGLU>
        u = regexprep(u, '^.*:', '');
        X.Tag = u(b(:));
        X.Tag = X.Tag(:);
    end
    m = m+i;
end

function X = join_(P)
    X = P{1};
    for f = {'Tag','Attr','Text','Parent','Depth'}
        q = cellfun(@(x) x.(f{1}), P, 'UniformOutput', false);
        X.(f{1}) = vertcat(q{:});
    end
    if isempty(X.Tag)
        error('This is not an XML file.');
    end
end
