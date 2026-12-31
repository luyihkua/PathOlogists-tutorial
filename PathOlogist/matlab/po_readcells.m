function C = po_readcells(file, ncol, csv)
%PO_READCELLS  Tab-delimited text file -> cell array of strings.
%   Replaces importdata/textread: keeps empty cells and accepts CRLF line
%   ends, trailing tabs and extra columns.  With NCOL, exactly NCOL columns.
%   FILE can also be the text itself as bytes (uint8).
%   csv = true: a file without tabs in its first line is read as comma separated.
    if ischar(file)
        fid = fopen(file, 'r');
        if fid < 0
            error('po_readcells:open', 'Cannot open file: %s', file);
        end
        b = fread(fid, Inf, 'uint8=>uint8')';
        fclose(fid);
    else
        b = reshape(uint8(file),1,[]);
    end
    b(b == 13) = [];
    if numel(b) >= 3 && all(b(1:3) == [239 187 191])
        b = b(4:end);
    end
    txt = native2unicode(b, 'UTF-8');
    nl = sprintf('\n');
    tab = sprintf('\t');
    if nargin > 2 && csv
        k = [find(txt == nl, 1) numel(txt)];
        if ~any(txt(1:k(1)) == tab)
            tab = ',';
        end
    end
    if isempty(txt)
        C = cell(0, 1);
        return;
    end
    if txt(end) ~= nl
        txt(end+1) = nl;
    end
    % line ends, blank lines dropped
    e = find(txt == nl);
    e(diff([0 e]) == 1) = [];
    % columns per line
    t = cumsum(txt == tab);
    w = diff([0 t(e)]) + 1;
    if nargin < 2 || isempty(ncol)
        ncol = max(w);
    end
    if ~any(w ~= w(1))
        T = textscan(txt, repmat('%s', 1, w(1)), 'Delimiter', tab, 'Whitespace', '', ...
            'EndOfLine', nl);
        if all(cellfun('prodofsize', T) == numel(e))
            C = [T{:}];
            k = size(C,2);
            if k < ncol
                C(:,k+1:ncol) = {''};
            end
            C = C(:,1:ncol);
            return
        end
    end
    % uneven rows: split one by one
    C = repmat({''}, numel(e), ncol);
    s = [1 e(1:end-1)+1];
    for i = 1:numel(e)
        r = txt(s(i):e(i)-1);
        r(r == nl) = [];
        p = regexp(r, tab, 'split');
        m = min(numel(p), ncol);
        C(i,1:m) = p(1:m);
    end
end
