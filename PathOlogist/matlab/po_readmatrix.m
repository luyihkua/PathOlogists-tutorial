function [X, rows, cols] = po_readmatrix(file)
%PO_READMATRIX  Matrix with one header row and one label column.
%   NA, NaN, blank and text cells become NaN.
    C = regexprep(po_readcells(file, [], true), '^"|"$', '');
    if size(C,1) < 2
        error('The file has no data rows.');
    end
    % trailing tabs
    while size(C,2) > 2 && all(cellfun('isempty', C(:,end)))
        C(:,end) = [];
    end
    head = C(1,:);
    C = C(2:end,:);
    n = size(C,2)-1;
    if isempty(head{end}) && ~isempty(head{1})
        cols = head(1:n);
    else
        cols = head(2:end);
    end
    if n < 1 || any(cellfun('isempty', cols))
        error('The number of column labels does not match the number of data columns.');
    end
    X = reshape(sscanf_cells(C(:,2:end)), size(C,1), n);
    rows = C(:,1);
    cols = strtrim(cols);
    if all(isnan(X(:)))
        error('No numeric data found. Is the file tab-delimited?');
    end
end

function v = sscanf_cells(C)
    % Fast numeric conversion; falls back to str2double when text cells occur.
    s = sprintf('%s ', C{:});
    v = sscanf(s, '%f');
    if numel(v) ~= numel(C) || any(cellfun('isempty', C(:)))
        v = str2double(C(:));
    end
end
