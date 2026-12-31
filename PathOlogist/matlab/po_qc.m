function Q = po_qc(X, N, cols, meta, o)
%PO_QC  Quality control of the samples on the normalized expression.
%   X: N.Expression of PO_NORMCOUNTS;  meta: struct Names, Values (metadata columns)
%   o: Top (500 most variable genes), How ('pearson', 'spearman', 'distance'), Scale
%   Q.Similarity  every sample against every other, over all genes with a read
%   Q.Scores, Q.Share  principal components and their part of the variance
%   Q.Table, Q.TableCols, Q.Flags  measures per sample; a flag means more than 3
%                 robust SD (1.4826 x MAD, or 1.2533 x mean deviation if that is 0) below the median
%   Q.Links       {metadata column, component, type, R squared, p value}
    if nargin < 4
        meta = struct('Names',{{}}, 'Values',{{}});
    end
    if nargin < 5
        o = struct();
    end
    d = struct('Top',500, 'How','pearson', 'Scale',false);
    for f = fieldnames(o)'
        d.(f{1}) = o.(f{1});
    end
    o = d;
    n = size(X,2);
    S = similarity(X, o.How);
    [P, share, k] = pca_(X, o.Top, o.Scale);
    C = S;
    if strcmp(o.How,'distance')
        C = similarity(X, 'pearson');
    end
    r = zeros(n,1);
    for i = 1:n
        r(i) = median(C(i, [1:i-1 i+1:n]));
    end
    found = sum(~N.Zero,1)';
    lib = N.Library(:);
    t = {'low library size','few genes found','low correlation'};
    F = [low(log2(lib)) low(found) low(r)];
    flags = cell(n,1);
    for i = 1:n
        flags{i} = strjoin(t(F(i,:)), '; ');
    end
    Q = struct('Similarity',S, 'How',o.How, 'Scores',P, 'Share',share, 'Genes',k, 'Top', ...
        numel(k), 'Scale',o.Scale, 'Cols',{reshape(cols,1,[])}, 'Table', ...
        [lib N.Factors(:) found 100*mean(N.Zero,1)' r], 'TableCols', ...
        {{'Library_size','TMM_factor','Genes_found','Zero_percent','Median_correlation'}}, ...
        'Flags',{flags}, 'Low',F, 'Links',{cell(0,5)});
    for j = 1:numel(meta.Names)
        for i = 1:min(3,size(P,2))
            e = explained(P(:,i), meta.Values{j});
            if ~isempty(e)
                Q.Links(end+1,:) = [{meta.Names{j}, i} e];
            end
        end
    end
end

function C = similarity(X, how)
    X = X(any(X ~= 0, 2),:);
    n = size(X,2);
    if strcmp(how,'distance')
        g = X'*X;
        d = diag(g);
        C = sqrt(max(0, bsxfun(@plus,d,d')-2*g));
        return;
    end
    if strcmp(how,'spearman')
        for j = 1:n
            X(:,j) = ranks(X(:,j));
        end
    end
    Z = bsxfun(@minus, X, mean(X,1));
    s = sqrt(sum(Z.^2,1));
    C = (Z'*Z)./(s'*s);
    C = min(1, (C+C')/2);
    C(1:n+1:end) = 1;
end

function r = ranks(v)
    [s, o] = sort(v);
    n = numel(v);
    e = [find(diff(s) ~= 0); n];
    b = [1; e(1:end-1)+1];
    g = cumsum([1; diff(s) ~= 0]);
    r = zeros(n,1);
    m = (b+e)/2;
    r(o) = m(g);
end

function [P, share, k] = pca_(X, top, scale)
    % Samples in the space of the most variable genes; genes are centered.  The gene
    % with the largest weight has a positive weight, which fixes the sign.
    v = var(X,0,2);
    [q, k] = sort(-v);  %#ok<ASGLU>
    k = k(1:min(top,end));
    k = k(v(k) > 0);
    n = size(X,2);
    if n < 3 || numel(k) < 3
        error('po:input', 'The PCA needs at least 3 samples and 3 genes that vary.');
    end
    M = bsxfun(@minus, X(k,:), mean(X(k,:),2));
    if scale
        M = bsxfun(@rdivide, M, sqrt(v(k)));
    end
    [U, D, V] = svd(M, 'econ');  %#ok<ASGLU>
    s = diag(D);
    share = s.^2/sum(s.^2);
    m = min(numel(s), n-1);
    share = share(1:m);
    P = zeros(n,m);
    for i = 1:m
        [q, j] = max(round(abs(U(:,i))*1e10));  %#ok<ASGLU>
        P(:,i) = V(:,i)*s(i)*sign(U(j,i));
    end
end

function f = low(v)
    m = median(v);
    d = 1.4826*median(abs(v-m));
    if d == 0
        d = 1.2533*mean(abs(v-m));
    end
    f = d > 0 & v < m-3*d;
end

function e = explained(y, t)
    % Share of a component that a metadata column explains, and its p value: groups for
    % text, a straight line for numbers.  {} if it cannot be tested.
    e = {};
    t = strtrim(t(:));
    ok = ~ismember(t, {'','nan','NA','NaN'});
    x = str2double(t);
    y = y(ok);
    [u, q, g] = unique(t(ok));  %#ok<ASGLU>
    n = numel(y);
    if n < 4 || numel(u) < 2
        return;
    end
    total = sum((y-mean(y)).^2);
    line_ = all(isfinite(x(ok))) && numel(u) > 5;
    if total == 0 || (~line_ && numel(u) > n-2)
        return;
    end
    if line_
        z = x(ok)-mean(x(ok));
        w = y-mean(y);
        r2 = sum(z.*w)^2/(sum(z.^2)*sum(w.^2));
        a = 1;
        b = n-2;
        name = 'number';
    else
        s = 0;
        for i = 1:numel(u)
            w = y(g == i);
            s = s+sum((w-mean(w)).^2);
        end
        r2 = 1-s/total;
        a = numel(u)-1;
        b = n-numel(u);
        name = sprintf('%d groups', numel(u));
    end
    r2 = min(1, max(0, r2));
    e = {name, r2, betainc(1-r2, b/2, a/2)};
end
