function [U, T] = po_udp(X, cfg, w, offset)
%PO_UDP  Up/down probabilities for a genes x samples matrix (UDP_calc).
%   X: N.Expression of PO_NORMCOUNTS, where 0 means "no read".  A zero is not part
%   of the fit and gets UDP 0; the two gamma distributions describe the other
%   samples.  w: waitbar or [].  offset: N.Offset (the one-state cut-off is given in
%   log2-CPM).  Returns [] after Cancel.  Blocks of genes run in PARFOR.
    if nargin < 2 || isempty(cfg)
        cfg = po_settings();
    end
    if nargin < 3
        w = [];
    end
    if nargin < 4
        offset = 0;
    end
    X = double(X);
    [m, n] = size(X);
    if any(X(:) < 0)
        error('Expression values must be 0 or positive: use po_normcounts.');
    end
    pos = X ~= 0;
    c = sum(pos,2);
    U = zeros(m,n);
    [q, T] = po_gamma2(NaN(m,1), cfg, (0:m-1)', offset);  %#ok<ASGLU>
    T.Status(c == 0) = 5;
    f = fieldnames(T);
    B = {};
    for v = unique(c(c > 0))'
        % genes with the same number of non-zero samples are fitted together
        r = find(c == v);
        for s = 1:100:numel(r)
            B{end+1} = r(s:min(s+99,end));
        end
    end
    np = po_parallel(cfg.Workers);
    step = max(8, 4*np);
    done = 0;
    for s = 1:step:numel(B)
        k = s:min(s+step-1,numel(B));
        nb = numel(k);
        D = cell(1,nb);
        I = B(k);
        V = cell(1,nb);
        Q = cell(1,nb);
        for j = 1:nb
            r = I{j};
            Y = X(r,:)';
            D{j} = reshape(Y(pos(r,:)'), c(r(1)), numel(r))';
        end
        parfor (j = 1:nb, np*(np > 1))
            [V{j}, Q{j}] = po_gamma2(D{j}, cfg, I{j}-1, offset);
        end
        for j = 1:nb
            r = I{j};
            Y = zeros(n, numel(r));
            Y(pos(r,:)') = V{j}';
            U(r,:) = Y';
            for i = 1:numel(f)
                T.(f{i})(r,:) = Q{j}.(f{i});
            end
            done = done + numel(r);
        end
        if ~po_progress(w, done/sum(c > 0))
            U = [];
            return;
        end
    end
    T.Zeros = n - c;
end
