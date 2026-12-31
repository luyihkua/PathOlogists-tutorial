function R = po_tests(kind, S, Labels, Block, D, opt)
%PO_TESTS  The tests of analyzepws_gui.m, for the pathways (rows of S).
%   Rows are independent; slow tests run in PARFOR.
%   kind 'binary'      D.g1, D.g2 (logical), opt.Test 'ttest'|'ranksum'; opt.Cutoffs: cell
%                      with a cut-off per block, also the contingency test (PO_STATES)
%        'correlation' D.Value, D.Keep
%        'survival'    D.Survival, D.Censor, D.Keep, opt.MinGroup, opt.Random
%   R: Test, Names (ranked), Order, Cols, Values (ranked), Data, extra fields.
    m = size(S,1);
    R = struct('Test',kind);
    p = NaN(m,1);
    switch kind
        case 'binary'
            A = S(:,D.g1);
            B = S(:,D.g2);
            ok = find(max([A B],[],2)-min([A B],[],2) > 1e-6);
            q = NaN(numel(ok),1);
            z = p;
            a = A(ok,:);
            b = B(ok,:);
            if strcmp(opt.Test,'ranksum')
                np = po_parallel();
                parfor (i = 1:numel(ok), np*(np > 1))
                    q(i) = ranksum(a(i,:)', b(i,:)');
                end
                z(ok) = ranksum_z([a b], size(a,2));
            elseif ~isempty(ok)
                % two-sample t-test, equal variances (TTEST2), all rows at once
                n1 = size(a,2);
                n2 = size(b,2);
                v = n1+n2-2;
                s2 = (sum(bsxfun(@minus,a,mean(a,2)).^2,2) + sum(bsxfun(@minus,b,mean(b,2)).^2, ...
                    2))/v;
                tt = (mean(a,2)-mean(b,2)).^2./(s2*(1/n1+1/n2));
                q = betainc(v./(v+tt), v/2, 0.5);
                q(s2 == 0) = 0;
                z(ok) = sign(mean(a,2)-mean(b,2)).*sqrt(tt);
            end
            p(ok) = q(:);
            R.Cols = {'P_value','P_Bonferroni','Adj_P_BH','Mean_group1','Mean_group2', ...
                'Statistic'};
            V = [p bonf(p,Block) bh(p,Block) mean(A,2) mean(B,2) z];
            R.Data = [A B];
            R.Group = [ones(1,size(A,2)) 2*ones(1,size(B,2))];
            if isfield(opt,'Cutoffs') && ~isempty(opt.Cutoffs)
                R.States = states(A, B, Block, opt.Cutoffs);
                R.Cols = [R.Cols {'State_P','State_adj_P_BH'}];
                V = [V R.States.P bh(R.States.P,Block)];
            end
        case 'correlation'
            k = D.Keep(:) & ~isnan(D.Value(:));
            v = D.Value(k);
            v = v(:);
            X = S(:,k);
            r = p;
            % Pearson r, Student t p-value
            n = numel(v);
            dv = v' - mean(v);
            dx = bsxfun(@minus, X, mean(X,2));
            s = sum(dx.^2,2);
            g = max(X,[],2)-min(X,[],2) > 1e-6;
            r(g) = max(-1, min(1, (dx(g,:)*dv')./sqrt(s(g)*sum(dv.^2))));
            p(g) = betainc(1-r(g).^2, (n-2)/2, 0.5);
            R.Cols = {'P_value','P_Bonferroni','Adj_P_BH','Rho'};
            V = [p bonf(p,Block) bh(p,Block) r];
            R.Data = X;
            R.Value = v;
            R.Keep = k;
        case 'survival'
            k = D.Keep(:) & ~isnan(D.Survival(:)) & ~isnan(D.Censor(:));
            t = D.Survival(k);
            c = double(D.Censor(k) ~= 0);
            t = t(:);
            c = c(:);
            X = S(:,k);
            pc = p;
            hr = p;
            lo = p;
            hi = p;
            hs = p;
            R.Group = cell(m,1);
            if numel(t) < 2*opt.MinGroup || all(c)
                error('Too few samples with survival data, or no event among them.');
            end
            G = cell(m,1);
            random = opt.Random;
            least = opt.MinGroup;
            seed = 0;
            if isfield(opt,'Seed')
                seed = opt.Seed;
            end
            np = 1;
            if m > 2000
                np = po_parallel();
            end
            parfor (i = 1:m, np*(np > 1))
                [G{i}, p(i), pc(i), hr(i), lo(i), hi(i), hs(i)] = one_survival(X(i,:)', t, c, ...
                    least, random, seed+i);
            end
            R.Group = G;
            R.Cols = {'P_logrank','P_logrank_Bonferroni','Adj_P_logrank_BH','P_Cox', ...
                'P_Cox_Bonferroni','Adj_P_Cox_BH','Hazard_ratio','HR_CI95_low','HR_CI95_high','HR_per_SD'};
            V = [p bonf(p,Block) bh(p,Block) pc bonf(pc,Block) bh(pc,Block) hr lo hi hs];
            R.Data = X;
            R.Time = t;
            R.Censor = c;
            R.Keep = k;
    end
    q = p;
    q(isnan(q)) = Inf;
    [q, R.Order] = sort(q);  %#ok<ASGLU>
    R.Names = Labels(R.Order);
    R.Values = V(R.Order,:);
end

function z = ranksum_z(D, n1)
    % z of the rank-sum test (normal approximation, ties): positive if the first n1 columns
    % are higher than the others.
    n = size(D,2);
    z = NaN(size(D,1),1);
    for i = 1:size(D,1)
        r = tiedrank(D(i,:));
        z(i) = (mean(r(1:n1))-(n+1)/2)/sqrt((n-n1)/n1*var(r)/n);
    end
end

function [g, p, pc, hr, lo, hi, hs] = one_survival(x, t, c, least, random, seed)
    % Split into a high and a low group (2-means), log-rank test and Cox model.
    g = [];
    [p, pc, hr, lo, hi, hs] = deal(NaN);
    % constant apart from rounding
    if any(isnan(x)) || max(x)-min(x) <= 1e-6
        return;
    end
    % own seed per row: same result for any number of workers
    if random
        rng(seed, 'twister');
        k = kmeans(x, 2);
    else
        k = po_twomeans(x);
    end
    if min(sum(k==1), sum(k==2)) < least
        return;
    end
    high = k == 1;
    if mean(x(k==1)) < mean(x(k==2))
        high = k == 2;
    end
    g = 2 - high';
    p = logrank1([t(high) c(high)], [t(~high) c(~high)]);
    try
        [b, l, H, s] = coxphfit(x, t, 'Censoring', c);  %#ok<ASGLU>
        pc = s.p;
        hr = exp(b);
        lo = exp(b-1.96*s.se);
        hi = exp(b+1.96*s.se);
        hs = exp(b*std(x));
    catch
    end
end

function T = states(A, B, block, cutoffs)
    % PO_STATES for every metric, in the order of the rows.
    T = struct();
    for b = unique(block)'
        k = block == b;
        s = po_states(A(k,:), B(k,:), cutoffs{b});
        for f = fieldnames(s)'
            if ~isfield(T, f{1})
                T.(f{1}) = NaN(numel(block),1);
            end
            T.(f{1})(k) = s.(f{1});
        end
    end
end

function q = bonf(p, block)
    q = NaN(size(p));
    for b = unique(block)'
        k = block == b;
        q(k) = min(1, p(k)*sum(~isnan(p(k))));
    end
    q(isnan(p)) = NaN;   % MIN(1,NaN) is 1
end

function q = bh(p, block)
    q = NaN(size(p));
    for b = unique(block)'
        k = find(block == b & ~isnan(p));
        if isempty(k)
            continue;
        end
        [s, o] = sort(p(k));
        n = numel(s);
        a = s*n./(1:n)';
        for i = n-1:-1:1
            a(i) = min(a(i),a(i+1));
        end
        q(k(o)) = min(1, a);
    end
end
