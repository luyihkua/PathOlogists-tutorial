function [p, z] = logrank1(x1, x2, varargin)
%LOGRANK1  Log-rank test for two groups, optionally with Kaplan-Meier curves.
%   p = logrank1(x1, x2, 'plotflag', 0|1, 'labels', {'high','low'}, 'yates', 0|1)
%   x1, x2: [time censor], censor 1 = censored, 0 = event (same as kmplot).
%   This function was called by analyzepws_gui.m but was missing from the
%   bundle.  Standard log-rank test with full risk sets (equals R survdiff);
%   'yates',1 applies the |O-E|-0.5 correction of Cardillo's logrank.m.
    o = struct('plotflag',0, 'labels',{{'group 1','group 2'}}, 'yates',0);
    for k = 1:2:numel(varargin)
        o.(varargin{k}) = varargin{k+1};
    end
    t = [x1(:,1); x2(:,1)];
    e = [x1(:,2); x2(:,2)] == 0;
    g = [true(size(x1,1),1); false(size(x2,1),1)];
    U = 0;
    V = 0;
    for s = unique(t(e))'
        r = t >= s;
        n = sum(r);
        n1 = sum(r & g);
        d = sum(e & t == s);
        d1 = sum(e & g & t == s);
        U = U + d1 - n1*d/n;
        if n > 1
            V = V + n1*(n-n1)*d*(n-d)/(n^2*(n-1));
        end
    end
    if V <= 0
        p = NaN;
        z = NaN;
    else
        z = sign(U)*abs(abs(U)-0.5*o.yates)/sqrt(V);
        p = erfc(abs(z)/sqrt(2));
    end
    if o.plotflag
        c = {[.75 .22 .17], [.13 .4 .67]};
        X = {x1, x2};
        h = zeros(1,2);
        hold on
        for k = 1:2
            [T, S, ct, cs] = km_curve(X{k});
            h(k) = stairs(T, S, 'Color',c{k}, 'LineWidth',1.8);
            plot(ct, cs, '+', 'Color',c{k});
        end
        hold off;
        ylim([0 1.05]);
        xlabel('Time');
        ylabel('Estimated survival');
        legend(h, o.labels);
        title(sprintf('Kaplan-Meier, log-rank p = %.3g', p));
    end
end

function [T, S, ct, cs] = km_curve(x)
    T = 0;
    S = 1;
    for s = unique(x(:,1))'
        n = sum(x(:,1) >= s);
        d = sum(x(:,1) == s & x(:,2) == 0);
        T(end+1) = s;  %#ok<AGROW>
        S(end+1) = S(end)*(1-d/n);  %#ok<AGROW>
    end
    ct = sort(x(x(:,2) == 1,1));
    cs = arrayfun(@(q) S(find(T <= q,1,'last')), ct);
end
