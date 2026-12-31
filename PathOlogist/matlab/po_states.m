function s = po_states(A, B, cutoff)
%PO_STATES  Contingency test: is a pathway on in more samples of one condition?
%   A, B: scores of the two conditions (pathways x samples).  A sample is on (active,
%   consistent) if its score is at or above the cut-off.  cutoff: a number, or [] for a
%   cut-off of its own for every pathway: the middle of the gap between its low and its high
%   scores (two-means over both conditions).
%   s: Ok, P (Fisher's exact test, two-sided), On1, On2 (samples that are on), Cutoff.
%   PO_STATEWORDS tells in which condition a pathway is on.
    D = [A B];
    m = size(D,1);
    n1 = size(A,2);
    n2 = size(B,2);
    s.Ok = ~any(isnan(D),2);
    s.Cutoff = 0.5*ones(m,1);
    if ~isempty(cutoff)
        s.Cutoff(:) = cutoff;
    else
        for i = find(s.Ok)'
            x = D(i,:);
            if max(x)-min(x) > 1e-6
                g = po_twomeans(x);
                s.Cutoff(i) = (max(x(g == 1))+min(x(g == 2)))/2;
            end
        end
    end
    % a score that differs from the cut-off by rounding only is at the cut-off
    on = bsxfun(@ge, D, s.Cutoff-1e-9);
    s.On1 = sum(on(:,1:n1),2);
    s.On2 = sum(on(:,n1+1:end),2);
    s.P = NaN(m,1);
    s.P(s.Ok) = fisher(s.On1(s.Ok), n1, s.On1(s.Ok)+s.On2(s.Ok), n2);
end

function p = fisher(a, n1, k, n2)
    % Many 2 x 2 tables with the same groups: sum of all tables that are not more likely
    % than the one observed.
    p = ones(numel(a),1);
    n = n1+n2;
    c = @(n,x) gammaln(n+1)-gammaln(x+1)-gammaln(n-x+1);
    for m = reshape(unique(k),1,[])
        x = max(0,m-n2):min(m,n1);
        q = exp(c(n1,x)+c(n2,m-x)-c(n,m));
        q = q/sum(q);
        for i = find(k == m)'
            p(i) = min(1, sum(q(q <= q(a(i)-x(1)+1)*(1+1e-7))));
        end
    end
end
