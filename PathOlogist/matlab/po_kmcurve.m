function [T, V, ct, cs] = po_kmcurve(time, censor)
%PO_KMCURVE  Kaplan-Meier curve: step times and survival; censored times and heights.
    time = time(:);
    censor = censor(:);
    T = 0;
    V = 1;
    for s = unique(time)'
        n = sum(time >= s);
        d = sum(time == s & censor == 0);
        T(end+1) = s;  %#ok<AGROW>
        V(end+1) = V(end)*(1-d/n);  %#ok<AGROW>
    end
    ct = sort(time(censor ~= 0));
    cs = arrayfun(@(q) V(find(T <= q, 1, 'last')), ct);
end
