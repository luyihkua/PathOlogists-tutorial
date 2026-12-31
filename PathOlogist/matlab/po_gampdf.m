function y = po_gampdf(x, a, b)
%PO_GAMPDF  Gamma density in log space (same values as gampdf, no toolbox).
    if ~(a > 0) || ~(b > 0) || ~isfinite(a) || ~isfinite(b)
        y = NaN(size(x));
        return;
    end
    y = zeros(size(x));
    k = x > 0;
    z = x(k)/b;
    y(k) = exp((a-1)*log(z) - z - gammaln(a)) / b;
    y(isnan(x)) = NaN;
end
