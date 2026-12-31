function N = po_takegenes(N, k)
%PO_TAKEGENES  Normalized values (PO_NORMCOUNTS) of some genes; library sizes, TMM factors and
%   the offset are those of all genes.
    N.Expression = N.Expression(k,:);
    N.LogCPM = N.LogCPM(k,:);
    N.Zero = N.Zero(k,:);
end
