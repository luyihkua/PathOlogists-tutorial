function [NodeLabels, IntxnMatrix, MolVals, MolSelect, N] = create_pw(GeneList, Metrics, ...
    MetricsLabels, P, target)
%CREATE_PW  Graph of every interaction that touches the listed molecules.
%   GeneList: cell array of molecule names as used in the database
%   Metrics, MetricsLabels (optional): values used to shade the molecules
%   P (optional): pathway annotation of PO_LOADDB;  target: see PO_CANVAS
    if nargin < 4
        P = po_loaddb();
    end
    if nargin < 5
        target = '';
    end
    k = ismember(P.DB(:,4), GeneList);
    A = P.DB(ismember(P.DB(:,11), P.DB(k,11)),:);
    if isempty(A)
        error('create_pw:none', 'None of the listed names occurs in the pathway database.');
    end
    N = po_network(A, 'Pathway Graph', [], {});
    NodeLabels = N.Nodes;
    n = numel(N.Nodes);
    IntxnMatrix = zeros(n);
    IntxnMatrix(sub2ind([n n], N.Edges(:,1), N.Edges(:,2))) = 1;
    MolVals = NaN(N.nMol,1);
    MolSelect = ismember(A(N.MolRow,4), GeneList);
    if nargin > 2 && ~isempty(Metrics)
        [tf, loc] = ismember(A(N.MolRow,4), MetricsLabels);
        MolVals(tf) = Metrics(loc(tf));
        v = MolVals/max(MolVals);
        N.Score = struct('RowProb',NaN(size(A,1),1), 'Activity',NaN(n-N.nMol,1), 'Consistency', ...
            NaN(n-N.nMol,1), 'Edge',NaN(size(A,1),1));
        N.Score.RowProb(N.MolRow) = v;
    end
    N.Marked = MolSelect;
    N.Samples = {'listed genes outlined'};
    po_drawnetwork(N, 1, target);
end
