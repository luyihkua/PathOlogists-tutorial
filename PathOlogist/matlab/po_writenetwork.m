function d = po_writenetwork(folder, stem, N, s)
%PO_WRITENETWORK  'Text Output' of drawpw_gui: _molprobs, _act, _con, _cna, the tables
%   _nodes and _edges with the structure of the network (bg2text; all samples in one
%   file each), and the picture for sample s.
    if nargin < 4
        s = min(1, numel(N.Samples));
    end
    d = fullfile(folder, stem);
    if ~exist(d,'dir')
        mkdir(d);
    end
    [q, k] = unique(N.Rows(N.MolRow,5), 'first');  %#ok<ASGLU>
    names = N.Rows(N.MolRow(k),4);
    id = cellfun(@(a,b,c) sprintf('%s\t%s\t%s',a,b,c), N.Intxn, N.In, N.Out, 'UniformOutput', ...
        false);
    if ~isempty(N.Score)
        po_writematrix(fullfile(d,[stem '_molprobs.txt']), N.Score.RowProb(N.MolRow(k),:), ...
            names, N.Samples, 'Molecule', '%1.4f');
        h = sprintf('Interaction\tInputs\tOutputs');
        po_writematrix(fullfile(d,[stem '_act.txt']), N.Score.Activity, id, N.Samples, h, '%1.4f');
        po_writematrix(fullfile(d,[stem '_con.txt']), N.Score.Consistency, id, N.Samples, h, ...
            '%1.4f');
    end
    if numel(N.Nodes) >= 3000
        return;
    end
    a = fopen(fullfile(d,[stem '_nodes.txt']), 'w', 'n', 'UTF-8');
    fprintf(a, 'Sample\tNode\tName\tKind\tProbability_or_activity\n');
    b = fopen(fullfile(d,[stem '_edges.txt']), 'w', 'n', 'UTF-8');
    fprintf(b, 'Sample\tSource_node\tSink_node\tRole\tConsistency\n');
    t = {'molecule','interaction'};
    for j = 1:max(1,numel(N.Samples))
        n = 'all';
        if ~isempty(N.Samples)
            n = N.Samples{j};
        end
        for i = 1:numel(N.Nodes)
            v = NaN;
            if ~isempty(N.Score)
                if i <= N.nMol
                    v = N.Score.RowProb(N.MolRow(i),j);
                else
                    v = N.Score.Activity(i-N.nMol,j);
                end
            end
            fprintf(a, '%s\t%d\t%s\t%s\t%.4f\n', n, i, N.Nodes{i}, t{1+(i > N.nMol)}, v);
        end
        for i = 1:size(N.Edges,1)
            v = NaN;
            if ~isempty(N.Score)
                v = N.Score.Edge(N.Edges(i,3),j);
            end
            fprintf(b, '%s\t%d\t%d\t%s\t%.4f\n', n, N.Edges(i,1:2), N.Rows{N.Edges(i,3),10}, v);
        end
    end
    fclose(a);
    fclose(b);
    po_drawnetwork(N, s, fullfile(d,[stem '_network.png']));
end
