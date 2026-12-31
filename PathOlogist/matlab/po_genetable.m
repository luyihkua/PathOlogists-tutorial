function [ids, T] = po_genetable(species, folder)
%PO_GENETABLE  All genes of a species (Ensembl): data/gene_ids_<species>.txt.
%   species: 'human', 'mouse' or 'rat';  folder: default PO_DATADIR.
%   ids: cell {Ensembl ID, Entrez ID, symbol} of the genes with an Entrez Gene ID.
%   T:   all genes, with the columns of PO_GENEHEAD: chromosome, Ensembl ID, Entrez ID, symbol,
%        description.
    persistent key store
    if nargin < 2
        folder = po_datadir();
    end
    f = fullfile(folder, ['gene_ids_' species '.txt']);
    a = dir(f);
    if isempty(a)
        error('po_readcells:open', 'Cannot open file: %s', f);
    end
    k = sprintf('%s %.10f %d', f, a.datenum, a.bytes);
    if isempty(store)
        store = struct();
    end
    if ~isfield(key,species) || ~strcmp(key.(species), k)
        C = po_readcells(f, 5);
        C = C(2:end,:);
        z = ~cellfun('isempty', regexp(C(:,3), '^\d+$', 'once'));
        store.(species) = {C(z,2:4), C};
        key.(species) = k;
    end
    ids = store.(species){1};
    T = store.(species){2};
end
