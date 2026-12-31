function d = po_datadir()
%PO_DATADIR  Folder that holds the pathway databases, pathway_database.txt.
    here = fileparts(mfilename('fullpath'));
    c = {getenv('PATHOLOGIST_DATA'), fullfile(here,'data'), fullfile(here,'..','data'), here, pwd};
    for k = 1:numel(c)
        if ~isempty(c{k}) && exist(fullfile(c{k},'pathway_database.txt'), 'file')
            d = c{k};
            return;
        end
    end
    error('pathway_database.txt not found: set the environment variable PATHOLOGIST_DATA.');
end
