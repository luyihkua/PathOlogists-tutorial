function c = po_settings(seed)
%PO_SETTINGS  Default settings of the two-gamma up/down model.
    if nargin < 1
        seed = 0;
    end
    % MinSize: smallest distribution, in percent of the non-zero samples ('percent') or in
    % samples ('samples'). parallel workers; [] = CPUs of a cluster job or default pool
    c = struct('MaxOverlap',0.50, 'MinSize',10, 'SizeUnit','percent', ...
        'SingleCutoff',1.0, 'RandomStarts',4, 'Seed',seed, 'Workers',[]);
end
