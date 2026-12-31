function [need, t, few] = po_groupsize(cfg, n)
%PO_GROUPSIZE  Smallest number of samples per distribution, for n samples.
%   cfg.SizeUnit 'percent': cfg.MinSize percent of n; 'samples': cfg.MinSize samples.
%   need: never fewer than 3.  t: the limit in words.  few: why the states cannot
%   be determined in a study of n samples, '' if they can.
    least = 3;
    pc = strcmp(cfg.SizeUnit,'percent');
    if pc
        k = cfg.MinSize*n/100;
        t = sprintf('%g%% of the samples', cfg.MinSize);
    elseif strcmp(cfg.SizeUnit,'samples')
        k = cfg.MinSize;
        t = sprintf('%g samples', k);
    else
        error('po:input', 'SizeUnit must be ''percent'' or ''samples''.');
    end
    need = max(least, k);
    few = '';
    if ~(k >= least-1e-9)
        if pc
            a = sprintf('%g%% of %d samples is %.2g', cfg.MinSize, n, k);
            b = sprintf('Enter at least %g%%, or %d samples.', ceil(1000*least/n)/10, least);
        else
            a = sprintf('the size is %g', k);
            b = sprintf('Enter at least %d samples.', least);
        end
        if n < 2*least
            b = sprintf('At least %d samples are needed.', 2*least);
        end
        few = sprintf('Up/down states are not calculated: %s, and a group needs at least %d samples. These are too few samples to determine the up and down states. %s', ...
            a, least, b);
    elseif 2*k > n+1e-9
        few = sprintf('Up/down states are not calculated: two groups of %g samples do not fit into %d samples. Enter a smaller size.', ...
            k, n);
    end
end
