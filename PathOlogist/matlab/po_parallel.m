function n = po_parallel(n)
%PO_PARALLEL  Open a pool for PARFOR and return the number of workers.
%   n: workers wanted; default: the CPUs of a cluster job (PO_CPUS), otherwise the size of
%   the default pool.  Without Parallel Computing Toolbox the loops run one by one.
%   Results do not depend on the number of workers.
    if nargin < 1 || isempty(n)
        n = po_cpus();
    end
    if exist('parpool', 'file') ~= 2 || ~license('test','Distrib_Computing_Toolbox')
        n = 1;
        return;
    end
    p = gcp('nocreate');
    if isempty(p)
        if n == 1
            return;
        end
        try
            if n > 1
                try
                    c = parcluster('Processes');
                catch
                    c = parcluster('local');   % name before R2022b
                end
                c.NumWorkers = max(c.NumWorkers, n);
                p = parpool(c, n);
            else
                p = parpool();
            end
        catch ME
            warning('po_parallel:pool', 'No parallel pool, running on one core: %s', ME.message);
            n = 1;
            return
        end
    end
    n = p.NumWorkers;
end
