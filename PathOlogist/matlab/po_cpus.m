function n = po_cpus()
%PO_CPUS  Number of CPUs asked for or given to a cluster job; NaN if there is none.
%   The environment variable PATHOLOGIST_CPUS comes first, then the variables of SLURM, Grid
%   Engine, PBS and LSF.
    n = NaN;
    for k = {'PATHOLOGIST_CPUS','SLURM_CPUS_PER_TASK','NSLOTS','PBS_NP','NCPUS','LSB_DJOB_NUMPROC'}
        n = str2double(getenv(k{1}));
        if n > 0
            return;
        end
    end
end
