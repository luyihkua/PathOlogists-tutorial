"""Worker processes for the slow steps (gamma fits, pathway scores, tests).

The number of workers is, in this order: the number asked for; the number in the
environment variable PATHOLOGIST_CPUS; the CPUs that a cluster gave the job (SLURM, Grid
Engine, PBS, LSF); the CPUs this process may use. Results do not depend on the number of
workers.
"""

import atexit
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor

_pool = None
_size = 0
CPUS = ('PATHOLOGIST_CPUS', 'SLURM_CPUS_PER_TASK', 'NSLOTS', 'PBS_NP', 'NCPUS', 'LSB_DJOB_NUMPROC')
THREADS = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')


def workers(n=None):
    if not n:
        n = next((int(v) for v in map(os.environ.get, CPUS) if v and v.isdigit() and int(v)), 0)
    if not n:
        try:
            n = len(os.sched_getaffinity(0))
        except AttributeError:  # macOS, Windows
            n = os.cpu_count() or 1
    if sys.platform == 'win32':
        n = min(int(n), 61)  # Windows does not allow more in one pool
    return max(1, int(n))


def close():
    global _pool, _size
    if _pool is not None:
        _pool.shutdown(wait=False, cancel_futures=True)
    _pool, _size = None, 0


atexit.register(close)


def _get(n):
    """One pool, kept between steps so that workers start only once."""
    global _pool, _size
    if _pool is None or _size != n:
        close()
        ctx = multiprocessing.get_context(
            'forkserver' if sys.platform.startswith('linux') else 'spawn'
        )
        old = {k: os.environ.get(k) for k in THREADS}
        if hasattr(ctx, 'set_forkserver_preload'):
            ctx.set_forkserver_preload([
                'pathologist.udp',
                'pathologist.analysis',
                'pathologist.metrics',
                'pathologist.gsea',
            ])
        # one thread per worker, or the workers slow each other down
        os.environ.update({k: '1' for k in THREADS})
        try:
            _pool = ProcessPoolExecutor(n, mp_context=ctx)
            _size = n
            list(_pool.map(abs, range(n)))
        finally:
            for k, v in old.items():
                os.environ.pop(k, None) if v is None else os.environ.__setitem__(k, v)
    return _pool


def run(fn, jobs, n_jobs=None, progress=None):
    """[fn(j) for j in jobs], in order. progress(fraction) may return False to
    cancel; the result is then None."""
    jobs = list(jobs)
    n = min(workers(n_jobs), len(jobs))
    out = []
    if n <= 1:
        results = map(fn, jobs)
    else:
        results = _get(workers(n_jobs)).map(fn, jobs)
    try:
        for i, r in enumerate(results):
            out.append(r)
            if progress and progress((i + 1) / len(jobs)) is False:
                if n > 1:
                    close()
                return None
    except BaseException:
        close()
        raise
    return out


def chunks(m, n_jobs=None, least=50, most=500):
    """Row ranges: about four per worker, so that all workers finish together."""
    k = int(min(most, max(least, -(-m // (4 * workers(n_jobs))))))
    return [(s, min(m, s + k)) for s in range(0, m, k)]
