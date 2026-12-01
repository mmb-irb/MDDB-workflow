# Shared setup of the numba kernels (grid-free energies, area per lipid)
#
# Kernel modules import this module, so numba is only loaded when an analysis with a kernel runs.

import os
import numba

from mddb_workflow.utils.auxiliar import get_available_cpus

# OpenMP threads spin-wait between parallel regions and slow everything down when the machine is busy (measured
# 2026-11-12: 0.45 s instead of 5 ms per call), so use numba's own thread pool, which does not spin, unless the user
# chose a layer. This must be set before the first parallel call in the process.
if 'NUMBA_THREADING_LAYER' not in os.environ:
    numba.config.THREADING_LAYER = 'workqueue'


def compile_kernel(function=None, *, parallel: bool = True):
    """Compile a kernel (parallel by default), cached on disk when numba finds a writable place for its cache.

    numba caches next to the kernel module, else in the user's cache directory, or in NUMBA_CACHE_DIR if set. When none
    is writable (e.g. a read-only install with a read-only home), caching raises at compile setup and the analysis could
    not run at all, so the kernel is compiled in every process instead (about 1.3 s, measured 2026-11-13).
    Use it as @compile_kernel or as @compile_kernel(parallel=False) for the serial functions kernels call.
    """
    def compile(function):
        try:
            return numba.njit(parallel=parallel, cache=True)(function)
        except RuntimeError:
            return numba.njit(parallel=parallel)(function)
    return compile if function is None else compile(function)


def get_thread_count() -> int:
    """Get the threads for the kernels: OMP_NUM_THREADS if set (the variable CMIP follows), else the CPUs available.

    numba's own default follows the CPUs this process may run on, but a SLURM job is not always pinned to the CPUs it
    requested, so the default is the workflow's count of available CPUs, which also reads the SLURM variables.
    """
    maximum = numba.config.NUMBA_NUM_THREADS
    requested = os.environ.get('OMP_NUM_THREADS', '')
    if requested.isdigit() and int(requested) > 0:
        return min(int(requested), maximum)
    return max(1, min(get_available_cpus(), maximum))
