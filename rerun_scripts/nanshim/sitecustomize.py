# Rerun shim (env difference, not a method change): the old WSL conda numpy (MKL LAPACK) returned NaN from
# np.linalg.solve when the normal matrix held NaN/inf, so spp_vo_window.py's "restart from SPP / Doppler" net
# caught it. Mac numpy (OpenBLAS) raises LinAlgError instead. Only non-finite inputs are mapped to NaN.
import numpy as np, sys
_solve = np.linalg.solve
def solve(a, b):
    a_, b_ = np.asarray(a), np.asarray(b)
    if not (np.isfinite(a_).all() and np.isfinite(b_).all()):
        sys.stderr.write("[nanshim] non-finite system -> NaN\n")
        return np.full(np.broadcast_shapes(a_.shape[:-1], b_.shape[:-1] if b_.ndim > 1 else a_.shape[:-1]) + (b_.shape[-1:] if b_.ndim > 1 else ()), np.nan)
    return _solve(a, b)
np.linalg.solve = solve
