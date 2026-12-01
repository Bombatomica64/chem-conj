import os

# The server is shared: keep BLAS single-threaded (small matrices; threads only add contention).
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
