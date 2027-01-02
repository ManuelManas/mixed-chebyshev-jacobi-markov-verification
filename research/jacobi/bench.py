"""Auxiliary bidiagonal scan. Median wall-clock time, three calls per case, Python 3.9 or later.

Place local_rows.py and the reference finite_band.py in this directory.
Each call includes parameter validation. The reference method checks T
by a direct scan. The interval method locates the first negative and
zero entries of P. Both methods classify the same input systems.
"""
import platform
from fractions import Fraction as Q
from statistics import median
from time import perf_counter

import finite_band
from local_rows import _family, decide


def timed(function, data):
    times = []
    for _ in range(3):
        start = perf_counter()
        answer = function(*data)
        times.append(perf_counter()-start)
    return answer, 1000*median(times)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    print(platform.python_implementation(), platform.python_version(),
          platform.system(), platform.release(), platform.machine())
    print("Elapsed milliseconds, median of three calls, no file I/O in timings.")
    print("H,alpha_3,cutoff,samples,interval_ms,scan_ms,negative_row,negative_column")
    for H in (100, 1000, 10**6, 10**18, 10**60):
        for shift in (0, -Q(1, 2)):
            data = _family(H, shift)
            (N, count, found), elapsed = timed(decide, data)
            assert N == 3*(H+1+(shift < 0)) and count == 99
            assert found == ({} if shift == 0 else {-1: (N-1, N-4)})
            ref = "NA"
            if H <= 1000:
                answer, scan = timed(finite_band.decide, data)
                assert answer == (N, (1, 1), shift == 0, shift == 0)
                ref = f"{scan:.3f}"
            i, j = found.get(-1, ("NA", "NA"))
            print(H, shift, N, count, f"{elapsed:.3f}", ref, i, j,
                  sep=",", flush=True)


if __name__ == "__main__":
    main()
