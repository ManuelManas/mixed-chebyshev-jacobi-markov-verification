"""Compare direct row expansion and the interval algorithm for the signs of P."""

import argparse
import ast
import csv
import json
import math
import platform
import sys
from fractions import Fraction as Q
from pathlib import Path
from statistics import median
from time import perf_counter_ns

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent / "jacobi"))
import local_rows as lr

HEADER = ("q", "H", "alpha_3", "repetitions", "direct_rows", "interval_rows",
          "witnesses", "direct_ms", "interval_ms", "ratio", "timings_ms")
GRID = ((2, (5, 20, 32, 35, 38, 41, 44, 50, 100, 1000)),
        (1, (5, 12, 16, 20, 100, 1000)),
        (3, (5, 20, 25, 30, 35, 100, 1000)))


def cases():
    for q, heights in GRID:
        for H in heights:
            for x in (Q(0), Q(-1, 2)):
                yield q, H, x, 5 if H == 1000 else 7


def family(q, H, x):
    a = tuple(Q(j, q) for j in range(q))
    b = tuple(Q((j + 1) * H) for j in range(q))
    return a, b, (H + Q(1, 3), H + Q(2, 3), x)


def direct(a, b, alpha):
    """Scan all rows before the cutoff, even after finding a negative entry."""
    a, b, x = lr._parameters(a, b, alpha)
    p, q = len(x), len(a)
    M = math.floor(max(x) - min(x))
    K = max(0, math.floor(a[-1] - b[0]))
    cutoff = max(p * (M + 1), p + q * K - 1)
    first = {}
    for n in range(cutoff):
        m = max(n - p, 0)
        for k, v in enumerate(lr._expand(a, b, x, n)):
            if v.numerator <= 0:
                first.setdefault(-1 if v.numerator < 0 else 0, (n, m + k))
    return cutoff, cutoff, first


def check(condition, case, message):
    if not condition:
        raise ValueError(f"{case}: {message}")


def compare_answers(case, scan, intervals):
    q, H, x, _ = case
    cutoff, rows, first = scan
    other, samples, second = intervals
    check(cutoff == rows == other and first == second, case, "methods disagree")
    # Here p = 3 and K = 0. Check the sample count independently.
    D = (3 + q) * (4 + q) // 2
    limit = 3 + math.lcm(3, q) * (D + 1)
    check(rows == 3 * (H + (1 if x == 0 else 2)), case, "incorrect cutoff")
    check(samples == min(rows, limit), case, "incorrect sample count")
    if q == 2:
        expected = {} if x == 0 else {-1: (rows - 1, rows - 4)}
        check(first == expected, case, "incorrect result for q = 2")
    return rows, samples, first


def summaries(times):
    scan, intervals = map(median, times)
    return round(scan, 4), round(intervals, 4), round(scan / intervals, 3)


def verify():
    with (HERE / "benchmark.csv").open(newline="", encoding="utf-8") as f:
        reader = csv.reader(f)
        check(tuple(next(reader)) == HEADER, "CSV", "incorrect column names")
        records = list(reader)
    grid = list(cases())
    check(len(records) == len(grid) == 46, "CSV", "expected 46 cases")
    for case, record in zip(grid, records):
        check(len(record) == len(HEADER), case, "incorrect column count")
        check(record[:4] == list(map(str, case)), case, "unexpected parameters")
        data = family(*case[:3])
        answers = compare_answers(case, direct(*data), lr.decide(*data))
        saved = int(record[4]), int(record[5]), ast.literal_eval(record[6])
        check(saved == answers, case, "incorrect row counts or first positions")
        times = json.loads(record[10])
        check(len(times) == 2 and all(len(t) == case[3] for t in times),
              case, "incorrect number of timings")
        check(all(math.isfinite(v) and v > 0 for t in times for v in t),
              case, "invalid individual timing")
        check(summaries(times) == tuple(map(float, record[7:10])),
              case, "incorrect archived medians or ratio")
    print("All 46 cases agree on the first negative entry and the first zero of P "
          "or their absence. Row counts, recorded medians and ratios verified.")


def time_cases():
    print(platform.python_implementation(), platform.python_version(),
          platform.system(), platform.release(), platform.machine(), file=sys.stderr)
    methods = direct, lr.decide
    for method in methods:
        method(*family(2, 50, Q(0)))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(HEADER)
    for case in cases():
        data = family(*case[:3])
        times = [[], []]
        for k in range(case[3]):
            answers = [None, None]
            for j in ((0, 1) if k % 2 == 0 else (1, 0)):
                method = methods[j]
                start = perf_counter_ns()
                answer = method(*data)
                duration = (perf_counter_ns() - start) / 1e6
                times[j].append(duration)
                answers[j] = answer
            result = compare_answers(case, *answers)
        writer.writerow((*case, *result, *summaries(times), json.dumps(times)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", action="store_true",
                        help="print a fresh timing table as CSV to standard output")
    if parser.parse_args().time:
        time_cases()
    else:
        verify()
