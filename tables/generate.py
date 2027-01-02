"""Recompute the paper's tables from exact input data. Python 3.9+, stdlib only."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import permutations
import json
from math import floor, prod
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent


def rationals(text):
    return tuple(map(Q, text.split()))


def field(values):
    return " ".join(map(str, values))


def jacobi_example():
    import check_exact_region as jac
    import local_rows
    from menor_inicial import calculate

    alpha, a, b = map(rationals, ("-1/6 1/6", "0 31/20 8/5", "1/2 2 3"))
    counts = [sum(max(0, floor(x-y)) for x in a) for y in b]
    assert counts == [2, 0, 0]
    cutoff, _, witnesses = local_rows.decide(a, b, alpha)
    assert cutoff == 4 and not witnesses
    # Compute T by triangular elimination on the scaled moment matrix.
    T = jac.recurrence(alpha, a, b, cutoff)
    rows = []
    for n, row in enumerate(T):
        lo, hi = max(0, n-len(alpha)), n+len(a)
        band = row[lo:hi+1]
        assert not any(row[:lo]+row[hi+1:]) and min(band) > 0
        rows.append((n, lo, hi, min(band), field(band)))
    assert sum(hi-lo+1 for _, lo, hi, _, _ in rows) == 21
    assert tuple(row[3] for row in rows) == rationals(
        "10439/54740 281853/10701670 1127412/1049707925 6209811/682000000000")
    yield "example_3_6", ["row", "first_col", "last_col", "min_T", "T_in_column_order"], rows
    minors = calculate(alpha, 50)
    assert all(v > 0 for v in minors[:50]) and minors[50] < 0
    yield "example_3_6_minors", ["order", "sign", "upper_initial_minor_s2"], [
        (k, 1 if value > 0 else -1, value) for k, value in enumerate(minors) if k]


def matrices(alpha, beta):
    from orden_beta import comprobar
    import pineiro

    # Independent elimination uses a longer bound based on the exponent spans.
    # Check every one of its rows, including the additional positive rows of P.
    cutoff, h, T, P, (_, nonnegative_P, nonnegative_T) = comprobar(alpha, beta)
    report = pineiro.decide(alpha, beta)
    assert report.cutoff <= cutoff and len(P) >= cutoff
    assert (report.p_stochastic, report.t_nonnegative) == (nonnegative_P, nonnegative_T)
    assert all(min(row) > 0 for row in P[report.cutoff:cutoff])
    assert nonnegative_P == (min(map(min, P[:report.cutoff])) >= 0)
    assert report.p_strict == (min(map(min, P[:report.cutoff])) > 0)
    assert report.t_strict == (min(map(min, T[:cutoff])) > 0)
    for n in range(cutoff):
        first, values = pineiro.row(alpha, beta, n)
        assert first == max(n-len(alpha), 0) and list(values) == P[n]
    return report, h, T[:cutoff], P[:cutoff]


def pineiro_examples(research):
    report, h, T, P = matrices(rationals("0"), rationals("1/2 0 1/4"))
    assert report.inversions == (0, 1, 1) and report.cutoff == 2 and len(P) == 3
    assert tuple(map(min, P)) == rationals("1/21 1/320 4/1547")
    assert h[1] == Q(-1, 2) and T[0][1] == Q(-16, 35)
    yield "parity", ["row", "inversions", "h", "min_P", "min_T", "first_col",
                     "P_in_column_order", "T_in_column_order"], [
        (i, report.inversions[i], h[i], min(P[i]), min(T[i]), max(i-1, 0),
         field(P[i]), field(T[i])) for i in range(report.cutoff)]

    def first_negative(rows):
        for i, row in enumerate(rows):
            for j, value in enumerate(row, max(0, i-3)):
                if value < 0:
                    return f"({i},{j}) = {value}"
        return ""

    def swap(x):
        return x[1], x[0], x[2]

    alpha, beta = rationals("3/4 -1/2 5/4"), rationals("5/4 3/2 0")
    def code(original, ordered):
        return "".join(str(original.index(x)+1) for x in ordered)

    def summary(columns, rows, report, h, T, P):
        minima = tuple(map(min, P))
        return [field(columns), field(rows), field(report.inversions), field(h[:3]),
                str(min(minima)), str(min(map(min, T))), first_negative(P),
                first_negative(T), field(minima)]

    totals, checks, orders = Counter(), [], []
    for columns in permutations(alpha):
        for rows in permutations(beta):
            report, h, T, P = matrices(columns, rows)
            assert report.cutoff == 4 + columns.index(Q(-1, 2))
            assert len(P) == 8 and all(v for row in T for v in row)
            totals[report.p_strict, report.t_strict] += 1
            checks.append(summary(columns, rows, report, h, T, P))
            N = report.cutoff
            assert min(map(min, P[N:])) > 0
            assert report.t_strict == (min(map(min, T[:N])) > 0)
            orders.append([code(alpha, columns), code(beta, rows), N] +
                          summary(columns, rows, report, h, T[:N], P[:N]))
            if (columns, rows) == (alpha, beta):
                assert N == 5 and report.inversions == (0, 0, 2)
                assert tuple(map(min, P[:N])) == rationals(
                    "3/88 650/20349 28/32175 496/42075 7/1980")
            elif (columns, rows) == (swap(alpha), beta):
                assert N == 4 and T[2][0] == Q(-5, 66)
            elif (columns, rows) == (alpha, swap(beta)):
                assert N == 5 and h[1] == Q(-1, 12) and T[0][1] == Q(-28, 17)
    with (research/"moments/permutaciones_33.csv").open(newline="", encoding="utf-8") as f:
        assert list(csv.reader(f))[1:] == checks
    assert totals == {(True, True): 4, (True, False): 12, (False, False): 20}
    yield "example_3_8", ["alpha_order", "beta_order", "cutoff", "alpha", "beta",
                          "inversions", "h_0_to_2", "min_P", "min_T", "first_negative_P",
                          "first_negative_T", "min_P_by_row_before_cutoff"], orders

    results = []
    for t in rationals("19/10 25/13 39/20"):
        report, h, T, P = matrices((Q(3, 2), Q(0), t), rationals("1/2 2/3 0"))
        assert report.inversions == (0, 0, 2) and report.cutoff == 5
        assert len(P) == 6 and min(h) > 0
        assert P[3][0] == Q(9, 350)*(Q(5, 2)-t)
        assert P[3][1] == (25-13*t)/280
        assert Q(5, 4)*(t-1) == Q(700, 9)*P[3][0]-70*P[3][1]
        minima = [min(v for j, v in enumerate(row, max(i-3, 0)) if (i, j) != (3, 1))
                  for i, row in enumerate(P)]
        assert min(minima) > 0
        results.append((t, P[3][1], *minima))
    assert results == list(map(rationals, (
        "19/10 3/2800 5/176 399/16988 25/22113 27/1750 81/12320 24/4543",
        "25/13 0 13/460 5187/221960 65/57834 27/1820 27/4004 51/9680",
        "39/20 -1/800 5/178 399/17174 50/44793 99/7000 171/24640 1264/240669")))
    yield "example_3_9", ["t", "P_3_1"]+[f"m_{n}" for n in range(6)], results


def factors():
    import check_exact_region as jac

    def prescribed(s, n):
        def D(shift, size):
            return jac.det([r[:size] for r in moments[shift:shift+size]])
        return D(s-1, n)*D(s, n+1)/(D(s-1, n+1)*D(s, n))

    alpha, a, b = map(rationals, ("0 1/2", "0 3/2 7/4", "1 5/2 11/4"))
    moments = jac.moment(alpha, a, b, 5)
    _, zeta, _, upper = jac.constants(alpha, a, b)
    # First lower entry from the first two column nodes, and the Newton bounds.
    low = (b[1]-b[0])*(alpha[1]-alpha[0])/((zeta(0)+b[1])*(zeta(1)+b[1]))
    x, y, z = upper(1, 1), upper(1, 2), upper(2, 1)
    assert (low, x, y, z) == rationals("3/56 35/6 2805/98 49/34")
    reversed_gap = alpha[0]-alpha[1]
    assert reversed_gap < 0
    out = [("4.21", "kappa_minus_1_reversed", 0),
           ("4.22", "U_1[2,2]", prescribed(1, 2)),
           ("4.22", "U_2[2,2]", prescribed(2, 2)),
           ("4.23", "kappa_minus_1", low),
           ("4.23", "kappa_plus_1", x),
           ("4.23", "kappa_plus_2", y*z/(x+z))]
    assert tuple(v for _, _, v in out) == rationals("0 -102/49 -1985/836 3/56 35/6 8415/1484")

    alpha, a, b = map(rationals, ("0", "0 1/10 6/5 7/5 8/5", "1 11/10 11/5 12/5 13/5"))
    moments = jac.moment(alpha, a, b, 6)
    C = [[(b[k]-a[k])*prod(b[n]-b[j] for j in range(k))
          /prod(b[n]-a[j] for j in range(k+1)) if k <= n else Q(0)
          for k in range(5)] for n in range(5)]
    corners = [jac.det([r[:5-s] for r in C[s:]]) for s in range(1, 5)]
    flag = jac.det([r[:3] for r in C[1:4]])
    weights = [prod((1+a[i])/(1+b[i+1]) for i in range(j)) for j in range(3)]
    scaled = flag*prod(weights)/prod((1+b[0])/(1+b[j]) for j in range(1, 4))
    entry = prescribed(2, 3)
    assert tuple(corners+[flag, scaled, entry]) == rationals(
        "1/148764 1/966966 3/598 5/13 -65/42504 -221/649152 -104719/19859375")
    out.extend(("4.26", f"E_{i}", v) for i, v in enumerate(corners, 1))
    out.extend([("4.26", "C_minor_rows_123_cols_012", flag),
                ("4.26", "K_minor_rows_012_cols_123", scaled), ("4.26", "U_2[3,3]", entry)])
    yield "factors", ["item", "quantity", "value"], out


def late_entry(research):
    from check_regions import monomials
    import local_rows

    totals, constants, residues = Counter(), Counter(), Counter()
    seen = set()
    with (research/"jacobi/regions.csv").open(newline="", encoding="utf-8") as f:
        source = csv.reader(f)
        assert next(source) == "region sigma r column_offset u t coefficient".split()
        for row in monomials():
            assert next(source) == list(map(str, row))
            code, sigma, r, offset, u, t, value = row
            seen.add((code, sigma, r, offset))
            assert value > 0
            totals[code] += 1
            residues[code, sigma, r] += 1
            if (u, t) == (0, 0):
                constants[code] += 1
        assert next(source, None) is None
    for sigma in (0, -3):
        assert [residues["A", sigma, r] for r in range(3, 9)] == [678, 676, 675, 678, 676, 675]
    counts = Counter(key[0] for key in seen)
    output = [(g, counts[g], totals[g], 0, constants[g]) for g in "IAB"]
    assert output == [("I", 24, 180, 0, 24), ("A", 60, 8116, 0, 60), ("B", 15, 240, 0, 15)]
    yield "proposition_6_2", ["region", "polynomials", "positive_terms", "negative_terms",
                              "positive_constants"], output

    with (research/"jacobi/bench.txt").open(newline="", encoding="utf-8") as f:
        records = list(csv.DictReader(f.readlines()[2:]))
    assert len(records) == 10
    timing = []
    for k in (2, 3, 6, 18, 60):
        H, row = 10**k, [f"10^{k}"]
        for x in (Q(0), Q(-1, 2)):
            result, = [v for v in records if int(v["H"]) == H and Q(v["alpha_3"]) == x]
            N, samples, first = local_rows.decide(*local_rows._family(H, x))
            assert N == int(result['cutoff']) and samples == int(result['samples']) == 99
            assert first == ({-1: (3*H+5, 3*H+2)} if x else {})
            assert (result["negative_row"], result["negative_column"]) == tuple(
                map(str, first.get(-1, ("NA", "NA"))))
            row.extend([result["scan_ms"], result["interval_ms"]])
        timing.append(row)
    assert timing == [r.split() for r in (
        "10^2 35.484 9.200 36.327 9.154", "10^3 4808.655 9.766 4893.560 9.891",
        "10^6 NA 12.107 NA 12.457", "10^18 NA 23.878 NA 24.568",
        "10^60 NA 150.949 NA 154.885")]
    yield "bidiagonal_check", ["H", "scan_x0_ms", "intervals_x0_ms",
                      "scan_x_minus_half_ms", "intervals_x_minus_half_ms"], timing


def direct_comparison(research):
    """Rebuild the five rows of Table 1 from the individual elapsed times."""
    with (research/"comparison/benchmark.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    records = {(int(v["q"]), int(v["H"]), Q(v["alpha_3"])): v for v in rows}
    assert len(records) == len(rows) == 46
    expected = [r.split() for r in (
        "2 20 0 63 63 4.10 5.97", "2 100 0 303 99 21.13 9.35",
        "2 1000 0 3003 99 213.94 9.87", "2 1000 -1/2 3006 99 217.19 10.02",
        "3 1000 0 3003 69 312.29 10.03")]
    output = []
    for q, H, x, *_ in expected:
        v = records[int(q), int(H), Q(x)]
        direct, intervals = json.loads(v["timings_ms"])
        assert len(direct) == len(intervals) == (7 if int(H) <= 100 else 5)
        output.append([q, H, x, v["direct_rows"], v["interval_rows"],
                       f"{median(direct):.2f}", f"{median(intervals):.2f}"])
    assert output == expected
    yield "table_1", ["q", "H", "x", "direct_rows", "interval_rows",
                      "direct_ms", "interval_ms"], output


def main():
    if not __debug__ or sys.version_info < (3, 9):
        raise SystemExit("Use Python 3.9 or later with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--research-dir", type=Path, default=HERE.parent/"research",
                        help="location of the research directory")
    parser.add_argument("--write", action="store_true", help="regenerate the small CSV tables")
    args = parser.parse_args()
    research = args.research_dir.resolve()
    sys.path[:0] = [str(research/d) for d in ("jacobi", "moments", "pineiro")]
    for group in (jacobi_example(), pineiro_examples(research), factors(),
                  late_entry(research), direct_comparison(research)):
        for name, headings, data in group:
            table = HERE/(name+".csv")
            expected = [headings] + [list(map(str, row)) for row in data]
            if args.write:
                with table.open("w", newline="", encoding="utf-8") as f:
                    csv.writer(f, lineterminator="\n").writerows(expected)
            with table.open(newline="", encoding="utf-8") as f:
                assert list(csv.reader(f)) == expected, table.name
            print(f"{table.name}: {len(data)} rows verified.")
    print("All tables agree with the exact calculations and archived timings.")


if __name__ == "__main__":
    main()
