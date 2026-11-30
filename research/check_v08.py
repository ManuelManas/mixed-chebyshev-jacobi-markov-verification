"""Reconstruct the stochastic table from rational moments, using exact LU.

The table is read from the delivered TEX, not duplicated as expected values.
Only the Python standard library is required. Finite truncations are used
only at rows whose calculation cannot reach their last two boundary rows.
"""
from pathlib import Path
from fractions import Fraction as F
import json
import re
from jacobi_exact import lu

W = Path(__file__).resolve().parent
N = 12
alpha = [-F(1, 3), F(0), F(1, 3)]

def moment(i, j):
    u, ell = divmod(i, 2)
    v, k = divmod(j, 3)
    z = u + v + alpha[k] + 1
    if ell == 0:
        return 1 / (z * (z + 1) * (z + F(1, 3)))
    return 1 / (z * (z + F(1, 3)) * (z + F(4, 3)))

def identity():
    return [[F(i == j) for j in range(N)] for i in range(N)]

def lower_solve(L, B):
    X = [[F(0) for _ in row] for row in B]
    for i in range(N):
        for j in range(len(B[0])):
            X[i][j] = (B[i][j] - sum(L[i][k] * X[k][j] for k in range(i))) / L[i][i]
    return X

def mv(A, v):
    return [sum(x * y for x, y in zip(row, v)) for row in A]

def mm(A, B):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*B)] for row in A]

column_lu = [lu([[moment(i, j + shift) for j in range(N)] for i in range(N)])
             for shift in range(4)]
row_lu = [lu([[moment(i + shift, j) for j in range(N)] for i in range(N)])
          for shift in range(3)]
factors = {}
for k in range(1, 4):
    A = lower_solve(column_lu[k - 1][0], column_lu[k][0])
    assert all(x == F(i == j) for i, row in enumerate(A)
               for j, x in enumerate(row) if i != j + 1)
    assert all(A[i][i - 1] > 0 for i in range(1, N))
    factors['L' + str(k)] = A
for s in range(1, 3):
    A = [[F(0) for _ in range(N)] for _ in range(N)]
    for i in range(N):
        A[i][i] = row_lu[s][1][i][i] / row_lu[s - 1][1][i][i]
        assert A[i][i] > 0
        if i + 1 < N:
            A[i][i + 1] = F(1)
    factors['U' + str(s)] = A

L = column_lu[0][0]
h = [r[0] for r in lower_solve(L, [[F(1)] for _ in range(N)])]
assert all(x > 0 for x in h)
stochastic = {}
v = h
for key in ['U1', 'U2', 'L3', 'L2', 'L1']:
    A = factors[key]
    next_v = mv(A, v)
    stochastic[key] = [[x * v[j] / next_v[i] for j, x in enumerate(row)]
                       for i, row in enumerate(A)]
    assert all(sum(row) == 1 for row in stochastic[key])
    v = next_v
assert v[:N - 2] == h[:N - 2]

# Independent recurrence: solve L T = Lambda^2 L away from the bottom edge.
T = []
for i in range(N - 2):
    T.append([L[i + 2][j] - sum(L[i][k] * T[k][j] for k in range(i))
              for j in range(N)])
P = [[x * h[j] / h[i] for j, x in enumerate(row)] for i, row in enumerate(T)]
product = identity()
for key in ['L1', 'L2', 'L3', 'U2', 'U1']:
    product = mm(product, stochastic[key])
assert product[:N - 2] == P
assert P[2][0] == F(1, 132)

tex = (W / 'manuscript_under_test.tex').read_text()
table = tex.split('% BEGIN v08 stochastic move probabilities', 1)[1].split(
    '% END v08 stochastic move probabilities', 1)[0]

def parse_fraction(s):
    s = s.strip()
    match = re.fullmatch(r'\\frac\{(-?\d+)\}\{(\d+)\}', s)
    return F(*map(int, match.groups())) if match else F(s)

values = {}
for line in table.splitlines():
    if not line.startswith(r'\widehat'):
        continue
    cells = line.split('&')
    key = re.fullmatch(r'\\widehat ([LU])_([123])', cells[0]).groups()
    key = ''.join(key)
    cells[-1] = re.sub(r'\\\\(?:\[1mm\])?$', '', cells[-1])
    actual = [parse_fraction(s) for s in cells[2:]]
    delta = -1 if key.startswith('L') else 1
    expected = [stochastic[key][n][n + delta] if n + delta >= 0 else F(0)
                for n in range(3)]
    assert actual == expected, (key, actual, expected)
    assert [1 - x for x in actual] == [stochastic[key][n][n] for n in range(3)]
    values[key] = {'move': list(map(str, actual)),
                   'stay': list(map(str, [1 - x for x in actual]))}
assert set(values) == {'L1', 'L2', 'L3', 'U2', 'U1'}

# Three compatible paths from 2 to 0: down twice among the first three
# factors, then stay under both upper factors.
A, B, C, D, E = [stochastic[k] for k in ['L1', 'L2', 'L3', 'U2', 'U1']]
terms = [A[2][2] * B[2][1] * C[1][0],
         A[2][1] * B[1][1] * C[1][0],
         A[2][1] * B[1][0] * C[0][0]]
path_sum = sum(terms) * D[0][0] * E[0][0]
assert path_sum == P[2][0]
report = {'date': '2026-10-07', 'version': 'v08', 'all_passed': True,
          'moment_arithmetic': 'exact rational', 'matrix_size': N,
          'table_entries_read_from_tex': 15, 'complements_checked': 15,
          'factorization_rows_compared': N - 2,
          'stochastic_factors': values, 'three_lower_path_terms': list(map(str, terms)),
          'last_two_stays': [str(D[0][0]), str(E[0][0])],
          'P_2_0_from_recurrence': str(P[2][0]), 'P_2_0_from_paths': str(path_sum)}
(W / 'v08_checks.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps(report, indent=2))
