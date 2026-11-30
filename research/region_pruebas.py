"""Verificación independiente a partir de la matriz de momentos. Solo biblioteca estándar."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod


def lu(m):
    n = len(m)
    l = [[Q(i == j) for j in range(n)] for i in range(n)]
    u = [row.copy() for row in m]
    for k in range(n):
        if not u[k][k]:
            raise ZeroDivisionError(k + 1)
        for i in range(k + 1, n):
            c = u[i][k] / u[k][k]
            l[i][k] = c
            if c:
                for j in range(k, n):
                    u[i][j] -= c * u[k][j]
    return l, u


def determinant(m):
    m = [row.copy() for row in m]
    value = Q(1)
    for j in range(len(m)):
        if not m[j][j]:
            i = next((i for i in range(j + 1, len(m)) if m[i][j]), None)
            if i is None:
                return Q(0)
            m[i], m[j] = m[j], m[i]
            value = -value
        pivot = m[j][j]
        value *= pivot
        for i in range(j + 1, len(m)):
            c = m[i][j] / pivot
            if c:
                for k in range(j + 1, len(m)):
                    m[i][k] -= c * m[j][k]
    return value


def minor(m, rows, cols):
    return determinant([[m[i][j] for j in cols] for i in rows])


def node(alpha, n):
    d, j = divmod(n, len(alpha))
    return 1 + d + alpha[j]


def moment_model(a, b, alpha, n):
    # Divide cada columna por R(z)/(z+b_1). Así la primera fila es uno
    # y el factor inferior usado para construir T es el del manuscrito.
    # En la extensión escalar gamma<0 se usa directamente el cociente beta,
    # lo que admite también el cero removible z+b_1=0.
    result = []
    for i in range(n):
        d, j = divmod(i, len(b))
        row = []
        for k in range(n):
            z = node(alpha, k)
            if len(a) == 1:
                row.append(prod((z + a[0] + t) / (z + b[0] + 1 + t) for t in range(d)))
            else:
                row.append((z + b[0]) / (z + d + b[j]) * prod(
                    (z + u + t) / (z + v + t) for u, v in zip(a, b) for t in range(d)))
        result.append([Q(x) for x in row])
    return result


def recurrence(a, b, alpha, n):
    l, u = lu(moment_model(a, b, alpha, n + len(b)))
    t = []
    for i in range(n):
        t.append([l[i + len(b)][j] - sum(l[i][k] * t[k][j] for k in range(i))
                  for j in range(n)])
    return t, u


def admissible(rows, cols, p, q):
    return all(-q <= i - j <= p for i, j in zip(rows, cols))


def test_minors(t, p, q, n):
    count = 0
    for size in range(1, n + 1):
        sets = list(combinations(range(n), size))
        for rows in sets:
            for cols in sets:
                d = minor(t, rows, cols)
                allowed = admissible(rows, cols, p, q)
                if allowed and d <= 0:
                    return count, (rows, cols, d)
                if not allowed:
                    assert d == 0
                count += 1
    return count, None


def signed_lower_inverse(g):
    q = []
    for i, row in enumerate(g):
        q.append([Q(i == j) - sum((-1)**(i - k) * row[k] * q[k][j]
                  for k in range(j, i)) for j in range(len(g))])
    return q


def finite_ratio(q, k, n):
    rows = range(n, n + k)
    e = list(range(k))
    return minor(q, rows, e) / minor(q, rows, e[:-1] + [k])


def rho(a, b, alpha, k, n):
    # La normalización de las columnas da Phi_0=1 y la misma razón final.
    x, y = node(alpha, k - 1), node(alpha, k)
    z = [node(alpha, j) for j in range(n)]
    poles = [h // len(b) + b[h % len(b)] for h in range(1, n + k)]
    return (prod((t + 1 - y) / (t + 1 - x) for t in z)
            * prod((x + t) / (y + t) for t in poles)
            * prod((y - node(alpha, j)) / (x - node(alpha, j)) for j in range(k - 1)))


def numbers(s):
    return tuple(Q(x) for x in s.split())


def reduced_prediction(a, b):
    numerators = list(a)
    denominators = list(b)
    while denominators and denominators[0] in numerators:
        numerators.remove(denominators.pop(0))
    return len(numerators) <= 1 or numerators[-2] < denominators[0]


def coefficient_matrix(a, b):
    n = len(a)
    z = list(range(1, n + 1))
    g = [[Q(prod((x + a[h]) / (x + b[h+1]) for h in range(i))) for i in range(n)] for x in z]
    l, u = lu(g)
    c = []
    for den in b:
        h = []
        for i, x in enumerate(z):
            h.append((x+b[0]) / (x+den) - sum(l[i][j] * h[j] for j in range(i)))
        coeff = [Q(0)] * n
        for i in reversed(range(n)):
            coeff[i] = (h[i] - sum(u[i][j] * coeff[j] for j in range(i+1, n))) / u[i][i]
        c.append(coeff)
    return c


if __name__ == "__main__":
    a, b = numbers("0 1/4 5/8"), numbers("1/4 5/8 1")
    total = ratios = 0
    for alpha in permutations(numbers("0 1/5 5/7")):
        t, u = recurrence(a, b, alpha, 13)
        count, failure = test_minors(t, len(alpha), len(b), 5)
        assert not failure
        total += count
        q = signed_lower_inverse(lu(t)[0])
        for k in (1, 2):
            for n in (1, 3, 7, 10):
                prediction = u[k][k] / (u[k-1][k] - u[k-1][k-1] * rho(a, b, alpha, k, n))
                assert finite_ratio(q, k, n) == prediction > 0
                ratios += 1
    print("Seis permutaciones con dos cancelaciones cruzadas:", total, "menores;", ratios, "cocientes exactos.")
    for name, a, b, alpha, should_pass in (
        ("ancho alfa mayor que uno", "0 1/3", "1/4 2/3", "0 3/2", False),
        ("cierre de fila violado", "0 5/4", "1/8 3/2", "0 2/3", False),
        ("cancelación idéntica", "0 1/3", "0 1/3", "2/3 0", True),
        ("gamma negativo y polo aparente", "0", "-1/2", "-1/2 1/4", True),
        ("dos polos Newton idénticos", "-1/4 1/2", "0 1", "0", True),
    ):
        a, b, alpha = map(numbers, (a, b, alpha))
        t, _ = recurrence(a, b, alpha, 8)
        count, failure = test_minors(t, len(alpha), len(b), 6)
        if should_pass:
            assert not failure
        if not should_pass and not failure:
            print(name, "sin testigo de orden finito hasta 6")
        else:
            print(name, failure if failure else (count, "menores correctos"))
    for name, a, b, alpha in (
        ("resonancia de fila", "0 5/4", "1/4 3/2", "0 2/3"),
        ("resonancia de columna", "0 1/4", "1/4 3/4", "0 1"),
    ):
        try:
            lu(moment_model(*map(numbers, (a, b, alpha)), 8))
        except ZeroDivisionError as e:
            print(name, "primer determinante principal nulo de orden", e.args[0])
        else:
            raise AssertionError(name)
    grid = [Q(v, 8) for v in range(6)]
    cases = positive = 0
    for dimension in (2, 3, 4):
        for a in combinations(grid, dimension):
            for b in combinations(grid, dimension):
                if any(u > v for u, v in zip(a, b)):
                    continue
                c = coefficient_matrix(a, b)
                is_tn = all(minor(c, rows, cols) >= 0 for k in range(1, dimension + 1)
                            for rows in combinations(range(dimension), k)
                            for cols in combinations(range(dimension), k))
                assert is_tn == reduced_prediction(a, b)
                cases += 1
                positive += is_tn
    print("Conexiones obtenidas por interpolación:", cases, "casos;", positive, "totalmente no negativos.")
    a, b, alpha = map(numbers, ("0 3/2 7/4", "1 5/2 11/4", "0 1/2"))
    t, _ = recurrence(a, b, alpha, 22)
    lower, upper = lu(t)
    unit_upper_transpose = [[upper[r][c] / upper[r][r] for r in range(len(t))]
                            for c in range(len(t))]
    for side, factor, limit in (("inferior", lower, Q(3, 56)), ("superior", unit_upper_transpose, Q(35, 6))):
        inverse = signed_lower_inverse(factor)
        gaps = [finite_ratio(inverse, 1, n) - limit for n in (1, 4, 12, 20)]
        assert all(x > y > 0 for x, y in zip(gaps, gaps[1:]))
        print("Diferencias con el límite", side, str(limit), [float(x) for x in gaps])
