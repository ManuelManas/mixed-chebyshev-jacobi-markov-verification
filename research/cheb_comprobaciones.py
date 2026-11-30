"""Pruebas autónomas de los paseos de Chebyshev. Solo biblioteca estándar."""

from fractions import Fraction as Q
from math import pi, prod, sqrt


def jumps(beta, q, r):
    weights = [Q(1)]
    for b in beta:
        br = b * r
        new = [Q(0)] * (len(weights) + 1)
        for k, v in enumerate(weights):
            new[k] += v / (1 + br)
            new[k + 1] += v * br / (1 + br)
        weights = new
    return [(q - k, v) for k, v in enumerate(weights)]


def returns(step, nmax, start=0):
    one = type(step[0][1])(1)
    zero = type(one)(0)
    total = [zero] * start + [one]
    fresh = total.copy()
    us, fs = [one], [zero]
    up = max(j for j, prob in step)
    for _ in range(nmax):
        target = [zero] * (len(total) + up)
        avoiding = target.copy()
        for dx, w in step:
            for i in range(max(0, -dx), len(total)):
                target[i + dx] += w * total[i]
                avoiding[i + dx] += w * fresh[i]
        us.append(target[start])
        fs.append(avoiding[start])
        avoiding[start] = zero
        total, fresh = target, avoiding
    return us, fs


def symbol(beta, q, r):
    return prod(1 + b * r for b in beta) / r**q


def check_case(name, beta, q, center, other_small_product):
    centered = jumps(beta, q, center)
    assert sum(w for j, w in centered) == 1
    assert sum(j * w for j, w in centered) == 0
    variance = sum(j * j * w for j, w in centered)
    critical = symbol(beta, q, center)
    green = float(critical * center) * other_small_product
    predicted = green / sqrt(2 * pi * variance)
    p = len(beta) - q
    for i in range(p + 2):
        kept = sum(w for j, w in centered if i + j >= 0)
        assert (kept < 1) == (i < p)
    other = 3 * center / 2
    ratio = symbol(beta, q, other) / critical
    for start in [0, 1, 4]:
        u, f = returns(centered, 16, start)
        u_other, f_other = returns(jumps(beta, q, other), 16, start)
        for n in range(1, 17):
            assert u[n] == sum(f[k] * u[n-k] for k in range(1, n+1))
            assert u_other[n] == u[n] / ratio**n
            assert f_other[n] == f[n] / ratio**n
    if name == "11-igual":
        u, _ = returns(centered, 32)
        exact = Q(1)
        for n, actual in enumerate(u):
            assert actual == exact
            exact *= (n + Q(3, 2)) / (n + 3)
        for i in range(9):
            assert sum(w * (i + j + 1) for j, w in centered if i + j >= 0) == i + 1
    n = 600
    u, f = returns([(j, float(w)) for j, w in centered], n)
    u_ratio = u[n] * n**1.5 / predicted
    f_ratio = f[n] * n**1.5 / (predicted / green**2)
    assert abs(u_ratio - 1) < 0.02 and abs(f_ratio - 1) < 0.02
    print(f"{name:14} G*={green:.7f}  C={predicted:.7f}"
          f"  cociente_u={u_ratio:.7f}  cociente_f={f_ratio:.7f}")


if __name__ == "__main__":
    # El último argumento es el producto de los módulos de las raíces
    # estrictamente interiores al doble punto crítico del polinomio.
    check_case("11-igual", [Q(1), Q(1)], 1, Q(1), 1.0)
    check_case("11-distinta", [Q(4), Q(1)], 1, Q(1, 2), 1.0)
    check_case("12-binomial", [Q(1)] * 3, 2, Q(2), 0.25)
    check_case("21-binomial", [Q(1)] * 3, 1, Q(1, 2), 1.0)
    check_case("22-binomial", [Q(1)] * 4, 2, Q(1), 3 - sqrt(8))
    distinct = [Q(2), Q(1, 2), Q(3), Q(1, 3)]
    a = 2 + sum(distinct)
    # Para estos cuatro parámetros el cociente por (z-1)^2 es z²+a z+1.
    check_case("22-distinta", distinct, 2, Q(1), 2 / (a + sqrt(a*a - 4)))
