"""Contraste exacto del criterio para la recurrencia de Jacobi.
Python >= 3.9. No necesita paquetes externos. Ejecutar sin -O.

Uso básico: python3 -B audit_rows.py

Las dos evaluaciones locales son independientes de la eliminación densa.
Las matrices normalizadas pueden tener entradas negativas en datos no
admisibles como cadenas. Cada comparación se realiza en Q.
"""
import local_rows
import finite_band
import collections
import fractions
import itertools
import json
import math
import random

Q = fractions.Fraction
FLOOR = math.floor


def rational(a, b, x):
    return tuple(tuple(map(Q, y)) for y in (a, b, x))


def valid(a, b, x):
    return (len(a) == len(b) >= 2 and len(x) >= 1
            and min(a) > -1 and min(x)+min(a) > -1
            and all(u < v for seq in [a, b] for u, v in zip(seq, seq[1:]))
            and all(u <= v for u, v in zip(a, b))
            and all((u-v).denominator > 1 for u, v in itertools.combinations(x, 2))
            and all((u-v).denominator > 1 for u in a for v in b if u > v))


def cutoff(a, b, x):
    q, p = len(a), len(x)
    K, M = max(0, FLOOR(a[-1]-b[0])), FLOOR(max(x)-min(x))
    N = max(p*(M+1), p+q*K-1)
    return N


def local(a, b, x, n, reverse=False, positive=False):
    """Expansión polinómica normalizada, sin calcular h, T ni filas previas."""
    q, p = len(a), len(x)
    m = max(0, n-p)
    roots = x[:min(p, n)]+tuple(-u for u in reversed(a))
    if reverse:
        roots = roots[::-1]
    row = [Q(1)]
    for k, c in enumerate(roots):
        d = len(roots)-k
        new = [Q(0)]*(len(row)+1)
        for t, z in enumerate(row):
            j = m+t
            node = 1+x[j % p]+j//p
            pole = b[(j+d) % q]+(j+d)//q
            left = (node-c)/(node+pole)
            if positive:
                assert 0 < left < 1
            new[t] += z*left
            new[t+1] += z*(1-left)
        row = new
    return m, tuple(row)


def global_factors(a, b, x, n):
    """Producto infinito por filas, con borde en cero e índices físicos."""
    p, q = len(x), len(a)
    row = {n: Q(1)}
    for k, base in enumerate(x):
        new = collections.defaultdict(Q)
        for i, z in row.items():
            shifted = x[(i+k) % p]+(i+k)//p
            pole = b[i % q]+i//q
            fall = (shifted-base)/(1+shifted+pole)
            if i:
                new[i-1] += z*fall
            else:
                assert fall == 0
            new[i] += z*(1-fall)
        row = new
    for s in range(q, 0, -1):
        new = collections.defaultdict(Q)
        for i, z in row.items():
            node = 1+x[i % p]+i//p
            pole = b[(i+s) % q]+(i+s)//q
            stay = (node+a[s-1])/(node+pole)
            new[i] += z*stay
            new[i+1] += z*(1-stay)
        row = new
    return min(row), tuple(row[j] for j in sorted(row))


def dense(a, b, x, n):
    """Momentos evaluados tras dividir columna j por R(1+alpha_i+v).

    Se elimina por filas en la matriz aumentada [M | I]. El resultado
    de la mitad derecha es C = L^{-1}. Se recuperan h = C 1 y
    T C = C Lambda_q por sustitución desde la derecha. Ningún factor
    bidiagonal ni fórmula de signos interviene en esta construcción.
    """
    p, q, d = len(x), len(a), n+len(a)
    z = [1+x[i % p]+i//p for i in range(d)]
    moment = []
    ratios = [Q(1)]*d
    for i in range(d):
        if i and i % q == 0:
            s = i//q-1
            ratios = [r*math.prod((t+s+aa)/(t+s+bb) for aa, bb in zip(a, b))
                      for t, r in zip(z, ratios)]
        moment.append([r/(t+i//q+b[i % q]) for t, r in zip(z, ratios)])
    C = [[Q(j == i) for j in range(i+1)] for i in range(d)]
    for i in range(d):
        pivot = moment[i][i]
        assert pivot != 0
        for r in range(i+1, d):
            y = moment[r][i]/pivot
            for j in range(i, d):
                moment[r][j] -= y*moment[i][j]
            for j in range(i+1):
                C[r][j] -= y*C[i][j]
    h = [sum(row) for row in C]
    assert all(h)
    T = []
    for i in range(n):
        tmp = [Q(0)]*q+C[i]
        for j in range(i+q, -1, -1):
            for k in range(j):
                tmp[k] -= tmp[j]*C[j][k]
        m = max(0, i-p)
        assert not any(tmp[:m]) and tmp[-1] == 1
        T.append((m, tuple(tmp[m:])))
    return h, T


def cases():
    yield (0, Q(3, 2), Q(11, 6)), (0, 2, Q(5, 2)), (Q(1, 2), 0)
    yield (0, Q(31, 20), Q(8, 5)), (Q(1, 2), 2, 3), (-Q(1, 6), Q(1, 6))
    yield (0, Q(5, 2)), (Q(1, 5), 3), (0,)
    yield (0, Q(1, 3)), (1, Q(4, 3)), (-Q(1, 3), 0, Q(1, 3))
    # Polos repetidos entre ciclos y cancelaciones cruzadas.
    yield (0, Q(1, 2), Q(4, 3)), (Q(1, 2), 1, 2), (Q(1, 7), 0)
    yield (0, Q(1, 2), Q(5, 4)), (Q(1, 2), Q(3, 2), Q(5, 2)), (2, Q(1, 4))
    # Datos con a1 negativo y alpha negativa cerca del borde integrable.
    for sign in (-1, 1):
        e = Q(sign, 2**59)
        yield (0, Q(3, 2), Q(11, 6)+e), (0, 2, Q(5, 2)), (Q(1, 2), 0)
        yield (0, Q(1, 2)), (0, Q(1, 2)), (1+e, 0)
        yield (-Q(2, 3), 1+e), (0, 2), (-Q(1, 3)+abs(e),)
        yield (-Q(2, 3), 1+e), (0, 2), (0, Q(1, 3), Q(3, 5))
    # La misma familia con todos los órdenes de las columnas.
    for x in itertools.permutations((Q(2, 9), Q(-1, 7), Q(3, 7), Q(8, 9))):
        yield (0, Q(1, 3), Q(7, 10)), (0, Q(1, 3), Q(7, 10)), x
    # Rejilla reproducible de casos racionales, con p,q no coprimos.
    rng = random.Random(1342905)
    for p, q in itertools.product(range(1, 7), range(2, 8)):
        for mode in range(3):
            while True:
                numerators = sorted(rng.sample(range(-3, 35), q))
                a = tuple(Q(t, 11) for t in numerators)
                if mode == 0:
                    b = tuple(v+4 for v in a)
                elif mode == 1:
                    b = a
                else:
                    b = tuple(sorted(v+Q(rng.randrange(9), 13) for v in a))
                x = tuple(Q(w, 13)+(rng.randrange(3) if mode else 0)
                          for w in rng.sample(range(-2, 11), p))
                if valid(a, b, x):
                    yield a, b, x
                    break


def rejected():
    yield (0, 1), (0, 2), (0,)
    yield (0, 1, 3), (1, 2, 3), (0, Q(1, 4))
    yield (0, Q(1, 2)), (0, 1), (1, 0)
    yield (0, Q(1, 2)), (0, 1), (0, 0)
    yield (0, 0), (0, 1), (0,)
    yield (0, Q(1, 2)), (1, 1), (0,)
    yield (0, Q(1, 2)), (0, 1), (-1,)
    yield (-1, Q(1, 2)), (0, 1), (1,)
    yield (0, Q(1, 2)), (0, Q(1, 3)), (0,)


def run(scan):
    if not __debug__:
        raise RuntimeError("Ejecutar Python sin -O")
    counts = collections.Counter()
    seen = set()
    for raw in cases():
        a, b, x = data = rational(*raw)
        assert valid(*data) and data not in seen, data
        seen.add(data)
        p, q = len(x), len(a)
        N = cutoff(*data)
        stop, count, actual = local_rows.decide(*data)
        assert stop==N and count<=p+math.lcm(p,q)*((p+q)*(p+q+1)//2+1)
        n = N+q+2
        h, T = dense(*data, n)
        for k, hk in enumerate(h):
            v, j = divmod(k, q)
            numerator = math.prod(b[j]-y for y in b[:j])
            numerator *= math.prod(t+b[j]-u for t in range(1,v+1) for u in a)
            denominator = math.prod(1+x[l%p]+l//p+v+b[j] for l in range(k))
            assert hk == Q(numerator, denominator)
            counts['componentes_h'] += 1
        eps = tuple((-1)**sum(max(0, FLOOR(aa-bb)) for aa in a) for bb in b)
        if scan:
            assert list(scan.active_rows(*data, n)) == T
        least = min(min(row) for _, row in T)
        if scan:
            assert scan.decide(*data) == (N, eps, least > 0, least >= 0)
        signed = []
        counts['sistemas'] += 1
        counts['h_con_cambio_de_signo'] += min(h) < 0
        counts['sistemas_con_ceros_activos'] += any(0 in t for _, t in T)
        for i, (m, row) in enumerate(T):
            answer = (m, tuple(t*h[j]/h[i] for j, t in enumerate(row, m)))
            signed.append(answer)
            assert sum(answer[1]) == 1
            assert local(*data, i, positive=i >= N) == answer
            assert local(*data, i, reverse=True) == answer
            assert global_factors(*data, i) == answer
            assert local_rows.row(*data,i)==answer
            counts['filas'] += 1
            counts['entradas'] += len(row)
            if i >= N:
                counts['entradas_desde_umbral'] += len(row)
                assert all(t*eps[i % q]*eps[j % q] > 0 for j, t in enumerate(row, m))
            if i >= N:
                assert min(answer[1]) > 0
                counts['entradas_P_desde_umbral'] += len(row)
        expected = {}
        for i, (start, values) in enumerate(signed):
            for j, v in enumerate(values, start):
                if v <= 0:
                    expected.setdefault(-1 if v else 0, (i,j))
        assert actual == expected, (data,actual,expected)
        assert (least >= 0) == all(min(row) >= 0 for _, row in signed[:N])
        if least >= 0:
            counts['cadenas'] += 1
            assert min(h) > 0
            if scan:
                assert list(scan.transition_rows(*data, n)) == signed
        elif scan:
            try:
                next(scan.transition_rows(*data, 1))
            except ValueError:
                pass
            else:
                raise AssertionError(data)
    for raw in rejected():
        data = rational(*raw)
        assert not valid(*data)
        if scan:
            try:
                scan.decide(*data)
            except ValueError:
                counts['rechazos_correctos_scan'] += 1
            else:
                raise AssertionError(data)
    # Consulta de una sola fila remota. No se computa el prefijo.
    data = rational((0, Q(3, 2), Q(11, 6)), (0, 2, Q(5, 2)), (Q(1, 2), 0))
    assert local(*data, 0) == (0, (Q(3, 7), Q(23, 42), 0, Q(1, 42)))
    for i in (10**6, 10**12, 10**30):
        m, row = local(*data, i)
        assert sum(row) == 1 and min(row) > 0
        assert global_factors(*data, i) == (m, row)
        assert local_rows.row(*data,i)==(m,row)
        counts["filas_remotas_sin_eliminacion"] += 1
    print(json.dumps(dict(counts), sort_keys=True, indent=2))


if __name__=="__main__":
    run(finite_band)
