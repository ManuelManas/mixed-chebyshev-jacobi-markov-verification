"""Comprobación exacta de órdenes de fila en el sistema mixto de Piñeiro.

Ejecutar con Python 3.9 o posterior y aserciones habilitadas.
Solo se usa la biblioteca estándar. No se leen ni se escriben archivos.

Las formas mónicas se construyen por eliminación sobre la matriz de
Cauchy. La recurrencia T se obtiene al expandir x B_n en esas formas.
Por separado se calcula la fila normalizada mediante divisiones lineales.
Se comparan las filas, los signos y la decisión finita para doscientas
diez listas de parámetros. Los ensayos finitos complementan la prueba
de positividad desde el umbral, que no se deduce del muestreo.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import floor, prod


def nodos(alpha, beta):
    p, q = len(alpha), len(beta)
    assert min(alpha) + min(beta) > -1
    for datos in (alpha, beta):
        assert len({x % 1 for x in datos}) == len(datos)

    def zeta(i):
        return 1 + alpha[i % p] + i // p

    def xi(i):
        return beta[i % q] + i // q

    return zeta, xi


def formas_lu(zeta, xi, tam):
    """Eliminación sin permutar filas, con la identidad como bloque adjunto."""
    m = [[Q(1) / (xi(i) + zeta(j)) for j in range(tam)] for i in range(tam)]
    formas = [[Q(int(i == j)) for j in range(i + 1)] for i in range(tam)]
    for j in range(tam):
        assert m[j][j] != 0
        for i in range(j + 1, tam):
            factor = m[i][j] / m[j][j]
            for k in range(j, tam):
                m[i][k] -= factor * m[j][k]
            for k in range(j + 1):
                formas[i][k] -= factor * formas[j][k]
            assert m[i][j] == 0
    return formas


def fila_monica(formas, n, p, q):
    """Multiplicar por x adelanta q posiciones en la base de monomios."""
    resto = [Q(0)] * q + formas[n]
    t = [Q(0)] * len(resto)
    for j in range(n + q, -1, -1):
        assert formas[j][j] == 1
        t[j] = resto[j]
        for k in range(j + 1):
            resto[k] -= t[j] * formas[j][k]
    assert not any(resto)
    inicio = max(0, n - p)
    assert not any(t[:inicio]) and t[n + q] == 1 and t[inicio] != 0
    return t[inicio:]


def fila_local(alpha, beta, n, umbral):
    """Divisiones de la identidad polinómica. Se conserva el orden dado."""
    zeta, xi = nodos(alpha, beta)
    p, q = len(alpha), len(beta)
    inicio = max(0, n - p)
    valores = [Q(1)]
    raices = alpha[:min(n, p)] + tuple(-x for x in reversed(beta))
    for paso, raiz in enumerate(raices):
        d = len(raices) - paso
        nuevos = [Q(0)] * (len(valores) + 1)
        for i, valor in enumerate(valores):
            j = inicio + i
            den = zeta(j) + xi(j + d)
            assert den > 0
            f = (zeta(j) - raiz) / den
            if n >= umbral:
                assert 0 < f < 1
            nuevos[i] += f * valor
            nuevos[i + 1] += (1 - f) * valor
        valores = nuevos
    assert sum(valores) == 1
    return valores


def comprobar(alpha, beta):
    p, q = len(alpha), len(beta)
    zeta, xi = nodos(alpha, beta)
    a = floor(max(alpha) - min(alpha))
    b = floor(max(beta) - min(beta))
    # La cota por amplitudes permite comprobar filas adicionales.
    umbral = p + max(p * a, q * (b + 1) - 1)
    # Se incluyen dos ciclos completos y una fila más a partir del umbral.
    num_filas = umbral + 2 * q + 1
    formas = formas_lu(zeta, xi, num_filas + q)
    h = [sum(fila) for fila in formas]
    inv = [sum(x > beta[j] for x in beta[:j]) for j in range(q)]
    pares = all(m % 2 == 0 for m in inv)
    for n, valor in enumerate(h):
        v, j = divmod(n, q)
        esperado = prod((xi(n) - xi(k)) / (xi(n) + zeta(k)) for k in range(n))
        assert valor == esperado and valor != 0, (alpha, beta, n, valor, esperado)
        negativos = inv[j] + sum(min(v, max(0, floor(x - beta[j]))) for x in beta)
        assert (valor > 0) == (negativos % 2 == 0)

    filas_t, filas_p = [], []
    for n in range(num_filas):
        inicio = max(0, n - p)
        t = fila_monica(formas, n, p, q)
        normalizada = [x * h[inicio + k] / h[n] for k, x in enumerate(t)]
        local = fila_local(alpha, beta, n, umbral)
        assert local == normalizada, (alpha, beta, n, local, normalizada)
        if n >= umbral:
            assert min(local) > 0
        filas_t.append(t)
        filas_p.append(local)

    minimo_t = min(map(min, filas_t))
    minimo_p = min(map(min, filas_p[:umbral]))
    assert (minimo_t > 0) == (pares and minimo_p > 0), (alpha, beta)
    assert (minimo_t >= 0) == (pares and minimo_p >= 0), (alpha, beta)
    if minimo_t >= 0:
        assert min(h) > 0
    return umbral, h, filas_t, filas_p, (pares, minimo_p >= 0, minimo_t >= 0)


def main():
    if not __debug__:
        raise SystemExit("Ejecutar con las aserciones habilitadas.")
    columnas = (
        (Q(0),),
        (Q(2, 3), Q(0)),
        (Q(3, 4), Q(-1, 2), Q(5, 4)),
    )
    listas = (
        (Q(0), Q(1, 2)),
        (Q(0), Q(1, 3), Q(2, 3)),
        (Q(-1, 4), Q(0), Q(1, 4), Q(1, 2)),
        (Q(0), Q(5, 4)),
        (Q(0), Q(5, 4), Q(3, 2)),
        (Q(0), Q(1, 4), Q(11, 4)),
        (Q(0), Q(1, 4), Q(7, 4), Q(3, 2)),
    )
    recuento = Counter()
    total_filas = 0
    for lista in listas:
        for beta in permutations(lista):
            for alpha in columnas:
                umbral, h, t, p, decision = comprobar(alpha, beta)
                total_filas += len(t)
                recuento[decision] += 1
                if alpha != (Q(0),):
                    continue
                if beta == (Q(1, 2), Q(0)):
                    assert umbral == 2 and h[:2] == [1, Q(-1, 2)]
                    assert p[0] == [Q(3, 5), Q(8, 35), Q(6, 35)]
                    assert p[1] == [Q(3, 10), Q(37, 105), Q(183, 560), Q(1, 48)]
                    assert t[0][1] == Q(-16, 35)
                    print("beta=(1/2,0), P positiva en la banda y T[0,1] =", t[0][1])
                if beta == (Q(5, 4), Q(3, 2), Q(0)):
                    assert umbral == 6 and h[:3] == [1, Q(1, 10), Q(15, 16)]
                    minimos = list(map(min, p[:umbral]))
                    assert minimos == [Q(36, 1547), Q(125, 9009), Q(1, 2880),
                                       Q(9464, 885225), Q(14, 1615), Q(1, 3360)]
                    assert all(min(fila) == fila[-1] for fila in p[:umbral])
                    assert min(map(min, t)) > 0
                    print("beta=(5/4,3/2,0), mínimos de P en las seis filas iniciales")
                    print(", ".join(map(str, minimos)))
    assert total_filas == 3178
    assert recuento == {(False, True, False): 96, (False, False, False): 66,
                        (True, True, True): 24, (True, False, False): 24}
    print(sum(recuento.values()), "sistemas y", total_filas, "filas verificadas.")
    print("Sistemas con P no negativa y alguna entrada negativa en T:",
          recuento[False, True, False])


if __name__ == "__main__":
    main()
