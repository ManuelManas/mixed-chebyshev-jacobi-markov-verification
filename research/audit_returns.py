"""Comprobación independiente de visitas y primeros retornos.

Python >= 3.9, biblioteca estándar, sin archivos de entrada.
Los cálculos son exactos. La comparación finita no prueba los equivalentes.
"""
from fractions import Fraction as R
from math import comb


def convolucion(visitas, primeros):
    """Es igual a la masa de una visita, descompuesta por primer retorno."""
    for n in range(1, len(visitas)):
        assert visitas[n] == sum(primeros[k] * visitas[n - k] for k in range(1, n + 1))


def filas_binomiales(r, N):
    """Propaga pesos enteros hasta tiempo N. No se aplica una barrera alta."""
    d = r + 1
    saltos = [(k - 1, comb(d, k)) for k in range(d + 1)]
    todas = [1]
    vivas = [1]
    visitas = [1]
    primeros = [0]
    for n in range(1, N + 1):
        tot = [0] * (1 + n * r)
        sin = [0] * (1 + n * r)
        for i in range(len(todas)):
            for dx, peso in saltos:
                j = i + dx
                if j >= 0:
                    tot[j] += todas[i] * peso
                    sin[j] += vivas[i] * peso
        todas, vivas = tot, sin
        visitas.append(todas[0])
        primeros.append(vivas[0])
        vivas[0] = 0
    return visitas, primeros


def comun(r, N):
    """La inclinación y la transformación armónica se cancelan en lazos."""
    d = r + 1
    lam = R(d**d, r**r)
    todas, primeras = filas_binomiales(r, N)
    convolucion(todas, primeras)
    jacobi = R(1)
    for n in range(1, N + 1):
        # Cociente de los momentos en el extremo de Jacobi.
        for j in range(1, d):
            jacobi *= (n + R(j, d)) / (n + R(j, r) + (j == 1))
        assert todas[n] == jacobi * lam**n
        assert todas[n] == R(comb(d * (n + 1), n + 1), r * (n + 1) + 1)
        # Inversión de Lagrange en F=1−(1+W)^(-d).
        assert primeras[n] == (d if n == 1 else R(d, n) * comb(d * (n - 1) - 1, n - 1))
    return todas, primeras


def escalar(expo, N):
    """Para pesos beta simétricos x^expo (1−x)^expo."""
    visitas, primeros = [R(1)], [R(0)]
    for n in range(1, N + 1):
        visitas.append(visitas[-1] * (n + expo) / (n + 1 + 2 * expo))
        primeros.append(visitas[n] - sum(primeros[k] * visitas[n - k] for k in range(1, n)))
        assert primeros[n] > 0
    return visitas, primeros


def fronteras(N):
    # δ=−1/2, densidad del arcoseno. Se anula s_0+b_1 y hay que
    # combinar el factor lineal con gamma antes de evaluar el momento.
    u, f = escalar(R(-1, 2), N)
    for n in range(1, N + 1):
        assert u[n] == R(comb(2 * n, n), 4**n)
        assert f[n] == u[n] / (2 * n - 1)
    # δ=0, densidad uniforme. F=1−integral_0^1 (1−z)^x dx.
    u, f = escalar(R(0), N)
    coef = [R(1)]
    for n in range(1, N + 1):
        assert u[n] == R(1, n + 1)
        # Actualiza el polinomio binomial(x,n) y lo integra en [0,1].
        coef = [(a - (n - 1) * b) / n for a, b in zip([R(0)] + coef, coef + [R(0)])]
        assert f[n] == (-1)**(n + 1) * sum(c / (j + 1) for j, c in enumerate(coef))
    # δ=1/2, densidad semicircular desplazada.
    u, f = escalar(R(1, 2), N)
    for n in range(1, N + 1):
        assert u[n] == R(comb(2 * n + 2, n + 1), (n + 2) * 4**n)
        assert f[n] == (R(1, 2) if n == 1 else R(comb(2 * n - 2, n - 1), n * 4**n))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Ejecutar sin -O")
    for r in range(1, 13):
        comun(r, 48)
    fronteras(96)
    print("r=1,...,12 y n=1,...,48. Trayectorias, renovación, momentos de Jacobi, "
          "Fuss–Catalan y primeros retornos por Lagrange concuerdan.")
    print("δ=−1/2, 0, 1/2 y n=1,...,96. Las tres fórmulas exactas de visitas "
          "y primeros retornos concuerdan con la renovación.")
