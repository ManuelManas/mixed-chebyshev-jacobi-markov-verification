"""Verificaciones exactas de los retornos de las cadenas de Jacobi. Sólo biblioteca estándar."""
from fractions import Fraction as Q
from math import comb, factorial


def retornos_beta(eta, delta, nmax):
    """Momentos u_n de Beta(eta+1,delta+1), e inversión de renovación."""
    u = [Q(1)]
    f = [Q(0)]
    for n in range(1, nmax + 1):
        u.append(u[-1] * (eta + n) / (eta + delta + n + 1))
        f.append(u[n] - sum(f[k] * u[n - k] for k in range(1, n)))
    return u, f


def primer_retorno_uniforme(n):
    # 1/G(z) = integral de (1-z)^t en 0<t<1. Integramos el
    # polinomio t(t-1)...(t-n+1) por coeficientes.
    coef = [1]
    for k in range(n):
        nuevo = [0] * (len(coef) + 1)
        for i, a in enumerate(coef):
            nuevo[i] -= k * a
            nuevo[i + 1] += a
        coef = nuevo
    integral = sum(Q(a, i + 1) for i, a in enumerate(coef))
    return (-1)**(n + 1) * integral / factorial(n)


def verificar_renovacion(nmax=40):
    for nombre, parametro in [('arcseno', Q(-1, 2)), ('uniforme', Q(0)),
                              ('semicircunferencia', Q(1, 2))]:
        u, f = retornos_beta(parametro, parametro, nmax)
        for n in range(1, nmax + 1):
            central = Q(comb(2 * n, n), 4**n)
            if nombre == 'arcseno':
                assert u[n] == central
                exacto = central / (2 * n - 1)
            elif nombre == 'uniforme':
                assert u[n] == Q(1, n + 1)
                exacto = primer_retorno_uniforme(n)
            else:
                assert u[n] == Q(comb(2*n + 2, n + 1), (n + 2) * 4**n)
                exacto = Q(1, 2) if n == 1 else central / (2 * (2 * n - 1))
            assert f[n] == exacto
        print(f'{nombre}: verificados exactamente u_n y f_n para 1 <= n <= {nmax}')


if __name__ == '__main__':
    verificar_renovacion()
