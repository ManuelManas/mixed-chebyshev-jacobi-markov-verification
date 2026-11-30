"""Controles de frontera desde los momentos de Cauchy, con aritmética exacta."""

from fractions import Fraction


def entrada(alpha, beta, fila, columna):
    """Calcula T[fila,columna] a partir de L T = Lambda_q L."""
    p, q = len(alpha), len(beta)
    orden = fila + q + 1
    momentos = [
        [
            1 / (1 + i // q + beta[i % q] + j // p + alpha[j % p])
            for j in range(orden)
        ]
        for i in range(orden)
    ]
    inferior = [
        [Fraction(i == j) for j in range(orden)]
        for i in range(orden)
    ]
    for k in range(orden):
        for i in range(k + 1, orden):
            multiplicador = momentos[i][k] / momentos[k][k]
            inferior[i][k] = multiplicador
            for j in range(k, orden):
                momentos[i][j] -= multiplicador * momentos[k][j]

    # Sólo hace falta resolver para una columna de T hasta la fila pedida.
    solucion = []
    for i in range(fila + 1):
        contribucion = sum(inferior[i][k] * solucion[k] for k in range(i))
        solucion.append(inferior[i + q][columna] - contribucion)
    return solucion[fila]


def main():
    f = Fraction
    pruebas = [
        ("Cierre de filas, T[2,0]", (f(0), f(1, 2)), (f(0), f(3, 2)), 2, 0,
         f(-1, 420)),
        ("Ancho de exponentes, T[2,0]", (f(0), f(5, 4)), (f(0), f(1, 2)), 2, 0,
         f(-1, 780)),
    ]
    for nombre, alpha, beta, fila, columna, referencia in pruebas:
        valor = entrada(alpha, beta, fila, columna)
        assert valor == referencia, (valor, referencia)
        print(f"{nombre} = {valor}")
    valor = entrada((f(3, 2), f(1, 4), f(0)), (f(0),), 5, 2)
    assert valor < 0, valor
    print(f"Tres pesos, T[5,2] = b_5^(3) = {valor}")


if __name__ == "__main__":
    main()
