"""Cotejo exacto independiente de la diagonal de desplazamiento q-1 de Jacobi.

Biblioteca estándar. En un lado se eliminan los momentos. En el otro se
calcula una diferencia de coeficientes de interpolación del factor Newton.
"""
from fractions import Fraction as Q
from math import fsum, log1p, prod


def parse(s):
    return tuple(Q(x) for x in s.split())


def subdiagonal_from_moments(alpha, a, b, size):
    """First subdiagonal of the unit lower factor of the moment matrix."""
    p, q = len(alpha), len(b)
    moment_tables = []
    for item in alpha:
        z = 1 + item
        table = [Q(1)]
        for step in range(size // q + size // p + 3):
            table.append(table[-1] * prod(z+step+x for x in a)
                         / prod(z+step+x for x in b))
        moment_tables.append(table)
    table = []
    for n in range(size):
        row = []
        u, j = divmod(n, q)
        for k in range(size):
            v, i = divmod(k, p)
            row.append(moment_tables[i][u+v] / (1+alpha[i]+u+v+b[j]))
        table.append(row)
    result = [Q(0)]
    for k in range(size-1):
        pivot = table[k][k]
        assert pivot, ('singular pivot', k)
        result.append(table[k+1][k] / pivot)
        for i in range(k+1, size):
            multiplier = table[i][k] / pivot
            for j in range(k+1, size):
                table[i][j] -= multiplier * table[k][j]
    return result


def pole(n, b):
    v, j = divmod(n, len(b))
    return v+b[j]


def node(k, alpha):
    v, i = divmod(k, len(alpha))
    return 1+v+alpha[i]


def d(n, a, b):
    j = n % len(b)
    return prod(((b[j]-b[h]) / (b[j]-a[h]) for h in range(j)), start=Q(1))


def H(n, alpha, a, b):
    def F(m):
        return prod((pole(m, b)-a[k % len(a)]-k//len(a) for k in range(m)),
                    start=Q(1))
    y, yp = pole(n, b), pole(n+1, b)
    return (F(n+1) / F(n) *
            prod(((node(k, alpha)+y)/(node(k, alpha)+yp) for k in range(n+1)),
                 start=Q(1)))


def log_ratio(n, alpha, a, b):
    """Log of the exact H(n+q)/H(n) split into its three products."""
    q = len(b)
    y = float(pole(n, b))
    th = float(pole(n+1, b)-pole(n, b))
    p = len(alpha)
    a = tuple(map(float, a))
    alpha = tuple(map(float, alpha))
    def x(k):
        return 1+alpha[k % p]+k//p+y
    aa = fsum(log1p(th/(y+1-ah)) for ah in a)
    bb = fsum(log1p(th/(x(k)*(x(k)+1+th))) for k in range(n+1))
    cc = -fsum(log1p(th/(x(k)+1)) for k in range(n+1,n+q+1))
    return fsum((aa,bb,cc))


def check(label, alpha, a, b):
    p, q = len(alpha), len(a)
    assert all((alpha[i]-alpha[j]).denominator!=1
               for i in range(p) for j in range(i))
    assert all(x-y<=0 or (x-y).denominator!=1 for x in a for y in b)
    rows = subdiagonal_from_moments(alpha, a, b, 24+q+2)
    nchecked, derivatives, negatives = 0, 0, 0
    for n in range(0,25):
        th = pole(n+1,b)-pole(n,b)
        if th==0:
            y = pole(n,b)
            xx = [node(k,alpha)+y for k in range(n+q+1)]
            slope = (sum(1/(y+1-ah) for ah in a)
                     +sum(1/(x*(x+1)) for x in xx[:n+1])
                     -sum(1/(x+1) for x in xx[n+1:]))
            divided = H(n,alpha,a,b)*slope
            derivatives+=1
        else:
            divided = (H(n+q,alpha,a,b)-H(n,alpha,a,b))/th
        entry = rows[n+q+1]-rows[n+1]
        expected = d(n+1,a,b)/d(n,a,b)*divided
        assert entry==expected, (label, n, entry, expected)
        nchecked+=1
        negatives+=int(entry<0)
    worst = 0.
    for j in range(q):
        th = float(pole(j+1,b)-pole(j,b))
        if th==0:
            continue
        n = q*5000+j
        scaled = n * log_ratio(n,alpha,a,b) / (q*q*th)
        worst = max(worst,abs(scaled-1))
    assert worst < 0.004, (label, worst)
    print(f'{label:36}  exactas={nchecked:2d}  negativas={negatives:2d}  '
          f'theta_cero_derivada={derivatives:2d}  error_rel_finito={worst:.5g}')
    return nchecked


if __name__=='__main__':
    data=[
        ('Todos los Gamma cancelan', '2/5 -2/7', '0 1/2', '0 1/2'),
        ('Cierre negativo', '7/3 -1/4 2/5', '0 23/10', '1/2 17/6'),
        ('Cierre cero, polos repetidos', '1/3', '0 1/2','0 1'),
        ('Tres filas, polos repetidos', '5/2 1/3', '-2/7 3/5 11/6','0 1 10/3'),
        ('Casi resonancia por izquierda', '11/7 -1/4 1/3','0 997/1000', '0 8/3'),
        ('Casi resonancia por derecha', '-1/4 1/3 11/7','0 1003/1000', '0 8/3'),
        ('Cuatro filas; varias inversiones', '8/3 -1/5', '-1/3 9/8 7/2 19/4', '0 2 17/4 21/4'),
        ('Separaciones iguales, desorden', '8/3 1/5 -1/11','0 2/7 4/7 6/7','1/2 3/4 1 5/4'),
    ]
    count=sum(check(label,parse(alpha),parse(a),parse(b)) for label,alpha,a,b in data)
    print('Total de comparaciones exactas:',count)
