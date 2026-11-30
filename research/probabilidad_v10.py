"""Independent checks for the hostile audit. Python 3.9+, standard library."""
from fractions import Fraction as Q
from math import comb, sqrt, pi, exp, expm1, log, fsum


def multiply(a, b, degree):
    c = [0] * (min(degree + 1, len(a) + len(b) - 1))
    for i, ai in enumerate(a):
        for j, bj in enumerate(b[:max(0, len(c) - i)]):
            c[i + j] += ai * bj
    return c


def power_coeff(a, power, degree):
    result = [1]
    for _ in range(power):
        result = multiply(result, a, degree)
    return result[degree] if len(result) > degree else 0


def lagrange_excursions():
    checks = 0
    for factors in [(1, 1), (1, 2, 4), (1, 1, 2, 3, 5)]:
        polynomial = [3]
        for factor in factors:
            polynomial = multiply(polynomial, [1, factor], len(factors))
        for r in [Q(2, 3), Q(1), Q(5, 4)]:
            normal = sum(value*r**(k-1) for k, value in enumerate(polynomial))
            weights = {1-k: value*r**(k-1)/normal for k, value in enumerate(polynomial)}
            returns = {0: Q(1)}
            fresh = {0: Q(1)}
            for n in range(1, 24):
                for distribution in [returns, fresh]:
                    nxt = {}
                    for i, probability in distribution.items():
                        for k, pk in weights.items():
                            if i + k >= 0:
                                nxt[i+k] = nxt.get(i+k, 0) + probability*pk
                    distribution.clear()
                    distribution.update(nxt)
                expected_u = Q(power_coeff(polynomial, n+1, n), (n+1)*polynomial[0])/normal**n
                expected_f = (polynomial[1]/normal if n == 1 else
                              Q(polynomial[0]*power_coeff(polynomial, n-1, n), n-1)/normal**n)
                assert expected_u == returns[0] and expected_f == fresh.pop(0)
                checks += 2
    print(f"Skip-free cyclic Lagrange formulas: {checks} exact return and first-return comparisons.")


def binom0(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def reflection(n, i, j):
    return Q((j+1)*(binom0(2*n,n+j-i)-binom0(2*n,n+j+i+2)), (i+1)*4**n)


def fixed_state_check():
    checks = 0
    for i in range(5):
        dist = {i: Q(1)}
        for n in range(17):
            for j in range(7):
                assert dist.get(j, 0) == reflection(n,i,j)
                checks += 1
            nxt = {}
            for k, p in dist.items():
                for j, weight in [(k-1,Q(k,4*(k+1))),(k,Q(1,2)),(k+1,Q(k+2,4*(k+1)))]:
                    if j >= 0:
                        nxt[j] = nxt.get(j,0)+weight*p
            dist = nxt
    print(f"Lazy reflection versus Jacobi transition propagation: {checks} exact comparisons.")
    for i,j in [(0,0),(2,0),(0,3),(2,3),(5,4)]:
        n=16000
        ratio=float(reflection(n,i,j))*n**1.5/(4*(j+1)**2/sqrt(pi))
        assert abs(ratio-1)<0.006
        print(f"n={n}, i={i}, j={j}, transition/leading asymptotic = {ratio:.6f}")


def uniform_arch(n):
    # f_n = (-1)^(n+1) integral_0^1 (t choose n) dt ; z/log(1/(1-z))=integral (1-z)^t dt.
    a = [Q(1)]
    for k in range(n):
        a = [v/(k+1) for v in multiply(a,[-k,1],n)]
    return (-1)**(n+1)*sum(v/(k+1) for k,v in enumerate(a))


def first_return_checks():
    for name, u, arch in [
        ('arcsine', lambda n: Q(comb(2*n,n),4**n),lambda n:Q(comb(2*n,n),4**n*(2*n-1))),
        ('uniform',lambda n:Q(1,n+1),uniform_arch),
        ('semicircle',lambda n: Q(comb(2*n+2,n+1),4**n*(n+2)),
         lambda n: Q(1,2) if n==1 else Q(comb(2*n,n),2*4**n*(2*n-1)))]:
        a=[Q(0)]
        for n in range(1,29):
            f=u(n)-sum(a[k]*u(n-k) for k in range(1,n))
            a.append(f)
            assert f==arch(n)
        print(f"First returns via renewal versus closed form: {name}, 28 exact coefficients.")
    # Uniform case: x=exp(-t/n); the scaled integral avoids ill-conditioning as n grows.
    for n in [10**4,10**8,10**16]:
        dt=Q(1,1000)
        def g(t):
            logratio=-t/n-log(-expm1(-t/n))
            return exp(-t*(1-1/n))/(pi**2+logratio**2)
        ratio=log(n)**2*float(dt)*fsum(g((k+0.5)*float(dt)) for k in range(30000))
        print(f"Uniform weight: n={n}, midpoint quadrature n*(log n)^2*f_n = {ratio:.6f}")


def exterior_h():
    # Divide each moment column by the common Gamma ratio at s=1+v.
    def row(s):
        s=Q(s)
        return (1/s, 1/(s+2), (s-Q(1,2))*(s+Q(3,2))/(s*(s+2)*(s+1)))
    c0,c1=Q(1,4),Q(-11,8)
    for s in [1,2]:
        v0,v1,v2=row(s)
        assert c0*v0+c1*v1+v2==0
    assert 1+c0+c1==Q(-1,8)
    print("Ordinary weak pairwise q=2 example: leading elimination exact, h_2=-1/8.")


if __name__ == "__main__":
    exterior_h()
    lagrange_excursions()
    fixed_state_check()
    first_return_checks()
