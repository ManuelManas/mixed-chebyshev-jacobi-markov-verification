"""Check Jacobi–Piñeiro coefficients independently from beta functionals.

Use Python 3.9+ and the standard library. Optional argument: manuscript TeX file.
Tests at 31 distinct rational points prove the nine one-variable identities
after clearing denominators, whose degrees are at most 24.
"""
from fractions import Fraction as F
from itertools import permutations
from math import prod
from pathlib import Path
import re
import sys

DEFAULT = Path(__file__).resolve().parents[1] / "tables/Tables.tex"
SOURCE = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT


def rising(x, count):
    return prod((x + i for i in range(count)), start=F(1))


def moment_recursions(alpha, gamma, last):
    """Eliminate moment functionals successively; expand x P_n by monic division."""
    p = len(alpha)
    size = last + 2
    moments = []
    for j in range(size):
        s = alpha[j % p] + j // p
        row = [F(1)]
        for i in range(1, size):
            row.append(row[-1] * (s+i) / (s+gamma+i+1))
        moments.append(row)
    polys = []
    pivots = []
    for n in range(size):
        poly = [F(0)] * n + [F(1)]
        for j in range(n):
            residual = sum(x*y for x,y in zip(poly,moments[j]))
            scale = residual / pivots[j]
            for k,v in enumerate(polys[j]):
                poly[k] -= scale*v
        pivots.append(sum(x*y for x,y in zip(poly,moments[n])))
        assert pivots[-1] != 0
        polys.append(poly)
    out = []
    for n in range(size - 1):
        residual = [F(0)]+polys[n]
        coeff = {}
        for k in range(n+1,-1,-1):
            scale = residual[k]
            coeff[n-k] = scale
            for i,v in enumerate(polys[k]):
                residual[i] -= scale*v
        assert all(x==0 for x in residual)
        assert coeff[-1] == 1 and all(v==0 for d,v in coeff.items() if d>p)
        out.append(coeff)
    return out


def q_ratios(R,m,a,G,u,v):
    common=(m-R+u)*(m-R+v)*(R+a-1)
    return [
        common*rising(4*R+m+a+u+G-4,4)/((R+u-v)*(R+m+u)*(R+m+a+u-1)*rising(4*R+a+G-4,4)),
        common*rising(4*R+m+a+v+G-3,4)/((R-u+v)*(R+m+v)*(R+m+a+v-1)*rising(4*R+a+G-3,4)),
        common*R*rising(4*R+m+a+u+G-1,4)/((R+1+u-v)*(R+1)*(R+m+u+1)*(R+m+a+u)*rising(4*R+a+G-2,4)),
    ]


def sign(x):
    return (x>0)-(x<0)


def check_three():
    cases = 0
    nonpositive = 0
    signs = 0
    for m,u,v,a,G in [(1,F(1,5),F(2,5),F(1,5),F(1,93)),
                       (2,F(13,17),F(2,19),F(5,7),F(2,5)),
                       (4,F(1,9),F(8,9),F(16,19),F(1,43)),
                       (3,F(3,13),F(11,13),F(5,2),F(9,4)),
                       (5,F(9,10),F(1,10),F(3,2),F(6,11))]:
        for alpha in permutations((a+m+u-1,a-1,a+m+v-1)):
            cases += 1
            nmax=3*(m+1)+2
            actual = moment_recursions(alpha,G-1,nmax)
            for n,row in enumerate(actual):
                assert row[0]>0 and (n==0 or row[1]>0)
                if n>=3:
                    R,k=divmod(n,3)
                    expect=prod(R+alpha[k]-exponent for i,exponent in enumerate(alpha) if i!=k)
                    assert sign(expect)==sign(row[3])
                if n>=3*(m+1):
                    assert all(row[d]>0 for d in range(min(3,n)+1))
            if alpha[0]==a-1:
                assert actual[2][2]<0
                nonpositive+=1
                continue
            u1=alpha[0]-a-m+1
            v1=alpha[1 if alpha[2]==a-1 else 2]-a-m+1
            expected=True
            for n in range(3,nmax+1):
                R,k=divmod(n,3)
                ratios=q_ratios(R,m,a,G,u1,v1)
                compare={0:0,1:1}.get(k) if alpha[1]==a-1 else {1:1,2:2}.get(k)
                result=1-ratios[compare] if compare is not None else 1
                assert sign(actual[n][2])==sign(result),(alpha,G,n,result,actual[n][2])
                signs+=1
                if compare is not None:
                    cutoff=(max(1,m//2),m//2,(m-1)//2)[compare]
                    if R<=cutoff:
                        expected &= result>0
            assert expected==all(row[d]>0 for n,row in enumerate(actual) for d in range(min(3,n)+1))
            nonpositive+=not expected
    return cases, signs,nonpositive


def integer_list(text):
    # Strip only the alignment commands present in the printed vectors.
    plain = re.sub(r"\s+", "", text.replace(r"\\", "").replace(r"\quad", "").replace("&", ""))
    if not re.fullmatch(r"[+-]?\d+(?:,[+-]?\d+)*", plain):
        raise ValueError(f"invalid signed integer list: {text!r}")
    return [int(value) for value in plain.split(",")]


def four_data(text):
    table, polynomials = text.split("The coefficient vectors below", 1)
    constants = {}
    for row in table.splitlines():
        if not re.match(r"\s*\(\d", row):
            continue
        match = re.fullmatch(r"\s*\((\d+),(\d+)\)&([+-]?\d+)/([+-]?\d+)&(.+?)(?:\\\\)?\s*", row)
        if not match:
            raise ValueError(f"invalid constant or denominator row: {row}")
        n, j, numerator, denominator, values = match.groups()
        key = int(n), int(j)
        if key in constants:
            raise ValueError(f"duplicate denominator data for {key}")
        constant = F(int(numerator), int(denominator))
        shifts = [F(value, 10) for value in integer_list(values)]
        if constant <= 0 or min(shifts) <= 0:
            raise ValueError(f"nonpositive constant or denominator shift for {key}")
        constants[key] = constant, shifts
    coefficients = {}
    vectors = polynomials.split(r"\end{align*}", 1)[0]
    for match in re.finditer(r"P_\{(\d+),(\d+)\}:\s*\\;&\(([^()]*)\)", vectors):
        key = int(match[1]), int(match[2])
        if key in coefficients:
            raise ValueError(f"duplicate polynomial for {key}")
        values = integer_list(match[3])
        if min(values) <= 0:
            raise ValueError(f"nonpositive numerator coefficient for {key}")
        coefficients[key] = values
    expected = {(n, 2) for n in range(3, 8)} | {(n, 3) for n in range(4, 8)}
    if set(constants) != expected or set(coefficients) != expected or vectors.count("P_{") != len(expected):
        raise ValueError("the certificate must contain exactly the nine expected numerator and denominator rows")
    return constants, coefficients


def check_four():
    alpha=tuple(map(F,('2/5','-4/5','3/5','-7/10')))
    constants, coefficients=four_data(SOURCE.read_text().split('The positive constants and denominator data are')[-1])
    def labelled(i):
        return alpha[(i-1)%4]+(i-1)//4
    for G in range(1,32):
        gamma=F(G-1)
        actual=moment_recursions(alpha,gamma,8)
        for (n,j),(c,poles) in constants.items():
            R,k=divmod(n,4)
            nodes=[labelled(i) for i in range(k+1,k+6-j)]
            delta=F(0)
            for h,z in enumerate(nodes):
                numerator=(z+R)*prod(z-e+R for e in alpha)
                denominator=rising(z+gamma+5*R+k-j,j+2)*prod(z-y for i,y in enumerate(nodes) if i!=h)
                delta+=numerator/denominator
            polynomial=sum(v*G**i for i,v in enumerate(coefficients[n,j]))
            assert delta==c*polynomial/prod(G+p for p in poles)
            def prefactor():
                top=(labelled(k+1)+gamma+5*R+k+1-j)*rising(gamma+4*R+k+1-j,j)
                top*=prod(rising(e+gamma+4*R+k+1-j,j) for e in alpha)
                bottom=prod(labelled(h)+gamma+5*R+k-j for h in range(6+k-j,6+k))
                bottom*=prod(rising(labelled(h)+gamma+5*R+k+1-j,j) for h in range(k+1,k+5))
                return top/bottom
            assert actual[n][j]==prefactor()*delta
    # Removable zero in R=0, k=3 at alpha_4+gamma+1=0.
    singular=moment_recursions(alpha,-alpha[3]-1,3)[3][2]
    triple=moment_recursions(alpha[:3],-alpha[3]-1,3)[3][2]
    assert singular==triple and triple>0
    return len(constants),31,singular


if __name__=='__main__':
    print('three-weight systems, exact depth-two signs, systems failing positivity:',check_three())
    print('four-weight identities, unisolvence nodes each, removable boundary b3^(2):',check_four())
