# Shifted moment determinants in Lima’s binomial family

The case $r=3$ after Theorem 5.6 gives
$D_N^{(1)}=D_N^{(0)} 3^N h_N (9-N)(N+2)/18$.
The zero at $N=9$ prevents the prescribed Christoffel transformations.
The binomial Markov chain still exists.

## Reproduce the calculation

Run either command in this directory with Python 3.9 or later and the standard library.
Keep assertions enabled.

```sh
python3 -B shifted_binomial.py
python3 -B shifted_binomial.py --details
```

Both commands recompute all 28 cases with $1\le s\le r\le 7$,
compare every field of both CSV files and check every line of
[details.txt](details.txt). The second command also prints that file.
As an independent check, rational elimination on the moment matrices
evaluates all 420 shifted determinants for $0\le N\le 14$, including
the empty determinants at $N=0$.

## Read the tables

The polynomial for each pair $(r,s)$ is normalized as

$$
\frac{D_N^{(s)}}{D_N^{(0)} \prod_{i=0}^{s-1} r^{N+i}h_{N+i}}=aP(N).
$$

The denominator and the rational number $a$ are positive. The integer
coefficients of $P$ have greatest common divisor one. The script constructs
the polynomial by expanding a determinant of polynomials obtained from
the first $r$ rows of the moment matrix.

- [signs.csv](signs.csv) lists the degree, the shift $M$, all nonnegative
  integer zeros and the first index of each run of constant sign. For
  instance, `0=+ 9=0 10=-` means positive through 8, zero at 9 and negative
  from 10 onward.
- [coefficients.csv](coefficients.csv) gives the numerator and denominator
  of $a$ and the coefficients of $X^k$ in $P(X)$ and $P(X+M)$, in that order.
  Each row corresponds to one triple $(r,s,k)$.

All coefficients of $P(X+M)$ have the same strict sign. This verifies
the indicated sign for every $N\ge M$. Direct evaluation of $P(N)$ covers
each integer $0\le N<M$. Across these 28 cases the only zero occurs at
$(r,s,N)=(3,1,9)$.
