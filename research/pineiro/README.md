# Piñeiro weights in arbitrary row and column order

The entries of the weight matrix are x^(alpha_i + beta_j) on (0,1).
Keep the given order of both lists. The p column exponents are alpha and
the q row exponents are beta. All matrix positions below start at zero.

## Running the programs

Use Python 3.9 or later with its standard library and assertions enabled.
Run these commands from the directory containing this file.

~~~sh
python3 -B check_pineiro.py
python3 -B pineiro.py --alpha=3/2,0,25/13 --beta=1/2,2/3,0 --row=3
python3 -B pineiro.py --alpha=0 --beta=1/2,0,1/4 --row=0
~~~

The expected test output is in [checks.txt](checks.txt). Each command runs
offline and prints its results to the terminal. The optional row request
performs one separate evaluation in addition to the sign test.

[The calculator](pineiro.py) accepts nonempty lists of integers, rational
strings and Fraction objects. Use --alpha=-1/4,0 when the first value is
negative. All sums alpha_i + beta_j must exceed −1. Within each list no two
entries may differ by an integer. The individual lists can be shifted by
opposite constants without changing the exponents of the weights.

## Reading the results

T is the monic recurrence matrix and P = H^(-1) T H, where H contains the
values of the monic forms at one. Rows of P sum to one. The diagonal of H
can have either sign. Decisions concern all positions allowed by the band.

~~~python
from pineiro import row, decide

alpha = ("3/2", 0, "25/13")
beta = ("1/2", "2/3", 0)
first, values = row(alpha, beta, 3)
assert first == 0 and values[1] == 0
test = decide(alpha, beta)
assert test.first_zero == (3, 1)
assert test.t_nonnegative and not test.t_strict
assert test.p_stochastic and not test.p_strict

other = decide((0,), ("1/2", 0, "1/4"))
assert other.inversions == (0, 1, 1)
assert other.p_strict and not other.t_nonnegative
~~~

The row function returns the first active column and all active entries
of P as exact fractions. It evaluates a single row without forming earlier
rows. In the decision result, first_negative_p is the first negative
position of P in row order, breaking ties by column. The zero positions
coincide for P and T, so first_zero applies to both. None indicates that
the sign does not occur inside the band.

Each inversion count is the number of earlier beta values greater than
the current one. Nonnegativity of T requires each count to be even. In
the second example their
sum is even, but two individual counts are odd. Although P is stochastic,
T[0,1] = −16/35. The flags t_nonnegative and t_strict include the necessary
individual parity checks. A positive Doob transform of T is available
precisely when t_nonnegative is true.

## Sample size and exact arithmetic

Let A and B be the integer parts of the spans of alpha and beta. The field
cutoff equals p + max(p A, q (B+1) − 1). The proof in the paper guarantees
strict positivity of P in the band from this row onward. The test evaluates
rows 0 through p−1 and samples each remaining progression of step lcm(p,q).
For w = p+q, the number of sampled rows is bounded by

    p + lcm(p,q) (1 + w(w+1)/2).

Multiplying all nodes and roots by a common denominator allows integer
arithmetic. Each branching stage uses the product of its site denominators,
including those for sites with zero mass. This gives a common positive
denominator on each row. Along a progression the cleared numerators
have degree at most w(w+1)/2. Forward differences and binary search
recover their sign intervals. The field samples counts row evaluations.
It excludes polynomial evaluations during binary search. For fixed bandwidth, binary search uses a logarithmic
number of evaluations in the cutoff and bit complexity is polynomial
in the input length.

## Independent tests

[The test script](check_pineiro.py) compares normalized rows and decisions
with elimination on the Cauchy moment matrix. It obtains the monic forms
by row operations, evaluates them at one by summing coefficients and
expands x B_n in these forms to recover T. It also checks all 36 orders
of a pair of three-element lists, both sides of the zero at t = 25/13,
two rectangular bands and grids with repeated and endpoint roots.

A separate test places a zero far beyond the interpolation samples. For
k = 0, 50, 10^18 and 10^40, take beta = (1/2, 2/3, 0), alpha = (k+3/2, 0, t)
and n = 3k+3. The test solves a linear equation for t by evaluating
the row identity at its first two column nodes. This gives P[n,n−2] = 0.
At k = 0 it gives t = 25/13. At each of the three larger tested k the
algorithm detects the first zero at (3k+3, 3k+1), using just 69 rows
with indices 0 through 68. Earlier negative entries do occur for those
three cases. The tests record the sampled indices and independently
evaluate the distant row. Only for the moderate case k = 50 does the
test also scan the entire prefix to check the location directly.
