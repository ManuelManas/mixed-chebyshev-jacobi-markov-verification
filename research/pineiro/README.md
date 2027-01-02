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

The row function returns the first column in the band and all entries
of P inside that band as exact fractions. It evaluates a row without forming earlier
rows. In the decision result, first_negative_p is the first negative
position of P in row order, breaking ties by column. The zero positions
coincide for P and T, so first_zero applies to both. None indicates that
the sign does not occur inside the band.

Each inversion count is the number of earlier beta values greater than
the current one. Nonnegativity of T requires each count to be even. In
the second example their sum is even, but two individual counts are odd.
Although P is stochastic,
T[0,1] = −16/35. The flags t_nonnegative and t_strict include the necessary
individual parity checks. A positive Doob transform of T is available
precisely when t_nonnegative is true.

## Ordering the roots and computing the cutoff

The column nodes, pole sequence and inversion counts use the input order.
The row identity is independent of the order of its linear factors.
Consequently, the program sorts only the roots of those factors. It takes
the first min(n,p) values of alpha together with all the values of −beta
and processes them together in nondecreasing order. Ties are allowed
between the two lists of roots.

Use one-based indices i, j and d in the following formulas. Let gamma
contain beta and −alpha together in nondecreasing order, retaining
multiplicities. Write M for the largest column exponent. Compute

    C_alpha = max({0} ∪ {p floor(M − alpha_i) + i : M − alpha_i ≥ 1}),
    m_gamma = max({q floor(gamma_d − beta_j) + j − d : beta_j ≤ gamma_d}),
    cutoff = max(p, C_alpha, p + m_gamma).

Indeed, xi[qv+j−1] = v + beta_j. For each d and j the largest v with
xi[qv+j−1] ≤ gamma_d is floor(gamma_d − beta_j), provided this is
nonnegative. This evaluates the cutoff without scanning long intervals.
For all rows from this cutoff onward, both multipliers are positive at
every step. Among cutoffs at least p, this is the smallest one that can
guarantee that property through a choice of root order. Positivity of
the entries of the final row can start earlier.

In the notation of Theorem 3.7, M′_alpha = max(0, C_alpha − p) and M′_beta = m_gamma.

For comparison, let A and B be the integer parts of the spans of alpha
and beta. Let m_beta be defined like m_gamma using sorted beta alone.
Processing alpha first and then −beta in increasing order gives the
intermediate bound below. A bound based only on the two spans is last.

    cutoff ≤ p + max(p A, m_beta) ≤ p + max(p A, q (B+1) − 1).

For increasing beta, the intermediate bound is also at most the general
Jacobi bound max(p(A+1), p+qB−1). In Example 3.8 these three Piñeiro
cutoffs are 5, 7 and 8 for the original order of the lists. Rows 0 to 4
decide positivity. The tests also check the minima for rows 5 to 7.
In the parity example the cutoff is 2 and in Example 3.9 it is 5.
In both cases the independent tests check one additional row.

## Sample size and exact arithmetic

The test evaluates rows 0 through p−1 and samples each remaining
progression of step lcm(p,q). For w = p+q, the number of sampled rows equals

    min(cutoff, p + lcm(p,q) (1 + w(w+1)/2)).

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
expands x B_n in these forms to recover T. It compares all three orders
of the roots with that calculation in 91 systems. For Example 3.8, the
36 orders of the two exponent lists give 12 decisions each from four,
five and six rows. The place of −1/2 in alpha determines this number.

For 3,370 systems the tests enumerate the nodes directly to compare the
three cutoffs and check every multiplier from the joint cutoff to the
bound based on spans. The grid uses q from 1 to 4 and all orders of
beta_j = level_j + (j−1)/(q+1) with levels 0, 1 or 2 and minimum level 0.
The two lists of column exponents are (−1/2) and (−3/4,−1/2,1/3).
In three examples every root permutation at the last obstructed row
has at least one nonpositive multiplier. Further checks cover both
sides of the zero at t = 25/13, two rectangular bands and grids with
repeated and endpoint roots.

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
