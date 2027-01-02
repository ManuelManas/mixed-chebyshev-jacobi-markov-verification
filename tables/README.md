# Tables and worked examples

[Open the four-page PDF](Tables.pdf) for the 36 exponent orders, the boundary example,
selected minors, coefficient counts and [Table 1](table_1.csv), which compares direct
row evaluation with the interval algorithm.

All row and column indices start at zero. T denotes the monic recurrence
matrix. P denotes its diagonal normalization by the values h at one.
All minima are taken within the band. Open the linked CSV files to see
the exact values. When importing into a spreadsheet, keep the columns as
text to preserve fractions and large integers.

## Entrywise positivity

| Location in the paper | Data | Result |
| --- | --- | --- |
| Example 3.6 | [First four rows of T](example_3_6.csv) | All 21 entries in the band are positive. |
| Example 3.6 | [Upper initial minors at displacement two](example_3_6_minors.csv) | The first negative minor in this sequence has order 50. |
| After Theorem 3.7 | [First two rows](parity.csv) | The inversion counts are 0, 1, 1. The first two row minima of P are 1/21 and 1/320. P is stochastic but T[0,1] = −16/35. |
| Example 3.8 | [All 36 orders and their cutoffs](example_3_8.csv) | Four orders give strict positivity for both T and P. Twelve more give it only for P. For the other twenty both matrices have negative entries. |
| Example 3.9 | [Transition at the boundary](example_3_9.csv) | P[3,1] = (25 − 13t)/280. |

For the parity example, α = (0) and β = (1/2, 0, 1/4). The column
`inversions` gives the number of larger predecessors of βₙ₊₁ on row n.
The two rows shown suffice because the cutoff is 2. The parity condition
on the three exponents uses all three counts separately.

In Example 3.8 the code 123 preserves the given order and 213 exchanges
the first two exponents. For α = (3/4, −1/2, 5/4) and β = (5/4, 3/2, 0)
the cutoff is 5. The first five row minima of P are 3/88, 650/20349,
28/32175, 496/42075 and 7/1980.

For each pair of orders the cutoff is 4, 5 or 6 according to the position
of −1/2 in α. The minima and first negative entries in the file refer to
rows from zero up to, but excluding, the cutoff. A blank field indicates
no negative entry in that range. The [independent calculation from the
moments](../research/moments/permutaciones_33.csv) retains eight rows
for every pair. Its minima therefore cover a longer range. The verification
compares the two calculations entry by entry in all eight rows.

In Example 3.9 the column exponents are (3/2, 0, t) and the row exponents
are (1/2, 2/3, 0). The minimum m₃ omits the transition from three to one.
The other five minima use every position inside the band. Rows 0 through 4
suffice for the sign test. Row 5 illustrates positivity at the cutoff.

| t | P[3,1] | m₀ | m₁ | m₂ | m₃ | m₄ | m₅ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 19/10 | 3/2800 | 5/176 | 399/16988 | 25/22113 | 27/1750 | 81/12320 | 24/4543 |
| 25/13 | 0 | 13/460 | 5187/221960 | 65/57834 | 27/1820 | 27/4004 | 51/9680 |
| 39/20 | −1/800 | 5/178 | 399/17174 | 50/44793 | 99/7000 | 171/24640 | 1264/240669 |

## Total positivity and factorization

[Factors and minors](factors.csv) gives the values for Examples 4.21,
4.22 and 4.26 and Proposition 4.23. The formulas for the limits of ratios
of minors are evaluated at the indicated parameters. In Example 4.21 the
reversed column order gives the zero limit by the negative exponent
difference. In Example 4.26 all four corner minors of C are positive
although the minor on rows 1, 2, 3 and columns 0, 1, 2 equals −65/42504.

The [calculation after Example 4.26](../research/perturbation/check_shifts.py)
checks rows 0 through 23 in all three upper factors. At ε = 0 all these
diagonal entries are positive. At ε = 1/3, 1/4, 1/5, 1/10 and 1/20,
the first negative entry in the first factor occurs in row 3, 3, 4, 6
and 8, respectively. The article proves the assertion for arbitrarily
long finite sequences of rows.

## Section 5.3 · Lima’s binomial family

The [calculation of shifted determinants](../research/binomial/README.md)
covers the 28 pairs with 1 ≤ s ≤ r ≤ 7. The [signs and zeros](../research/binomial/signs.csv)
and [polynomial coefficients](../research/binomial/coefficients.csv)
show that the only zero in this range occurs for r = 3, s = 1 and N = 9.
For r = 3 the zero prevents the prescribed Christoffel transformations.
The binomial Markov chain still exists.

## Proposition 6.2

[Counts](proposition_6_2.csv) are obtained by expanding all 99 polynomials.
The [full coefficient table](../research/jacobi/regions.csv) gives one
record per nonzero coefficient. Its fields specify the region, σ = 6x,
the representative r, the column minus the row, the exponents of u and t,
and the integer coefficient. In region I, r is the row index. Elsewhere
the row is r + 6t, with r from 3 to 8. The extreme subdiagonal for rows
at least three is treated separately in the proof.

| Region | Condition | Polynomials | Positive terms | Negative terms | Positive constants |
| --- | --- | ---: | ---: | ---: | ---: |
| I | N < 3 | 24 | 180 | 0 | 24 |
| A | N ≥ 3 and H > 2t | 60 | 8,116 | 0 | 60 |
| B | N ≥ 3, H = 2t and N below the cutoff | 15 | 240 | 0 | 15 |

## Table 1

[Direct evaluation and the interval algorithm](table_1.csv) both use formula
(14) to expand rows of P. In [all 46 cases](../research/comparison/benchmark.csv)
the two methods agree on the first negative entry and the first zero inside
the band or on their absence. The row counts exclude the extra polynomial
evaluations during binary search. The times include them.

| q | H | x | Direct rows | Sampled rows | Direct (ms) | Intervals (ms) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 20 | 0 | 63 | 63 | 4.10 | 5.97 |
| 2 | 100 | 0 | 303 | 99 | 21.13 | 9.35 |
| 2 | 1000 | 0 | 3003 | 99 | 213.94 | 9.87 |
| 2 | 1000 | −1/2 | 3006 | 99 | 217.19 | 10.02 |
| 3 | 1000 | 0 | 3003 | 69 | 312.29 | 10.03 |

The [timing procedure](../research/comparison/README.md) alternates
the methods over seven calls each for H ≤ 100 and five for H = 1000.
The archive contains 620 individual measurements. The table rounds the
medians to two decimal places. At q = 2, H = 1000 and x = 0, the direct
median divided by the interval median is about 21.7. Timings depend on
the implementation and machine.

### Separate check with bidiagonal factors

The [bidiagonal scan](bidiagonal_check.csv) compares a scan of T with
the interval method for P in a separate experiment for q = 2. Both
matrices have the same entry signs in this family. The [recorded
results](../research/jacobi/bench.txt) give medians of three calls in
milliseconds, cutoffs, sample counts and first negative positions.
NA in a timing column indicates that the scan was omitted. This check
is independent of Table 1.

## Reproducing the tables

Run these commands from the repository root with Python 3.9 or later
and the standard library. The first checks all nine CSV files in this
directory, the 36 permutations and all 8,536 nonzero coefficients. It
also rebuilds the five rows of Table 1 from the recorded measurements.
The second checks the typeset data against the CSV files. The third
checks the sign decisions, row counts, medians and ratios in all 46 cases.

~~~sh
python3 -B tables/generate.py
python3 -B tables/pdf_data.py
python3 -B -S research/comparison/compare.py
~~~

To regenerate the nine CSV files and rebuild the PDF, run the following
commands with TeX Live and latexmk installed.

~~~sh
python3 -B tables/generate.py --write
python3 -B tables/pdf_data.py --write
(cd tables && latexmk -pdf Tables.tex)
~~~

To repeat the direct and interval measurements on this machine, run

~~~sh
python3 -B -S research/comparison/compare.py --time > fresh.csv
~~~

To repeat the separate check with bidiagonal factors, run

~~~sh
python3 -B research/bench.py
~~~
