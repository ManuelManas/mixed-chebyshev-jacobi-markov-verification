# Tables and worked examples

[Open the four-page PDF](Tables.pdf) with the 36 orders, the boundary example, selected minors, coefficient counts and both timing tables.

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
| After Theorem 3.7 | [Parity and signs](parity.csv) | The inversion counts are 0, 1, 1. P is stochastic but T[0,1] = −16/35. |
| Example 3.8 | [Three selected orders](example_3_8.csv) and [all 36 orders](../research/moments/permutaciones_33.csv) | Four orders give strict positivity for both T and P. Twelve more give it only for P. For the other twenty both matrices have negative entries. |
| Example 3.9 | [Transition at the boundary](example_3_9.csv) | P[3,1] = (25 − 13t)/280. |

The full file of permutations records the column and row exponents, the
individual inversion counts, the first three values of h, the two minima
for rows 0 through 7, the first negative entry of each matrix in this
range, and the eight row minima of P. A blank entry in either column for
negative entries means that none occurred in the indicated rows.

In Example 3.9 the column exponents are (3/2, 0, t) and the row exponents
are (1/2, 2/3, 0). The minimum m₃ omits the transition from three to one.
The other five minima use every position inside the band.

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

[Elapsed times in milliseconds](table_1.csv) compare the scan using
bidiagonal factors of T with interpolation for P. The times are medians
of three calls. The [archived measurements](../research/jacobi/bench.txt) also
list the cutoffs, sample counts and positions of the first negative entries.
A dash in the table corresponds to NA in the CSV and indicates an unmeasured
scan. New timings depend on the machine.

| H | Scan, x = 0 | Intervals, x = 0 | Scan, x = −1/2 | Intervals, x = −1/2 |
| ---: | ---: | ---: | ---: | ---: |
| 10² | 35.484 | 9.200 | 36.327 | 9.154 |
| 10³ | 4808.655 | 9.766 | 4893.560 | 9.891 |
| 10⁶ | — | 12.107 | — | 12.457 |
| 10¹⁸ | — | 23.878 | — | 24.568 |
| 10⁶⁰ | — | 150.949 | — | 154.885 |

## Table 2

The [second experiment](table_2.csv) uses the same formula to expand
rows of P for both methods. In [all 46 cases](../research/comparison/benchmark.csv)
both methods agree on the first negative entry and the first zero inside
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
The medians in the table are rounded to two decimal places.

## Reproducing the tables

Run [generate.py](generate.py) from the repository root with Python 3.9
or later and the standard library. The default command checks the nine
CSV files in this directory, the 36 permutations and all 8,536 nonzero
coefficients. It repeats the mathematical decisions underlying Table 1
and rebuilds Table 2 from the individual times. The second command
checks the decisions, row counts, medians and ratios in all 46 cases.

~~~sh
python3 -B tables/generate.py
python3 -B research/comparison/compare.py
~~~

To regenerate the nine CSV files from the exact formulas and the archived
measurements, use the following command.

~~~sh
python3 -B tables/generate.py --write
~~~

To repeat the experiments on this machine, run the two commands below.

~~~sh
python3 -B research/bench.py
python3 -B -S research/comparison/compare.py --time > fresh.csv
~~~

## Typeset tables

The PDF is included in the download. To rebuild it after regenerating the CSV files, use Python and a TeX Live installation with latexmk, starting in the repository root.

~~~sh
python3 -B tables/pdf_data.py --write
cd tables
latexmk -pdf Tables.tex
~~~
