# Markov Chains for Mixed-Type Chebyshev and Jacobi Systems

Manuel Mañas · Verification files · 1 January 2027 · v29

This directory contains the programs, the tables and the numerical data for the paper. All calculations run offline with Python 3.9 or later and its standard library. The article gives the mathematical arguments, including the coefficient recurrences used in the three finite positivity checks.

## Reproduce the results

Extract the entire archive and open a terminal in the directory containing this file. Keep Python assertions enabled.

~~~sh
python3 -B verify.py
~~~

This command runs 52 test suites. It reports each result and writes the individual logs and a summary to research/results/. The calculations use exact rational or integer arithmetic for the sign tests. Some additional checks compare asymptotic expressions numerically. Test samples can overlap.

The archive contains all the values needed for these comparisons. If a copy of the article TeX is available, the optional command below reads the example values and timings directly from that file.

~~~sh
python3 -B verify.py --manuscript /path/to/article.tex
~~~

## Read the tables

[Tables.pdf](tables/Tables.pdf) gives the formulas, the numerical tables for the three positivity calculations and the timing results. [Tables.tex](tables/Tables.tex) is the corresponding source. The complete lists of nonzero monomial coefficients are supplied as plain CSV files. Each omitted monomial has coefficient zero.

| Paper | File | Contents |
| --- | --- | --- |
| Theorem 4.23 | [three_weights.csv](tables/three_weights.csv) | 39,602 terms of nine polynomials, with the six exponents in the order M, K, a, G, U, V |
| Proposition 4.26 | [four_weights.csv](tables/four_weights.csv) | 65 coefficients of the nine numerators U, at the exact scale used in the proof |
| Proposition 6.4 | [regions.csv](tables/regions.csv) | 8,536 terms of 99 polynomials, grouped by the cases in Table 3 |
| Table 1 | [bench.txt](research/bench.txt) | The ten recorded cases, machine and interpreter, medians, row bounds, sample sizes and negative positions |

For the first file, cases 1 to 7 follow the substitutions in the order in which they appear in the proof. II and III identify the other two divided differences. For the second file, G is the exponent of the indeterminate and the last two fields give an exact fraction. For the third, sigma is six times the final column exponent, and column_offset is the column index minus the row index. The parameters u and t in the CSV header are the exponents of the corresponding variables. The positions in a matrix are numbered from zero.

~~~sh
python3 -B research/check_coefficients.py
python3 -B research/check_regions.py
python3 -B research/check_rigidity.py
~~~

The first program recomputes all 48,203 nonzero coefficients. The second compares the coefficients in the monomial and Newton bases with the counts in Table 3. The last checks the common chains, including the change of scale of the Toeplitz coefficients, and examples in which equality fails.

## Evaluate a single row and locate sign changes

Run the following Python code from the directory containing this file.

~~~python
from research.local_rows import row, decide

a = (0, "3/2", "11/6")
b = (0, 2, "5/2")
alpha = ("1/2", 0)
start, entries = row(a, b, alpha, 0)
assert start == 0
assert tuple(map(str, entries)) == ("3/7", "23/42", "0", "1/42")
assert decide(a, b, alpha) == (4, 4, {0: (0, 2)})
~~~

Use integers, rational strings or fractions.Fraction. The function row calculates the normalized row in Theorem 6.1 and returns the first column and all entries within the band. Negative values are allowed during the test.

The decision in Theorem 6.3 returns the row bound, the number of rows sampled and a dictionary. Key −1 gives the first negative position in row order, breaking ties by column. Key 0 gives the first zero inside the band. A missing key means that the corresponding sign is absent. The matrix is stochastic precisely when key −1 is absent.

## Independent comparisons and timings

~~~sh
python3 -B research/local_rows.py --check
python3 -B research/finite_band.py --check
python3 -B research/audit_rows.py
python3 -B research/bench.py
~~~

The first two programs compare the polynomial expansion with the calculation using bidiagonal factors and elimination of the moment matrix. The third compares 17,966 entries in 2,086 rows of 146 systems. The last repeats the timing experiment, separately from the other tests. It records the median of three calls. Timings depend on the machine. The program checks the row bounds and the locations of the negative entries before printing results.
