# Markov Chains and Positivity Regions for Jacobi Multiple Orthogonal Polynomials of Mixed Type

**Manuel Mañas** · Programs and tables

[**Download all programs and tables in one ZIP**](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/latest/download/Jacobi-programs-and-tables.zip)

This directory contains the programs, inputs, coefficients and tables needed to reproduce the calculations offline. Start with the [four-page PDF of the main tables](tables/Tables.pdf) or open the [complete tables in CSV format](tables/README.md). All references below use the numbering of the article.

## Reproduce the results

In the directory containing this README, run

~~~sh
python3 -B verify.py
~~~

Use Python 3.9 or later with its standard library and assertions enabled. No installation, network access, article source or LaTeX is needed. The command checks the file digests, repeats the calculations and compares the results with the archived tables. Add --verbose for the individual logs.

## Find a calculation

| Article | What to check | Files |
| --- | --- | --- |
| Theorems 3.3 and 3.4 | One row of the normalized Jacobi recurrence and the signs in its band | [Jacobi programs and usage](research/jacobi/README.md) |
| Example 3.6 | A positive band and a negative initial minor of order 50 | [Row minima](tables/example_3_6.csv) · [Exact determinants](tables/example_3_6_minors.csv) |
| Theorem 3.7 | Piñeiro weights with both exponent lists in any order | [Program and usage](research/pineiro/README.md) · [Parity example](tables/parity.csv) |
| Examples 3.8 and 3.9 | All 36 orders of the same exponents and the transition from three to one | [All orders](research/moments/permutaciones_33.csv) · [Boundary](tables/example_3_9.csv) |
| Theorems 4.2, 4.15 and 4.28 | Signs of minors, existence of a full positive factorization and boundedness | [Factors and limits](tables/factors.csv) · [Tests](research/jacobi/README.md#checks-and-data) |
| After Example 4.26 | The first 24 pivots for each shift and the first 24 diagonal entries of each upper factor at six parameter values | [Perturbation check](research/perturbation/check_shifts.py) |
| Section 5 | Returns, Lima's monic polynomials and binomial probabilities | [Returns](research/jacobi/audit_returns.py) · [Polynomials](research/jacobi/check_lima_polynomials.py) · [Transitions](research/jacobi/check_binomial.py) |
| Theorem 6.1 | First zero and first negative entry using integer intervals | [Jacobi](research/jacobi/local_rows.py) · [Piñeiro](research/pineiro/pineiro.py) |
| Proposition 6.2 | A unique negative entry in the final row to be tested | [99 polynomials](tables/proposition_6_2.csv) · [8,536 coefficients](research/jacobi/regions.csv) |
| Table 1 | Original timing measurements and the ten corresponding decisions | [Table](tables/table_1.csv) · [Records](research/jacobi/bench.txt) |
| Table 2 | Direct expansion and interpolation of the same rows of P | [Table](tables/table_2.csv) · [All 46 cases](research/comparison/benchmark.csv) · [Method](research/comparison/README.md) |

## Try a boundary case

~~~sh
python3 -B research/pineiro/pineiro.py --alpha=3/2,0,25/13 --beta=1/2,2/3,0 --row=3
~~~

The first zero in the band is in row 3, column 1. Replace 25/13 by 19/10 or 39/20 to see the entry become positive or negative. Indices start at zero.

T denotes the monic recurrence matrix and P its diagonal normalization. With unordered row exponents, P can be stochastic even when T has negative entries. The Piñeiro program reports both decisions and the inversion counts needed to distinguish them.

## Check the data independently

The [upper triangular calculation](research/dual/prueba_dual.py) reconstructs the recurrence in 458 systems. A [second elimination](research/moments/orden_beta.py) constructs the monic forms. The [Mellin tests](research/moments/mellin.py) compare the endpoint product and the single-row identity with moment elimination. The verification command runs all three.

The signs, determinants and polynomial coefficients use exact arithmetic. Large-index asymptotic comparisons and timings are numerical. To repeat the experiments in Tables 1 and 2, respectively, run

~~~sh
python3 -B research/bench.py
python3 -B -S research/comparison/compare.py --time > fresh.csv
~~~

Elapsed times depend on the machine. The default checks reproduce the decisions, verify both timing tables and recompute the medians and ratios for all 46 cases of the second experiment.
