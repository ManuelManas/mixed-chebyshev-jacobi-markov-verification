# Verifying the Jacobi results

Use Python 3.9 or later and its standard library. Run from this directory
or give the full path to run.py from any other directory.

~~~sh
python3 -B run.py
python3 -B run.py --verbose
python3 -B run.py --time
~~~

Each command checks the same 16 groups of results. An unsuccessful check
sets a nonzero exit status. Keep assertions enabled. The verbose option prints
the details. The timing option also repeats the auxiliary bidiagonal experiment.
For Table 1 use [the direct row comparison](../comparison/README.md).

## Computing a row or deciding positivity

The row and column indices start at zero. In local_rows.py, the row lists
are a and b. The column exponents alpha may be in any order. For q ≥ 2
both row lists increase strictly, a₁ > −1, each aᵢ ≤ bᵢ and no aᵢ − bⱼ
is a positive integer. For q = 1 the row condition is b₁ − a₁ > −1.
In both cases each αᵢ + a₁ must exceed −1 and the column exponents must be
distinct modulo one. [The Piñeiro program](../pineiro/README.md) allows
arbitrary row order for Piñeiro weights.

~~~python
from local_rows import row, decide

data = ((0, "3/2", "11/6"), (0, 2, "5/2"), ("1/2", 0))
first, entries = row(*data, 0)
cutoff, samples, first_occurrence = decide(*data)
assert first == 0 and entries[2] == 0
assert (cutoff, samples, first_occurrence) == (4, 4, {0: (0, 2)})
~~~

Inputs are integers, fractions or rational strings. Row values are fractions.
The dictionary reports the first negative entry (key −1) and the first zero
(key 0) in the band, when present. Positions refer to P, the normalized matrix.
The scan in finite_band.py computes the recurrence T directly for two or more
row weights. The two tests agree on nonnegativity in their common domain.

## Checks and data

- **Entries and signs.** The row and interval algorithms are compared with
  elimination of moment matrices, with a product of bidiagonal matrices
  and with beta moments in the single-weight case. The checks include exact
  zeros and perturbations of either sign. audit_rows.py compares the
  endpoint product with the sum of coefficients in the monic forms.
- **Minors and factors.** check_exact_region.py compares the negative initial
  minor of order 50 with the result from menor_inicial.py by direct elimination.
  audit_positivity.py checks connection matrices up to order five and the
  effect of permuting column exponents. check_connection.py tests the
  prescribed and Newton factors. shifted_minors.py tests shifted moments.
- **Boundedness.** boundedness.py and acotacion_independiente.py use exact
  identities for small orders and numerical comparisons for large orders.
  The latter illustrate the asymptotic statements.
- **Lima and return laws.** The checks compare polynomials obtained by
  orthogonality, the constant recurrence and the hypergeometric coefficients.
  The first 2r return probabilities determine the tested rational quotients.
  check_binomial.py compares the direct rows, the stochastic factors and
  Vandermonde's formula. audit_returns.py checks renewal identities,
  Fuss–Catalan numbers and examples in all three recurrence regimes.
- **The negative entry in the final row.** check_regions.py verifies the
  99 polynomials in the proof, with 8,536 positive monomial coefficients
  and no negative coefficients. It checks every row of regions.csv.
  I denotes the first three rows, A denotes H > 2t, and B denotes the
  remaining cases with H = 2t. The field sigma is six times the third
  exponent. The column offset is the column index minus the row index.
  The fields u and t are the powers in each monomial.
- **Auxiliary bidiagonal scan.** check_benchmark.py checks the records
  in bench.txt and recomputes the cutoffs, sample counts and signs.
  The entry NA marks a scan omitted from the experiment. bench.py prints
  the median of three fresh calls per method and case. Timings depend on
  the machine and Python version.

The programs run offline. The mathematical arguments in the paper establish
the infinite-band and limiting assertions.
