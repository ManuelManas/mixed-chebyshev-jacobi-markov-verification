# Exact tests for Markov Chains for Mixed-Type Chebyshev and Jacobi Systems

Manuel Mañas · Verification release v27 · 19 December 2026

Theorem 4.29 determines the signs of the entries in every sufficiently large row of the Jacobi recurrence. Corollary 5.5 characterizes when normalization at the right endpoint gives an irreducible, aperiodic Markov chain. The code evaluates the finite test using exact rational arithmetic.

## Reproduce the calculations

Use Python 3.9 or later and its standard library. Run the commands from the directory containing this file, with assertions enabled. All the inputs are given explicitly or generated from a fixed seed. No external data or network access is needed.

~~~sh
python3 research/finite_band.py
python3 research/finite_band.py --check
python3 research/near_resonance.py
python3 research/test_signs.py
python3 research/check_eventual.py
~~~

- `finite_band.py` reproduces the four examples. The option `--check` compares the bidiagonal calculation with independent fraction-free elimination on the moment matrix. It checks 8,082 active entries in 94 distinct systems, including 3,477 before the cutoff and 4,605 in the next three cycles. It also checks the endpoint-normalized rows against independent elimination for every admissible chain in that sample.
- `near_resonance.py` compares the Cauchy pivot formula with both algorithms on either side of a repeated column node. At the two inputs separated from 1 by 2⁻⁴⁸ the signs differ, although both magnitudes are below 10⁻¹⁵. The repeated node itself is rejected.
- `test_signs.py` checks (91) and (106) directly from two blocks of rational moments, including cases with common parameters and unsorted column exponents. The reference run covers 15,625 entries at and beyond the cutoff in 412 trials.
- `check_eventual.py` uses triangular factorization of the moment matrix to compute the recurrence and its endpoint vector. It is an additional check of 2,916 entries in 42 cases.

The test sets overlap. The [expected outputs](expected-v27/) were generated with CPython 3.12. The finite computations illustrate the statements. The argument for all subsequent rows is the sign formula in Theorem 4.29.

## Test a choice of parameters

From the same directory, use Python with exact rational inputs. Use strings for fractions, as in this example from the paper.

~~~python
from research.finite_band import decide, active_rows

a = (0, "31/20", "8/5")
b = ("1/2", 2, 3)
alpha = ("-1/6", "1/6")

cutoff, signs, positive, nonnegative = decide(a, b, alpha)
assert (cutoff, signs, positive, nonnegative) == (4, (1, 1, 1), True, True)
for first_column, entries in active_rows(a, b, alpha, cutoff):
    print(first_column, min(entries))
~~~

The two booleans describe strict positivity and nonnegativity on the entire structural band. Each generated row gives its first active column and the contiguous active entries. For fixed bandwidth, computing the initial rows by bidiagonal multiplication requires a number of field operations linear in the cutoff. The bit lengths of the rationals may grow. The dense elimination used by `--check` is separate from this cost.

## A vanishing transition in Corollary 5.5

The three cases below have the same cutoff and the same periodic signs. As the third row parameter passes through 11/6, the recurrence entry `T[0,2]` changes sign. At equality the band is nonnegative, the chain is irreducible and aperiodic, and the jump has probability zero.

~~~python
from fractions import Fraction as Q
from research.finite_band import decide, transition_rows

b = (0, 2, "5/2")
alpha = ("1/2", 0)
for t in ("109/60", "11/6", "37/20"):
    a = (0, "3/2", t)
    print(t, decide(a, b, alpha))

a = (0, "3/2", "11/6")
first, row = next(transition_rows(a, b, alpha))
assert first == 0 and row == (Q(3, 7), Q(23, 42), Q(0), Q(1, 42))
~~~

| Third parameter | Strictly positive band | Nonnegative band | Markov chain |
| --- | --- | --- | --- |
| 109/60 | Yes | Yes | Yes |
| 11/6 | No | Yes | Yes |
| 37/20 | No | No | No |

`transition_rows(a, b, alpha, n)` yields the first `n` rows as pairs containing the first column and the exact probabilities. If `n` is omitted, the cutoff is used. It checks the infinite-band criterion before returning any row, even when fewer rows are requested. Invalid chains raise `ValueError`.

The endpoint formula in Proposition 5.2 gives `h[N] = d[N] * (zeta[N] + B[N]) * Y[N]`, where `d` is periodic. The same products give the probabilities `T[i,j] * h[j] / h[i]`. For fixed bandwidth, computing the requested rows and checking the criterion takes a number of field operations linear in the larger of the cutoff and the requested row count.

## Verification history

This version removes a repeated parameter set from v26 and adds the three cases above. The [v26 release](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/tag/v26) is preserved.

The [v23 release](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/tag/v23) continues to provide the three- and four-weight polynomial certificates for Theorem 4.23 and Proposition 4.26.

[Download the v27 programs and reference output](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/download/v27/Verificacion_Jacobi_Mixed_PBF_2026-12-19_v27.zip).

## Read the certificates

Certificate A.1 gives the nine polynomial expansions used in the three-weight classification (Theorem 4.23, manuscript v23, pp. 32–33). Certificate A.2 gives the nine rational-function identities for the four-weight example (Proposition 4.26, manuscript v23, p. 34). [Certificate A.1, pp. 1–2](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/download/v23/Certificados_Jacobi_Mixed_PBF_2026-12-01_v23.pdf#page=1) · [Certificate A.2, pp. 2–3](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/download/v23/Certificados_Jacobi_Mixed_PBF_2026-12-01_v23.pdf#page=2)

The TeX tables and programs can be run together after extracting the [verification ZIP](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/download/v23/Verificacion_Jacobi_Mixed_PBF_2026-12-01_v23.zip). The typeset certificates are also available [in the repository](certificates/appendix_v23.pdf), with their [TeX source](certificates/appendix_v23.tex).

## Reproduce the certificates

Use Python 3.9 or later and its standard library. Run these four commands from the directory containing this README.

~~~sh
python3 research/check_certificate_tables.py certificates/appendix_v23.tex
python3 research/positividad_verificar.py certificates/appendix_v23.tex
python3 research/check_four_weight_polynomials.py certificates/appendix_v23.tex
python3 research/check_certificate_mutations.py certificates/appendix_v23.tex
~~~

1. The first command expands each multivariate polynomial in A.1 over the integers and checks the tabulated number of nonzero coefficients, their minimum and the boundary evaluation.
2. The second checks each A.2 formula at 31 distinct rational values of the parameter and compares the recurrence entries with direct beta-moment elimination. It checks the removable boundary separately. Each printed numerator coefficient, prefactor and denominator shift must be strictly positive.
3. The third constructs the nine divided differences independently from the four labelled exponents and cross-multiplies both sides over the exact polynomial ring in the parameter. All 65 printed numerator coefficients are positive, with least value 31875.
4. The regression command runs both A.2 programs end to end on the original certificate and on five altered copies. The alterations change 43736 to −43736 or to 43737, reverse a denominator shift or prefactor, or duplicate a polynomial index. Both programs must accept the original and reject every alteration.

## Correspondence with the v21 release

In the v21 supplement, (85)–(86) identify the three functions Q₀, Q₁ and Q₂. In v23 they are the three unnumbered formulas immediately before Theorem 4.23 on p. 32. The function for the four-weight divided differences was (89) in v21 and is (84) on p. 33 in v23. The four-weight finite criterion is Theorem 4.25. The coefficient rule numbered (131) in the earlier supplement is (A.1) in this supplement. The coefficient and denominator tables agree in both releases. [Original v21 release](https://github.com/ManuelManas/mixed-chebyshev-jacobi-markov-verification/releases/tag/v21)

## Historical 32-suite runner for the v21 manuscript

Readers with the dated v21 manuscript source can also run the broader collection of checks on that source.

~~~sh
python3 verify.py /path/to/Jacobi_Mixed_PBF_2026-11-30_v21.tex
~~~

The historical runner checks the source SHA-256, 3c7cd634a17a53e9ac23689b5c76d182b8d829e6e70f7ca9b1f3f315e30a8c83, and reports the 32 individual results. The four commands above reproduce the certificates cited by v23 using only files supplied in this release.
