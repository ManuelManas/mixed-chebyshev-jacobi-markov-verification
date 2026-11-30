# Verification of Markov Chains for Mixed-Type Chebyshev and Jacobi Systems

Manuel Mañas · Verification release v23 · 1 December 2026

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
