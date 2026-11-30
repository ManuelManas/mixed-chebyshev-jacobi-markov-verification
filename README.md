# Verification of Markov Chains for Mixed-Type Chebyshev and Jacobi Systems

Manuel Mañas · Manuscript v21 · 30 November 2026

## Reproduce the full verification

Use Python 3.9 or later and its standard library. Extract the archive, open a terminal in the directory containing this README, and supply the TeX source from the dated v21 manuscript distribution.

```sh
python3 verify.py /path/to/Jacobi_Mixed_PBF_2026-11-30_v21.tex
```

The runner checks the source bytes against SHA-256 `3c7cd634a17a53e9ac23689b5c76d182b8d829e6e70f7ca9b1f3f315e30a8c83`. It places the source in a temporary directory, runs the 32 suites from v21, prints each suite’s result and removes the working files on exit. A successful run ends with `All 32 verification suites passed.` and exits with status zero. To keep the individual logs in a new directory, run

```sh
python3 verify.py /path/to/Jacobi_Mixed_PBF_2026-11-30_v21.tex --results v21-results
```

The programs check moments, finite blocks of transition matrices, bidiagonal factorizations, first-return formulas, and certificates. For Theorem 5.8 they independently generate monic polynomials and compare transition probabilities in finite examples. Appendix A.1 is checked against the tables in the supplied TeX source. The suite includes numerical checks alongside exact rational and polynomial identities.

On CPython 3.9.6, all 32 individual logs from a clean extraction matched the corresponding logs supplied with the v21 manuscript byte for byte.

## Verify the nine polynomial certificates independently

This command requires Python 3.8 or later and runs without the manuscript or additional packages.

```sh
python3 research/positividad_certificados.py
```

Each of the nine rows reports a polynomial identifier, its number of nonzero integer coefficients, the smallest nonzero coefficient and the polynomial value at the evaluation point specified in Appendix A.1. A strictly positive minimum certifies that all its nonzero coefficients are positive.

## Read and check Appendix A

Open `certificates/appendix_v21.pdf` to read Appendix A with its references to the v21 manuscript. The file `certificates/appendix_v21.tex` contains the complete appendix as it appears in the v21 TeX source. The two commands below read that TeX extract directly and require Python 3.9 or later.

```sh
python3 research/check_certificate_tables.py certificates/appendix_v21.tex
python3 research/positividad_verificar.py certificates/appendix_v21.tex
```

The first command compares the nine printed rows in Appendix A.1 with the regenerated coefficients. The second checks the four-weight rational-function identities in Appendix A.2, including the removable boundary value, and exercises the three-weight sign tests.
