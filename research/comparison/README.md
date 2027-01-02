# Direct row expansion and the interval algorithm

Run these commands in this directory with Python 3.9 or later. Both use
the standard library and the adjacent `../jacobi/local_rows.py` module.

```sh
python3 -B -S compare.py
python3 -B -S compare.py --time > fresh.csv
```

The first command checks all 46 records of `benchmark.csv` without writing
files. The second runs the timing experiment again and writes CSV to standard
output. Only the exact results and row counts should agree across machines.

Both methods validate the parameters once per call and use the same exact
rational row expansion for the normalized matrix `P`. Each finds the first
negative entry and the first zero inside the band, in row order and then
column order. The `witnesses` field maps each sign to a pair of indices
starting at zero. An absent key means that the sign never occurs. The direct
method expands every row before the positivity cutoff. The interval method
samples rows for interpolation and recovers signs using finite differences.
Its row count excludes polynomial evaluations. The timings include them.

The parameters are `p = 3`, `a[j] = (j-1)/q`, `b[j] = jH` for `1 <= j <= q`,
and `alpha = (H+1/3, H+2/3, x)` with `x = 0` or `-1/2`. The cases with
`q = 1` and `q = 3` extend the numerical comparison beyond the family
proved in the paper for `q = 2`.

The recorded run used CPython 3.12.14 on Darwin 27.2.0, arm64. Each method
ran once before timing at `q = 2, H = 50, x = 0`. The order of the two calls
alternated between repetitions, starting with the direct method. The clock
covered only the call. Each method ran seven times for `H <= 100` and five
times for `H = 1000`. In `timings_ms` the first list contains the direct
times and the second the interval times. The next-to-last column gives the
ratio of the two unrounded medians (direct divided by interval). Table 1 reports five of these cases.
The auxiliary comparison using bidiagonal factors was timed separately.
