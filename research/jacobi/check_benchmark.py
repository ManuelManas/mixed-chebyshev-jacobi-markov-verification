"""Compare archived timings with the printed table and recompute every witness."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import local_rows as lr

# H = 10^k. For each of x = 0 and x = -1/2, scan and interval times in ms.
# NA means the scan was not run. Hardware-dependent timings are not assertions
# about the speed of new executions. Run bench.py to measure this machine.
TABLE = {
    2: ("35.484", "9.200", "36.327", "9.154"),
    3: ("4808.655", "9.766", "4893.560", "9.891"),
    6: ("NA", "12.107", "NA", "12.457"),
    18: ("NA", "23.878", "NA", "24.568"),
    60: ("NA", "150.949", "NA", "154.885"),
}
archive = Path(__file__).with_name("bench.txt").read_text(encoding="utf-8")
rows = list(csv.DictReader(archive.splitlines()[2:]))
assert len(rows) == 2*len(TABLE)
for k, expected in TABLE.items():
    measurements = []
    H = 10**k
    for x in (Q(0), -Q(1,2)):
        record, = (r for r in rows if int(r["H"]) == H and Q(r["alpha_3"]) == x)
        N, samples, found = lr.decide(*lr._family(H, x))
        assert N == int(record["cutoff"]) == 3*H+(6 if x else 3)
        assert samples == int(record["samples"]) == 99
        assert found == ({-1: (3*H+5,3*H+2)} if x else {})
        witness = tuple(map(str, found.get(-1, ("NA", "NA"))))
        assert witness == (record["negative_row"], record["negative_column"])
        measurements.extend((record["scan_ms"], record["interval_ms"]))
    assert tuple(measurements) == expected
print("Archived times, 10 cutoffs, sample counts and negative entries verified.")
