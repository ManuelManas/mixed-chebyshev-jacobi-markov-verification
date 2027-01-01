"""Cross-check recorded benchmarks, row indices and boundary formulas."""
from pathlib import Path
from fractions import Fraction as Q
import csv
import local_rows as lr
root=Path(__file__).resolve().parent
from sample_data import read_values
s=read_values()
rows=list(csv.DictReader((root/'bench.txt').read_text().splitlines()[2:]))
assert len(rows)==10
tex=(root.parent/"tables/Tables.tex").read_text(encoding="utf-8")
for k in (2,3,6,18,60):
    fields=[r'\(10^{'+str(k)+r'}\)']
    for x in (Q(0),-Q(1,2)):
        a,=[e for e in rows if int(e['H'])==10**k and Q(e['alpha_3'])==x]
        N,samples,found=lr.decide(*lr._family(10**k,x))
        assert N==int(a['cutoff']) and samples==int(a['samples'])==99
        assert tuple(map(str,found.get(-1,('NA','NA'))))==(a['negative_row'],a['negative_column'])
        row=[fields[0],r"\("+str(x)+r"\)",r"\(B+6\)" if x else r"\(B+3\)","99",
             a['scan_ms'].replace("NA","---"),a["interval_ms"],r"\((B+5,B+2)\)" if x else "None"]
        assert ' & '.join(row)+r'\\' in tex
        fields.extend([a['scan_ms'].replace("NA","---"),a["interval_ms"]])
    assert ' & '.join(fields)+r'\\' in s
print("Benchmark table matches the recorded measurements, recomputed cutoffs and witnesses.")
for t in (Q(109,60),Q(11,6),Q(37,20),Q(11,6)-Q(1,2**60),Q(11,6)+Q(1,2**60)):
    data=((0,Q(3,2),t),(0,2,Q(5,2)),(Q(1,2),0))
    u=(3+2*t)/5
    assert lr.row(*data,0)[1][2]==(11-6*t)/28==Q(5,7)*(u/4+1-u)
print("Five three-stage boundary values verified exactly.")
