"""Recompute the nonzero monomial coefficients in the three proofs.

Run with Python 3.9 or later from any directory. The default compares all
rows with the distributed CSV files. Use --write to regenerate the files.
Exponent columns give powers, including zero. Column offsets are column
indices minus row indices. Rational coefficients are in lowest terms.
"""
import argparse
import csv
from fractions import Fraction
import io
from pathlib import Path

import check_four_weight_polynomials as four
import check_regions
import local_rows
import positividad_certificados as three


def three_weights():
    """Expand the nine polynomials in the order used in the proof."""
    M, K = three.M, three.K
    cases = [
        (0, M+1+K, 2*M,   5, 1, (3122, 1, 13815)),
        (0, M+2+K, 2*M+3, 5, 1, (3300, 2, 7579278)),
        (0, 2+K,   1,     5, 1, (900, 3, 4538142)),
        (1, M+1+K, 2*M,   1, 5, (3140, 1, 42831)),
        (1, M+1+K, 2*M+1, 1, 5, (3280, 1, 124695)),
        (2, M+1+K, 2*M+2, 5, 1, (4680, 2, 3438855)),
        (2, M+1+K, 2*M+1, 5, 1, (4680, 2, 2571255)),
    ]

    def expand(label, poly, d, e, expected):
        poly = three.homogenize(three.homogenize(poly, 4, d), 5, e)
        # Each successive block of five bits stores one exponent.
        terms = sorted((tuple((power >> (5*i)) & 31 for i in range(6)), c)
                       for power, c in poly.items() if c)
        actual = (len(terms), min(c for _, c in terms),
                  sum(c for exps, c in terms if exps[:2] == (0, 0)))
        if actual != expected:
            raise ValueError((label, actual, expected))
        for exps, c in terms:
            yield (label, *exps, c)

    for index, (tag, R, m, d, e, expected) in enumerate(cases, 1):
        yield from expand(index, three.differences(tag, R, m), d, e, expected)
    yield from expand('II', three.automatic(2), 5, 5, (9625, 2, 89160240))
    yield from expand('III', three.automatic(3), 4, 4, (6875, 2, 1762520))


def four_weights():
    """Keep the original scale of each numerator in the variable G."""
    minima = iter(map(Fraction, (
        '51/25 163/10 117/20 4083/100 3199/100 '
        '43/10 189/25 1629/200 40809/1000').split()))
    for j in (2, 3):
        for n in range(j+1, 8):
            num, den = four.divided_difference(n, j)
            # Polynomial arithmetic may leave trailing zero slots.
            while num and num[-1] == 0:
                num.pop()
            expected = next(minima)
            if min(num) != expected or min(den) <= 0:
                raise ValueError((n, j, min(num), expected, min(den)))
            for degree, c in enumerate(num):
                if c:
                    yield n, j, degree, c.numerator, c.denominator


def regions():
    """Expand the entries whose positivity is proved by coefficients."""
    count = terms = 0
    for code, sigma, r, region in check_regions.regions():
        n, _ = region(0, 0)
        polys = local_rows._family_polynomials(region, sigma)
        for k, poly in enumerate(polys):
            if k == 0 and code != 'I':
                continue  # The outer subdiagonal has a separate sign proof.
            offset = k - min(3, n)
            count += 1
            if poly.get((0, 0), 0) <= 0:
                raise ValueError((code, sigma, r, offset, 'constant'))
            for (i, j), c in sorted(poly.items()):
                if c < 0:
                    raise ValueError((code, sigma, r, offset, i, j, c))
                if c:
                    terms += 1
                    yield code, sigma, r, offset, i, j, c
    if (count, terms) != (99, 8536):
        raise ValueError((count, terms))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true',
                        help='regenerate the three CSV files')
    args = parser.parse_args()
    folder = Path(__file__).resolve().parent.parent / 'tables'
    if args.write:
        folder.mkdir(exist_ok=True)
    for generate, header in (
            (three_weights, 'case M K a G U V coefficient'),
            (four_weights, 'N j G numerator denominator'),
            (regions, 'region sigma r column_offset u t coefficient')):
        path = folder / (generate.__name__ + '.csv')
        buf = io.StringIO(newline='')
        writer = csv.writer(buf, lineterminator='\n')
        writer.writerow(header.split())
        writer.writerows(generate())
        data = buf.getvalue()
        if args.write:
            path.write_bytes(data.encode('utf-8'))
        elif path.read_text(encoding='utf-8') != data:
            raise ValueError('Coefficient table differs: ' + str(path))
        print('Wrote' if args.write else 'Verified', path.name,
              data.count('\n') - 1, 'nonzero coefficients')


if __name__ == '__main__':
    main()
