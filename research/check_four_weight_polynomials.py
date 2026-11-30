"""Check all nine four-weight certificate identities by cross multiplication over Q[G]."""
from fractions import Fraction
from math import prod
from pathlib import Path
import re
import sys


ALPHA = tuple(map(Fraction, ("2/5", "-4/5", "3/5", "-7/10")))
EXPECTED_ROWS = {(n, 2) for n in range(3, 8)} | {(n, 3) for n in range(4, 8)}


def integers(text):
    plain = re.sub(r"\s+", "", text.replace(r"\\", "").replace(r"\quad", "").replace("&", ""))
    parts = plain.split(",")
    if any(re.fullmatch(r"[+-]?\d+", part) is None for part in parts):
        raise ValueError(f"invalid integer vector: {text!r}")
    return list(map(int, parts))


def read_tables(tex):
    section = tex.split("The positive constants and denominator data are", 1)[1]
    coefficients = {}
    for match in re.finditer(r"P_\{(\d+),(\d+)\}:.*?\((.*?)\)", section, re.S):
        key = (int(match[1]), int(match[2]))
        if key in coefficients:
            raise ValueError(f"duplicate polynomial for {key}")
        coefficients[key] = integers(match[3])
    constants = {}
    for match in re.finditer(r"\((\d+),(\d+)\)&([+-]?\d+/\d+)&([\d,+-]+)", section):
        key = (int(match[1]), int(match[2]))
        if key in constants:
            raise ValueError(f"duplicate denominator for {key}")
        constants[key] = Fraction(match[3]), [Fraction(c, 10) for c in integers(match[4])]
    if coefficients.keys() != EXPECTED_ROWS or constants.keys() != EXPECTED_ROWS:
        raise ValueError("the table does not contain exactly the expected nine rows")
    return coefficients, constants


# A polynomial is represented by its coefficients in ascending powers of G.
def multiply(first, second):
    result = [Fraction(0)] * (len(first) + len(second) - 1)
    for i, a in enumerate(first):
        for j, b in enumerate(second):
            result[i + j] += a * b
    return result


def add(first, second):
    result = [Fraction(0)] * max(len(first), len(second))
    for i, value in enumerate(first):
        result[i] += value
    for i, value in enumerate(second):
        result[i] += value
    return result


def product_of_linear_factors(shifts):
    result = [Fraction(1)]
    for shift in shifts:
        result = multiply(result, [shift, 1])
    return result


def divided_difference(n, j):
    """Construct the divided difference of F at the labelled nodes over Q(G)."""
    block, k = divmod(n, 4)
    # The extended exponent at i is alpha[(i-1) mod 4] + floor((i-1)/4).
    nodes = [ALPHA[(i-1) % 4] + (i-1) // 4 for i in range(k+1, k+6-j)]
    numerator, denominator = [Fraction(0)], [Fraction(1)]
    for index, z in enumerate(nodes):
        value = (z+block) * prod(z - exponent + block for exponent in ALPHA)
        if value == 0:
            continue
        weight = prod(z - other for i, other in enumerate(nodes) if i != index)
        shifts = [z-1+5*block+k-j+h for h in range(j+2)]
        term_denominator = product_of_linear_factors(shifts)
        numerator = add(multiply(numerator, term_denominator), multiply([value/weight], denominator))
        denominator = multiply(denominator, term_denominator)
    return numerator, denominator


def residual(n, j, coefficients, constant, shifts):
    left_num, left_den = divided_difference(n, j)
    right_den = product_of_linear_factors(shifts)
    return add(multiply(left_num, right_den), multiply(left_den, [-constant*c for c in coefficients]))


def check_certificates(tex):
    coefficients, data = read_tables(tex)
    for key in sorted(EXPECTED_ROWS):
        constant, shifts = data[key]
        if constant <= 0 or min(shifts) <= 0 or min(coefficients[key]) <= 0:
            raise ValueError(f"a sign test failed for {key}")
        if any(residual(*key, coefficients[key], constant, shifts)):
            raise ValueError(f"cross-multiplication failed for {key}")
        print(f"{key}: exact identity, positive coefficients, constant and shifts")
    values = [value for row in coefficients.values() for value in row]
    print(f"{len(values)} numerator coefficients, minimum {min(values)}")



if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: python3 check_four_weight_polynomials.py certificate.tex")
    check_certificates(Path(sys.argv[1]).read_text(encoding="utf-8"))
