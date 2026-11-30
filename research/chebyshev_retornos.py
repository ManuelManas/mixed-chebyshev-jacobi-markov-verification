#!/usr/bin/env python3
"""Verify section 3 for p=1, q=2 and P(z)=(1+z)(1+2z)(1+5z).

The jump weights for increments -1, 0, 1, 2 are 10, 17, 8, 1.
The first descent to each lower level decomposes nonnegative excursions,
with t marking the length, into E=1+17*t*E+80*t**2*E**2+100*t**3*E**3.
Putting W=t*E gives W=t*phi(W), phi=(1+2*W)(1+5*W)(1+10*W).
This yields the exact coefficients by Lagrange inversion, independently
of the root resolvent and endpoint density.

The solution from W(0)=0 reaches W=1/10 at t=1/36. Its square-root
coefficient is -sqrt(2*phi/phi'')=-3/(5*sqrt(11)). The critical value
of E is 18/5. Thus the n**(-3/2) constants for the normalized E and
F=1-1/E are 54/(5*sqrt(11*pi)) and 5/(6*sqrt(11*pi)), respectively.

Run with Python 3 and the standard library. All finite-path and integer
coefficient checks are exact. Only the displayed ratios and constants
use floating point.
"""

from fractions import Fraction
from math import pi, sqrt


JUMP_WEIGHTS = {-1: 10, 0: 17, 1: 8, 2: 1}
PHI = (1, 17, 80, 100)


def phi_power_coefficients(power, last):
    """Coefficients of phi(w)**power up to w**last via logarithmic differentiation."""
    coefficients = [1]
    for k in range(1, last + 1):
        numerator = sum(
            ((power + 1) * s - k) * PHI[s] * coefficients[k - s]
            for s in range(1, min(3, k) + 1)
        )
        coefficient, remainder = divmod(numerator, k)
        assert remainder == 0
        coefficients.append(coefficient)
    return coefficients


def raw_excursions_and_arches(n):
    """Total path weights for returns and first positive returns at step n."""
    if n == 0:
        return 1, 0
    excursions, remainder = divmod(phi_power_coefficients(n + 1, n)[n], n + 1)
    assert remainder == 0
    if n == 1:
        return excursions, 17
    # F=t*(17+80*W+100*W**2); apply Lagrange inversion to W and W**2.
    coefficients = phi_power_coefficients(n - 1, n - 2)
    numerator = 80 * coefficients[n - 2]
    if n >= 3:
        numerator += 200 * coefficients[n - 3]
    arches, remainder = divmod(numerator, n - 1)
    assert remainder == 0
    return excursions, arches


def kernel(r):
    weights = {step: weight * r ** (-step) for step, weight in JUMP_WEIGHTS.items()}
    total = sum(weights.values())
    return {step: value / total for step, value in weights.items()}, total


def direct_probabilities(probabilities, steps, first_return):
    """Propagate the actual killed walk, removing intermediate visits for arches."""
    states = {0: Fraction(1)}
    at_zero = [Fraction(0 if first_return else 1)]
    for _ in range(steps):
        following = {}
        for state, mass in states.items():
            for jump, probability in probabilities.items():
                target = state + jump
                if target >= 0:
                    following[target] = following.get(target, 0) + mass * probability
        at_zero.append(following.get(0, 0))
        if first_return:
            following.pop(0, None)
        states = following
    return at_zero


def verify_tilts():
    cases = (
        (Fraction(1, 2), Fraction(7, 6), Fraction(19, 42)),
        (Fraction(1), Fraction(1), Fraction(0)),
        (Fraction(2), Fraction(55, 48), Fraction(-62, 165)),
    )
    last = 18
    print("r      drift       a(r)/36    exact check through n")
    for r, ratio, expected_drift in cases:
        probabilities, total = kernel(r)
        drift = sum(jump * value for jump, value in probabilities.items())
        assert drift == expected_drift and total / 36 == ratio
        returns = direct_probabilities(probabilities, last, first_return=False)
        first = direct_probabilities(probabilities, last, first_return=True)
        for n in range(last + 1):
            excursion, arch = raw_excursions_and_arches(n)
            assert returns[n] == excursion / total**n
            assert first[n] == arch / total**n
        print(f"{str(r):<6} {str(drift):<11} {str(ratio):<10} {last}")


def show_asymptotic_ratios():
    critical_root = Fraction(1, 10)
    phi = sum(value * critical_root**k for k, value in enumerate(PHI))
    phi_prime = sum(k * PHI[k] * critical_root ** (k - 1) for k in range(1, 4))
    phi_second = 2 * PHI[2] + 6 * PHI[3] * critical_root
    assert phi == critical_root * phi_prime and critical_root / phi == Fraction(1, 36)
    assert 2 * phi / phi_second == Fraction(9, 275)
    assert phi == Fraction(18, 5)
    return_constant = 54 / (5 * sqrt(11 * pi))
    first_constant = 5 / (6 * sqrt(11 * pi))
    print(f"C_ret = {return_constant:.12f}, C_first = {first_constant:.12f}")
    print("n      n^(3/2)*R^n*u_n/C_ret    n^(3/2)*R^n*f_n/C_first")
    for n in (10, 50, 100, 500, 1000, 5000):
        excursions, arches = raw_excursions_and_arches(n)
        scaled_return = n**1.5 * (excursions / 36**n)
        scaled_first = n**1.5 * (arches / 36**n)
        print(f"{n:<6} {scaled_return / return_constant:>18.12f}"
              f" {scaled_first / first_constant:>25.12f}")


if __name__ == "__main__":
    verify_tilts()
    show_asymptotic_ratios()
