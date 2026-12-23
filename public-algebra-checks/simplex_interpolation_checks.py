"""Exact checks for the rational simplex derivative-interpolation lemma.

These finite examples compare the explicit cardinal formula with direct
monomial derivatives. They supplement, rather than replace, the proof.
Only the Python standard library is required.
"""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import factorial, prod


def simplex(degree, dimension):
    if dimension == 1:
        return [(degree,)]
    return [(j,) + rest for j in range(degree + 1)
            for rest in simplex(degree - j, dimension - 1)]


def cardinal_numerator(ell, v):
    q = len(v)
    polynomial = {(0,) * q: 1}
    for i, count in enumerate(v):
        for j in range(count):
            factor = [ell * int(i == a) - j for a in range(q)]
            result = {}
            for exponent, coefficient in polynomial.items():
                for a, scalar in enumerate(factor):
                    if scalar:
                        target = list(exponent)
                        target[a] += 1
                        target = tuple(target)
                        result[target] = result.get(target, 0) + coefficient * scalar
            polynomial = {e: c for e, c in result.items() if c}
    return polynomial


def monomial_value(exponent, point):
    return prod(x ** e for x, e in zip(point, exponent))


def derivative_at_e1(exponent, a, b):
    remaining = list(exponent)
    coefficient = remaining[a]
    remaining[a] -= 1
    coefficient *= remaining[b]
    remaining[b] -= 1
    if min(remaining) < 0 or any(remaining[1:]):
        return 0
    return coefficient


def check(ell, q):
    grid = simplex(ell, q)
    denominator = ell ** ell * factorial(ell)
    bound = ell ** 2 * (12 * ell) ** ell
    polynomials = [cardinal_numerator(ell, v) for v in grid]
    local_denominators = [ell ** ell * prod(factorial(a) for a in v)
                          for v in grid]
    evaluation = [[monomial_value(exponent, node) for node in grid]
                  for exponent in grid]
    for v, polynomial, local_d in zip(grid, polynomials, local_denominators):
        for node in grid:
            actual = sum(c * monomial_value(e, node) for e, c in polynomial.items())
            assert actual == local_d * int(v == node), (ell, q, v, node)
        assert sum(abs(c) for c in polynomial.values()) <= (4 * ell) ** ell
    max_bits = 0
    for a, b in combinations_with_replacement(range(q), 2):
        weights = [
            Fraction(sum(c * derivative_at_e1(e, a, b) for e, c in poly.items()),
                     local_d)
            for poly, local_d in zip(polynomials, local_denominators)
        ]
        cleared = [denominator * coefficient for coefficient in weights]
        assert all(c.denominator == 1 and abs(c) <= bound for c in cleared)
        max_bits = max(max_bits, *(abs(c.numerator).bit_length() for c in cleared))
        # Every homogeneous monomial is checked, so these finite tests cover
        # all degree-ell polynomials at each tested ell and q.
        for exponent, values in zip(grid, evaluation):
            reconstructed = sum(c * value for c, value in zip(cleared, values))
            assert reconstructed == denominator * derivative_at_e1(exponent, a, b)
    return len(grid), max_bits


def main():
    for ell in (*range(2, 9), 13):
        results = [check(ell, q) for q in (1, 2, 3)]
        print(f"ell={ell}: dimensions 1,2,3 passed; max nodes={results[-1][0]}, "
              f"max cleared coefficient bits={max(bits for _, bits in results)}")


if __name__ == "__main__":
    main()
