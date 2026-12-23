"""Exact finite-set projection Schwartz--Zippel regression checks.

No independent-coordinate hypothesis is imposed on a sampled support S.
For the lexicographically leading exponent a of a nonzero polynomial P,
the checked bound is
    |{x in S: P(x)=0}| <= sum_i a_i |pi_i S|.
The finite checks supplement the induction proof; they do not prove a
sampler success probability.  Python standard library only.
"""

from fractions import Fraction
from itertools import product
from random import Random


def monomials(dimension, degree):
    return sorted(e for e in product(range(degree+1), repeat=dimension)
                  if sum(e) <= degree)


def projection_sizes(points, dimension):
    return tuple(len({x[:i]+x[i+1:] for x in points})
                 for i in range(dimension))


def evaluate(poly, point, modulus=None):
    answer = sum(c * product_value(x**e for x, e in zip(point, exponent))
                 for exponent, c in poly.items())
    return answer if modulus is None else answer % modulus


def product_value(values):
    answer = 1
    for value in values:
        answer *= value
    return answer


def verify(poly, support, modulus=None):
    assert poly
    a = max(poly)
    sizes = projection_sizes(support, len(a))
    zero_count = sum(evaluate(poly, x, modulus) == 0 for x in support)
    assert zero_count <= sum(e*t for e, t in zip(a, sizes)), (poly, support)
    degree = max(map(sum, poly))
    assert zero_count <= degree * max(sizes, default=0)


def exhaustive(modulus, dimension, degree):
    """Enumerate every support and every nonzero coefficient vector."""
    points = list(product(range(modulus), repeat=dimension))
    exponents = monomials(dimension, degree)
    supports = []
    for bits in range(1 << len(points)):
        chosen = [x for j, x in enumerate(points) if bits >> j & 1]
        supports.append((bits, projection_sizes(chosen, dimension)))
    monomial_values = [[product_value(x**e for x, e in zip(point, exponent))
                        % modulus for exponent in exponents]
                       for point in points]
    checks = 0
    for coefficients in product(range(modulus), repeat=len(exponents)):
        nonzero = [j for j, c in enumerate(coefficients) if c]
        if not nonzero:
            continue
        leading = exponents[nonzero[-1]]
        zeros = sum((1 << j) for j, values in enumerate(monomial_values)
                    if sum(coefficients[k] * values[k] for k in nonzero)
                    % modulus == 0)
        for bits, sizes in supports:
            count = bin(zeros & bits).count("1")
            assert count <= sum(a*t for a, t in zip(leading, sizes))
            checks += 1
    return checks


def inverse_and_det(matrix):
    n = len(matrix)
    augmented = [[Fraction(v) for v in row] +
                 [Fraction(i == j) for j in range(n)]
                 for i, row in enumerate(matrix)]
    determinant = Fraction(1)
    for j in range(n):
        pivot = next(i for i in range(j, n) if augmented[i][j])
        if pivot != j:
            augmented[j], augmented[pivot] = augmented[pivot], augmented[j]
            determinant = -determinant
        value = augmented[j][j]
        determinant *= value
        augmented[j] = [v/value for v in augmented[j]]
        for i in range(n):
            if i != j:
                value = augmented[i][j]
                augmented[i] = [a-value*b
                                for a, b in zip(augmented[i], augmented[j])]
    return [row[n:] for row in augmented], determinant


def lattice_support(matrix):
    inverse, determinant = inverse_and_det(matrix)
    lower = [sum(min(0, v) for v in row) for row in matrix]
    upper = [sum(max(0, v) for v in row) for row in matrix]
    support = []
    for point in product(*(range(lo, hi+1) for lo, hi in zip(lower, upper))):
        coordinates = [sum(v*x for v, x in zip(row, point)) for row in inverse]
        if all(0 <= x < 1 for x in coordinates):
            support.append(point)
    assert len(support) == abs(determinant)
    return support


def geometric_checks(rng):
    checks = 0
    for dimension, scale, repeats, modulus in ((2, 2, 8, 11), (3, 2, 5, 13)):
        alpha = Fraction(1, scale) * (1+Fraction(1, scale))**(dimension-1)
        for unused in range(repeats):
            matrix = [[dimension*scale+1 if i == j else rng.choice((-1, 0, 1))
                       for j in range(dimension)] for i in range(dimension)]
            support = lattice_support(matrix)
            sizes = projection_sizes(support, dimension)
            assert all(Fraction(v, len(support)) <= alpha for v in sizes)
            reduced = [tuple(x % modulus for x in point) for point in support]
            assert len(set(reduced)) == len(support)
            assert projection_sizes(reduced, dimension) == sizes
            # Reduction is coordinatewise injective because the entire
            # coordinate range has width < 2*n*T < p.
            assert modulus > 2*dimension*scale
            checks += 1
    return checks


def random_and_boundary_checks(rng):
    checks = 0
    for modulus, dimension, degree, repeats in ((5, 3, 6, 120), (7, 4, 5, 80)):
        points = list(product(range(modulus), repeat=dimension))
        exponents = monomials(dimension, degree)
        for unused in range(repeats):
            support = rng.sample(points, rng.randrange(min(70, len(points))+1))
            selected = rng.sample(exponents, rng.randrange(1, min(15, len(exponents))+1))
            poly = {e: rng.randrange(1, modulus) for e in selected}
            verify(poly, support, modulus)
            checks += 1
    # Formal polynomials need not induce nonzero functions over F_p.
    for modulus in (2, 3, 5):
        for dimension in (1, 2, 3):
            exponent = (modulus,) + (0,)*(dimension-1)
            linear = (1,) + (0,)*(dimension-1)
            support = list(product(range(modulus), repeat=dimension))
            verify({exponent: 1, linear: modulus-1}, support, modulus)
            checks += 1
    # Degenerate projection fibers, empty supports, constants, and Q.
    for dimension in (1, 2, 3):
        points = list(product(range(-2, 3), repeat=dimension))
        for unused in range(30):
            support = rng.sample(points, rng.randrange(min(40, len(points))+1))
            exponents = monomials(dimension, 4)
            poly = {e: rng.choice((-3, -2, -1, 1, 2, 3))
                    for e in rng.sample(exponents, rng.randrange(1, min(8, len(exponents))+1))}
            verify(poly, support)
            checks += 1
        verify({(0,)*dimension: 1}, [], None)
        checks += 1
    # Product supports retain precisely the projection ratios of each factor.
    left = [(0, 0), (1, 1), (1, 2), (4, 1)]
    right = [(0, 0, 1), (0, 1, 1), (2, 3, 0)]
    combined = [a+b for a in left for b in right]
    ratios = [Fraction(v, len(combined)) for v in projection_sizes(combined, 5)]
    expected = ([Fraction(v, len(left)) for v in projection_sizes(left, 2)] +
                [Fraction(v, len(right)) for v in projection_sizes(right, 3)])
    assert ratios == expected
    return checks+1


if __name__ == "__main__":
    rng = Random(20261023)
    counts = [exhaustive(*parameters)
              for parameters in ((2, 2, 3), (3, 2, 2), (2, 3, 2))]
    geometric = geometric_checks(rng)
    other = random_and_boundary_checks(rng)
    print("Finite-set projection bound: exhaustive polynomial/support pairs", counts,
          "total", sum(counts))
    print("Parallelepiped and reduction checks:", geometric)
    print("Random, boundary, and product-support checks:", other)
    print("All exact projection Schwartz--Zippel checks passed.")
