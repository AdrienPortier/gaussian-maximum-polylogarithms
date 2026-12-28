"""Compare the contour formula with Gaussian quadrature, including an endpoint pole."""

import itertools
import math

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import ndtr

from check_polylog import U, cross, emax, quadrangulations


def flatten(tree):
    vertex, children = tree
    nodes = [(vertex, tuple(child[0] for child in children if child))]
    for child in children:
        if child:
            nodes.extend(flatten(child))
    return nodes


def branch_word_values(words, side):
    """Integrate all words along a parabola above or below the positive axis."""
    letters = np.array(words, dtype=complex).T
    order, count = letters.shape
    zero = letters == 0
    offsets = 1 - letters

    def derivative(u, values):
        # t=1-exp(-u) resolves the logarithmic endpoint behavior in inner integrals.
        gap = np.exp(-u)
        t = -np.expm1(-u)
        tangent = gap * (1 + side * 1j * (1 - 2 * t))
        denominators = offsets - gap + side * 1j * t * gap
        denominators[zero] = t * (1 + side * 1j * gap)
        integrands = tangent / denominators
        integrands[:-1] *= values[count:].reshape(order - 1, count)
        return integrands.ravel()

    values = np.zeros(order * count, dtype=complex)
    solution = solve_ivp(derivative, (1e-17, 39), values, method="DOP853",
                         rtol=2e-13, atol=1e-15)
    assert solution.success, solution.message
    return solution.y[:count, -1]


def evaluate(points, side):
    """Project onto odd labels and sum the iterated integrals with their coefficients."""
    q = len(points) // 2 - 1
    coefficients = {}
    point_on_locus = False
    for tree in quadrangulations(tuple(range(len(points)))):
        nodes = flatten(tree)
        vertices = [v for v, _ in nodes]
        parities = [(-1)**v[0] for v in vertices]
        base = [1j * cross(points, v)**(e / 2) for v, e in zip(vertices, parities)]
        constraints = [(i, vertices.index(child)) for i, (_, children) in enumerate(nodes)
                       for child in children]
        for d in range(1, q + 1):
            for block in itertools.product(range(d), repeat=q):
                if len(set(block)) < d:
                    continue
                if any(block[i] < block[j] + (parities[i] < 0) for i, j in constraints):
                    continue
                sizes = [block.count(j) for j in range(d)]
                args = [math.prod(base[i] for i in range(q) if block[i] == j)
                        for j in range(d)]
                for signs in itertools.product((1, -1), repeat=d):
                    product = 1
                    word = []
                    for j in range(d - 1, -1, -1):
                        product *= signs[j] * args[j]
                        letter = 1 / product
                        if abs(letter - 1) < 1e-12:
                            point_on_locus = True
                            letter = 1
                        word.extend([0] * (sizes[j] - 1) + [letter])
                    word = tuple(word)
                    coefficient = (1j)**q * math.prod(parities) * math.prod(signs) * (-1)**d / 2**d
                    coefficients[word] = coefficients.get(word, 0) + coefficient
    words = [word for word, c in coefficients.items() if c]
    total = np.dot([coefficients[word] for word in words], branch_word_values(words, side))
    return total * (2 / math.pi)**q, point_on_locus


if __name__ == "__main__":
    u = {0: 1.0}
    for q in range(1, 5):
        points = list(range(2*q+1)) + [2*q+2]
        above, on_locus = evaluate(points, 1)
        below, _ = evaluate(points, -1)
        expected = U(np.diff(points))
        print(f"q={q} endpoint pole={on_locus}: U={above.real:.12f}, "
              f"quadrature error={abs(above - expected):.2e}, "
              f"opposite contour error={abs(above - below):.2e}", flush=True)
        assert abs(above - expected) < 5e-9 and abs(above - below) < 5e-9
        u[q] = above.real
    assert on_locus  # The q=4 test includes an inner letter at the endpoint.
    shifted_points = [-1, *range(1, 9), 10]
    shifted, _ = evaluate(shifted_points, 1)
    shifted_error = abs(shifted - U(np.diff(shifted_points)))
    print(f"q=4, shifted configuration with a pole inside (0, 1): error={shifted_error:.2e}")
    assert shifted_error < 5e-9
    for n in (6, 8, 10, 11):
        exact = quad(lambda x: n * x * np.exp(-x*x/2) / np.sqrt(2*np.pi)
                     * ndtr(x)**(n-1), -10, 10, epsabs=1e-12)[0]
        from_contour = emax(n, u.get)
        print(f"n={n}: mean={from_contour:.12f}, error={abs(from_contour - exact):.2e}")
        assert abs(from_contour - exact) < 5e-7
