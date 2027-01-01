"""The two finite calculations of the section "Finite checks".

Exact integer arithmetic, Python standard library only.
Run:  python finite_checks.py
"""
from itertools import product

DIRECTIONS = [(1, 0), (0, 1), (1, 1), (1, -1)]
HARMONICS = [1, 2]


def restricted_norm(array):
    """Squared l2 norm of R(z) = sum of c_a c_b over a+b=z with L(a) != L(b).

    array is a list of (line label, point, coefficient).
    """
    out = {}
    for (la, a, ca), (lb, b, cb) in product(array, repeat=2):
        if la == lb or ca == 0 or cb == 0:
            continue
        z = (a[0] + b[0], a[1] + b[1])
        out[z] = out.get(z, 0) + ca * cb
    return sum(v * v for v in out.values())


def four_direction_array(values):
    array = []
    it = iter(values)
    for line, (d1, d2) in enumerate(DIRECTIONS):
        for h in HARMONICS:
            c = next(it)
            array.append((line, (h * d1, h * d2), c))
            array.append((line, (-h * d1, -h * d2), c))
    return array


def coefficient_check():
    count = violations = largest = 0
    for values in product(range(3), repeat=8):
        array = four_direction_array(values)
        q = restricted_norm(array)
        energy = sum(c * c for _, _, c in array)
        lines = len({line for line, _, c in array if c})
        count += 1
        largest = max(largest, q)
        if q * q > lines ** 3 * energy ** 4:
            violations += 1
    unit = restricted_norm(four_direction_array([1] * 8))
    # one line, unit coefficients at -2, -1, 1, 2
    points = [-2, -1, 1, 2]
    all_products = {}
    for a, b in product(points, repeat=2):
        all_products[a + b] = all_products.get(a + b, 0) + 1
    with_same_line = sum(v * v for v in all_products.values())
    different_only = restricted_norm([(0, (a, 0), 1) for a in points])
    return {
        "assignments": count,
        "violations": violations,
        "largest Q": largest,
        "Q for all coefficients one": unit,
        "one line, different-line sum": different_only,
        "one line, all products": with_same_line,
        "one line, E squared": len(points) ** 2,
    }


def geometry_check():
    retained = failures = deleted_failures = 0
    for s, a, b, j in product((1, 2, 4, 8), range(3), range(-2, 3), (0, 1, 3, 4)):
        for t in range(1, 2 * s):
            for k in range(1, 2 * s):
                if not 2 <= t + k < 2 * s:
                    continue
                for h in range(0, 2 * s):
                    total = (t + k) ** 2 + h ** 2
                    d0 = a * a + b * b
                    if not s * s < total < 4 * s * s:
                        continue
                    if not d0 < k * k + h * h:
                        continue
                    if not 4 * (h * h - d0) - j * s * s <= 4 * (t * t - 2 * b * t - (t + k) ** 2):
                        continue
                    retained += 1
                    excess = max(0, 4 * (h * h - d0) - j * s * s)
                    if excess * excess > 64 * t * t * d0:
                        failures += 1
                    if excess > 0:
                        deleted_failures += 1
    return {
        "tuples": retained,
        "failures of the comparison": failures,
        "failures after deletion": deleted_failures,
    }


if __name__ == "__main__":
    for name, result in (("coefficient check", coefficient_check()),
                         ("geometric check", geometry_check())):
        print(name)
        for key, value in result.items():
            print("  %s: %d" % (key, value))
