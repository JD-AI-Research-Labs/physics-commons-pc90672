"""Finite exact checks for the sign patterns and one mixed transport example."""

from fractions import Fraction as Q
from itertools import combinations, product


def require(condition):
    if not condition:
        raise ArithmeticError("check failed")


def cube(k):
    return list(product((-1, 1), repeat=k))


def test_detunings(t):
    direct = relative = 0
    for v in cube(t):
        for i in range(t):
            w = tuple(-x if j == i else x for j, x in enumerate(v))
            for j in range(t):
                if i != j:
                    require(abs(v[i] * w[j] - v[j] * w[i]) == 2)
                    direct += 1
            for center in cube(t):
                if center == v or center == w:
                    continue
                j = next(j for j in range(t) if i != j and center[j] != v[j])
                a = [x - y for x, y in zip(v, center)]
                b = [x - y for x, y in zip(w, center)]
                require(abs(a[i] * b[j] - a[j] * b[i]) == 4)
                relative += 1
    print("determinants of magnitude 2 and 4:", direct, relative)


def rank(rows):
    # Fraction-free elimination over the integers.
    a = [list(row) for row in rows]
    r = 0
    for col in range(len(a[0])):
        pivot = next((j for j in range(r, len(a)) if a[j][col]), None)
        if pivot is None:
            continue
        a[r], a[pivot] = a[pivot], a[r]
        for j in range(r + 1, len(a)):
            u, v = a[r][col], a[j][col]
            a[j] = [u * x - v * y for x, y in zip(a[j], a[r])]
        r += 1
    return r


def test_planes(k):
    # A sign and its negative generate the same line.
    reps = [v for v in cube(k) if v[0] == 1]
    tested = 0
    for r in range(1, k):
        for basis in combinations(reps, r):
            if rank(basis) != r:
                continue
            tested += 1
            rows = list(zip(*basis))
            repeated = any(u == v or all(x == -y for x, y in zip(u, v))
                           for u, v in combinations(rows, 2))
            count = 2 * sum(rank(basis + (v,)) == r for v in reps)
            require(count <= 2**r)
            require(repeated or count <= 2**r - 1)
    print("ambient dimension", k, "independent bases checked:", tested)


def test_transport():
    # A=diag(-3/2,3/2), V off-diagonal 2. A+V eigenvalues are +/-5/2.
    # Columns of the orthogonal eigenbasis are (2,-1) and (1,2) over sqrt(5).
    a = (-Q(3, 2), Q(3, 2))
    b = (-Q(5, 2), Q(5, 2))
    vectors = ((2, -1), (1, 2))
    for (x, y), z in zip(vectors, b):
        require((a[0]*x + 2*y, 2*x + a[1]*y) == (z*x, z*y))
    mixed = [sum(Q(v[i]**2, 10) * abs(a[i]-z)**p
                 for v, z in zip(vectors, b) for i in (0, 1)) for p in (1, 2)]
    sorted_cost = sum(abs(x-y) for x, y in zip(a, b)) / 2
    require(sorted_cost == 1 and mixed == [Q(8, 5), 4])
    print("sorted absolute, mixed absolute and mixed squared costs:",
          sorted_cost, *mixed)


if __name__ == "__main__":
    test_transport()
    test_detunings(5)
    for k in range(2, 6):
        test_planes(k)
