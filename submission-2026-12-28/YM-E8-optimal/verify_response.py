from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def angular():
    # 24 个四元数的等权求和，对四次以内的坐标多项式精确。
    points = [tuple(F(sign * (i == j)) for j in range(4))
              for i in range(4) for sign in (-1, 1)]
    points.extend(product((F(-1, 2), F(1, 2)), repeat=4))
    assert len(points) == 24
    for d in range(1, 5):
        for indices in product(range(4), repeat=d):
            actual = sum(prod(v[i] for i in indices) for v in points) / 24
            if any(indices.count(i) % 2 for i in range(4)):
                assert actual == 0
            elif d == 2:
                assert actual == F(1, 4)
            else:
                assert actual == F(1, 8) if len(set(indices)) == 1 else actual == F(1, 24)
    x = [v[0] for v in points]
    first = sum(u**2 for u in x) / 24
    single = sum(u**4 for u in x) / (24 * 6) - first**2 / 2
    contact = F(0)
    for v in points:
        z = [sum(i * j for i, j in zip(u, v)) for u in points]
        second = sum(w**2 for w in z) / 24
        pair = sum(u * w for u, w in zip(x, z)) / 24
        square = sum(u**2 * w**2 for u, w in zip(x, z)) / 24
        assert pair == v[0] / 4
        contact += (square - first * second - 2 * pair**2) / (2 * 24)
    # 坐标轴沿共链取向，三次一阶插入分别对三个路径乘积积分。
    delayed = first**3
    assert single == -F(1, 96) and contact == -delayed == -F(1, 64)
    print("24-cell", first, single, contact, delayed)
    return first, single, contact, delayed


def lattice(shape):
    incident = defaultdict(set)
    faces = set()
    for x in product(*(range(d) for d in shape)):
        def step(j):
            return tuple((t + (i == j)) % shape[i] for i, t in enumerate(x))
        for i, j in combinations(range(4), 2):
            face = frozenset(((x, i), (step(i), j), (step(j), i), (x, j)))
            faces.add(face)
            for edge in face:
                incident[edge].add(face)
    assert len(incident) == 4 * prod(shape) and len(faces) == 6 * prod(shape)
    assert all(len(star) == 6 for star in incident.values())
    # 给定六链边界，逐一枚举能补成另一个基本面的候选。
    loops = 0
    origin = (0, 0, 0, 0)
    for p in faces:
        if sum(site == origin for site, axis in p) != 2:
            continue
        for edge in p:
            star = incident[edge]
            assert len(set().union(*star)) == 19
            for q in star - {p}:
                boundary = p ^ q
                assert len(boundary) == 6
                for link in boundary:
                    fills = [f for f in incident[link] if (f ^ boundary) in faces]
                    assert fills == [p if link in p else q]
                loops += 1
    assert loops == 6 * 4 * 5
    print("torus", shape, len(incident), len(faces), loops)
    return len(incident)


def multiply(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)] for row in left]


def counts(n, s):
    # 逆序扫描更新序号。分别等待命中基本面、六链环、余下基本面。
    transition = [[n-4, 4, 0, 0], [0, n-6, 6, 0], [0, 0, n-4, 4], [0, 0, 0, n]]
    state = [[1, 0, 0, 0]]
    while s:
        if s % 2:
            state = multiply(state, transition)
        s //= 2
        if s:
            transition = multiply(transition, transition)
    return state[0]


def check(n, moments):
    first, single, contact, delayed = moments
    for s in (0, 1, 2, 3, 4, 11, n // 4, n, 4*n, 8*n, 12*n):
        path = counts(n, s)
        total = n**s
        assert sum(path) == total
        touched = total - path[0]
        linear = first * touched
        cubic = (single + 5 * contact) * touched + 5 * delayed * path[3]
        p4, p6 = (n-4)**s, (n-6)**s
        repeated = 4 * s * (n-4)**max(0, s-1)
        assert first * total - linear == F(1, 4) * p4
        assert single * total - cubic == -F(1, 96)*p4 + F(15, 64)*repeated - F(5, 16)*(p4-p6)
        if s == 4*n:
            print("record 1", n, "R", f"{p4/total:.10g}", "C/R", f"{float((single*total-cubic)/p4):.10g}")


moments = angular()
for shape in ((8, 4, 4, 4), (10, 4, 5, 4), (12, 5, 4, 6)):
    check(lattice(shape), moments)
print("33 exact history sums, both orders: passed")
