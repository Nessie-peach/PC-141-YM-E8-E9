from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod


def faces(shape):
    result = {}
    for site in product(*(range(a) for a in shape)):
        def move(d):
            return tuple((s+(i == d)) % shape[i] for i, s in enumerate(site))
        for i, j in combinations(range(len(shape)), 2):
            result[site, i, j] = ((site, i), (move(i), j), (move(j), i), (site, j))
    return result


def verify(shape):
    cells = faces(shape)
    adj = defaultdict(set)
    for p, links in cells.items():
        for link in links:
            adj[link].add(p)
    assert len(adj) == 4*prod(shape)
    assert all(len(group) == 6 for group in adj.values())
    assert all(len(set().union(*(adj[e] for e in links))) == 21 for links in cells.values())
    assert all(len(set().union(*(cells[p] for p in group))) == 19 for group in adj.values())
    for i, j in combinations(range(4), 2):
        root = ((0, 0, 0, 0), i, j)
        closed = set()

        def extend(used, boundary):
            if not boundary:
                closed.add(frozenset(used))
                return
            if len(used) == 8 or len(boundary) > 4*(8-len(used)):
                return
            for p in adj[min(boundary)]-used:
                extend(used | {p}, boundary.symmetric_difference(cells[p]))

        extend({root}, set(cells[root]))
        assert {len(v) for v in closed} == {6}
        assert len(closed) == 4
        assert all(len({a for p in surface for a in p[1:]}) == 3 for surface in closed)
    print(shape, len(cells), len(adj), 6, 4, 0)


def multiply(x, y):
    a, b = abs(x)-1, abs(y)-1
    sign = 1 if x*y > 0 else -1
    if a == b != 0 or (a, b) in ((2, 1), (3, 2), (1, 3)):
        sign *= -1
    return sign*((a ^ b)+1)


def cube():
    surface = {p: links for p, links in faces((2, 2, 2)).items()
               if p[0][p[1]] == p[0][p[2]] == 0}
    edges = set().union(*surface.values())
    tree = set()
    for point in product((0, 1), repeat=3):
        if any(point):
            d = point.index(1)
            tree.add((tuple(0 if i == d else x for i, x in enumerate(point)), d))
    free = sorted(edges-tree)
    assert (len(edges), len(tree), len(free)) == (12, 7, 5)
    total = 0
    for colors in product(range(1, 5), repeat=len(free)):
        values = dict.fromkeys(tree, 1)
        values.update(zip(free, colors))
        result = 1
        for links in surface.values():
            q = 1
            for i, e in enumerate(links):
                v = values[e]
                q = multiply(q, -v if i >= 2 and v != 1 else v)
            result *= q if abs(q) == 1 else 0
        total += result
    moment = F(total, 4**len(free))
    assert moment == F(1, 1024)
    print("cube", moment, "kappa6_per_site", 6*F(5, 64)+4*720*moment)


print("shape faces links roots size6 size8")
for geometry in [(8, 4, 4, 4), (10, 4, 4, 5), (12, 5, 4, 6)]:
    verify(geometry)
cube()
