from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

assert __debug__


def shift(site, axis, direction, lengths):
    return tuple((x + (j == axis) * direction) % length
                 for j, (x, length) in enumerate(zip(site, lengths)))


def edge(site, axis, direction, lengths):
    target = shift(site, axis, direction, lengths)
    return target, tuple(sorted((site, target)))


def cycles(lengths):
    # 枚举不重复顶点的闭路，与正向基本面逐一比较
    sites = list(product(*(range(length) for length in lengths)))
    moves = list(product(range(3), (-1, 1)))
    neighbors = {x: [edge(x, *move, lengths) for move in moves] for x in sites}
    counts = Counter()
    faces = set()
    for x in sites:
        for i, j in combinations(range(3), 2):
            site = x
            links = []
            for axis, direction in ((i, 1), (j, 1), (i, -1), (j, -1)):
                site, link = edge(site, axis, direction, lengths)
                links.append(link)
            assert site == x
            faces.add(frozenset(links))
        for y, xy in neighbors[x]:
            assert y != x
            for z, yz in neighbors[y]:
                if z == x:
                    continue
                for w, zw in neighbors[z]:
                    assert w != x
                    if w == y:
                        continue
                    for u, wu in neighbors[w]:
                        if u == x:
                            counts[frozenset((xy, yz, zw, wu))] += 1
    assert set(counts) == faces and set(counts.values()) == {8}
    assert len(faces) == 3 * prod(lengths)
    print(f"空间格 {lengths} 的四边环共 {len(faces)} 个，全部为基本面。")


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def inv(x):
    return (x[0], -x[1], -x[2], -x[3])


def loop(values):
    value = (1, 0, 0, 0)
    for x in values:
        value = mul(value, x)
    return 2 * value[0]


def integral(left, right, nodes):
    # 每个时间链出现两次，八点求积精确到二次
    tables = [{(u, v): mul(mul(mul(x, v), inv(y)), inv(u))[0]
               for u, v in product(nodes, repeat=2)}
              for x, y in zip(left, right)]
    total = sum(prod(tables[k][g[k], g[(k+1) % 4]] for k in range(4))
                for g in product(nodes, repeat=4))
    return F(total, len(nodes)**4)


for lengths in ((5, 5, 5), (5, 6, 7), (8, 6, 6)):
    cycles(lengths)

nodes = [tuple(sign * int(i == j) for i in range(4))
         for j, sign in product(range(4), (-1, 1))]
for i in range(4):
    assert sum(q[i] for q in nodes) == 0
    for j in range(4):
        assert sum(q[i] * q[j] for q in nodes) == 2 * (i == j)

half = [(1, 1, -1, 1), (1, 1, 1, -1), (1, -1, -1, -1), (-1, 1, 1, 1)]
third = [(2, 2, 1, 0), (1, 2, 0, -2), (-2, 0, 2, 1), (0, 1, -2, 2)]
paths = [[nodes[1]] * 4, nodes[1::2], half, third, third[::-1]]
paths.append([nodes[3], nodes[1], nodes[1], nodes[1]])
for path in paths:
    for q in path:
        assert sum(e*e for e in q) in (1, 4, 9)
# 双方等式对每个端点四元数均为一次齐次，省去相同分母
signs = set()
for left, right in product(paths, repeat=2):
    value = integral(left, right, nodes)
    signs.add((value > 0) - (value < 0))
    assert value == F(loop(left) * loop(right), 4**4)
assert signs == {-1, 0, 1}
print(f"时间链 Haar 二次求积通过。{len(paths)**2} 组边界各枚举 {len(nodes)**4} 组，所得系数与式 (7) 一致。")
