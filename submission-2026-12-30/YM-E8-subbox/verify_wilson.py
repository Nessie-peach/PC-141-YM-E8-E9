from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod

assert __debug__

# 计算共享可见链、独立不可见链的两个环乘积的 Haar 积分
nodes = [tuple(sign * int(i == j) for i in range(4))
         for j, sign in product(range(4), (-1, 1))]
for i in range(4):
    assert sum(q[i] for q in nodes) == 0
    for j in range(4):
        assert sum(q[i] * q[j] for q in nodes) == 2 * (i == j)


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def square_projection(mask):
    counts = Counter({(nodes[1], nodes[1]): 1})
    for shared in mask:
        pairs = list(zip(nodes, nodes)) if shared else list(product(nodes, repeat=2))
        updated = Counter()
        for (x, y), n in counts.items():
            for u, v in pairs:
                updated[multiply(x, u), multiply(y, v)] += n
        counts = updated
    return F(sum(4*x[0]*y[0]*n for (x, y), n in counts.items()), sum(counts.values()))


norms = {mask: square_projection(mask) for mask in product((0, 1), repeat=4)}
for x, y in product(norms, repeat=2):
    assert norms[x]*norms[y] == int(all(x) and all(y))
print("SU(2) 共享链双份积分通过 256 对可见方式，只有两片均保留整环时平方范数为一。")


def intervals(size, lengths, start):
    return [{(x + k) % size for k in range(n)} for n, x in zip(lengths, start)]


def move(site, axis, size):
    return tuple((x + (i == axis)) % size for i, x in enumerate(site))


def geometry(size, first, second, start):
    left = intervals(size, first, (0, 0, 0))
    right = intervals(size, second, start)
    common = [x & y for x, y in zip(left, right)]
    lengths = list(map(len, common))
    edges = [sum((x+1) % size in line for x in line) for line in common]
    expected = sum(edges[i]*edges[j]*lengths[3-i-j] for i, j in combinations(range(3), 2))
    boxes = [set(product(*lines)) for lines in (left, right)]
    points = list(product(range(size), repeat=3))
    visible = [{(x, i) for x in box for i in range(3) if move(x, i, size) in box}
               for box in boxes]
    count = 0
    for x in points:
        for i, j in combinations(range(3), 2):
            face = [(x, i), (move(x, i, size), j), (move(x, j, size), i), (x, j)]
            count += prod(norms[tuple(int(e in links) for e in face)] for links in visible)
    assert count == expected and prod(lengths) == len(boxes[0] & boxes[1])
    assert 0 <= 3*prod(lengths) - count <= 12*size**2
    # 枚举在周期球内能遇到不同点归属的所有中心
    for k in (1, 2, 4):
        bad = 0
        for x in points:
            changes = []
            for lines in (left, right):
                values = [{(u+t) % size in line for t in range(-k, k+1)}
                          for u, line in zip(x, lines)]
                changes.append(all(True in s for s in values) and any(False in s for s in values))
            bad += any(changes)
        assert bad <= 24*(k+1)*size**2
    print(f"L={size}，共同点 {prod(lengths)}，共同整面 {count}，与三倍点数相差 {3*prod(lengths)-count}。")


geometry(8, (4, 4, 4), (4, 4, 4), (0, 0, 0))
geometry(8, (4, 4, 4), (4, 4, 4), (2, 0, 0))
geometry(8, (4, 4, 4), (4, 4, 4), (4, 0, 0))
geometry(8, (8, 8, 8), (8, 8, 8), (3, 3, 3))
geometry(7, (6, 5, 7), (6, 6, 6), (3, 4, 6))
geometry(9, (7, 4, 8), (6, 5, 6), (5, 6, 4))
geometry(5, (5, 5, 5), (0, 5, 5), (0, 0, 0))

# 按轴上的可见情况归类，检查边界界限小于总体积的情形
size = 1024
for k in (8, 16, 32):
    histogram = Counter()
    for x in range(size):
        line = {(x+t) % size for t in range(-k, k+1)}
        histogram[tuple(len(line & set(range(start, start+256))) for start in (0, 512))] += 1
    total = 0
    for xyz in product(histogram, repeat=3):
        if any(0 < prod(n) < (2*k+1)**3 for n in zip(*xyz)):
            total += prod(histogram[h] for h in xyz)
    assert total == 2*((256+2*k)**3 - (256-2*k)**3)
    assert total < 24*(k+1)*size**2 < size**3
