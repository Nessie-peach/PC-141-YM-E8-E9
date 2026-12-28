from collections import Counter
from fractions import Fraction as F
from itertools import product

# 0 到 3 表示 1,i,j,k，加 4 表示相反数。
group = range(8)
pairs = list(product(group, repeat=2))
values = [-1, 0, 1]
rows = list(product(values, repeat=2))


def multiply(x, y):
    i, j = x % 4, y % 4
    negative = (i == j != 0 or (i, j) in {(2, 1), (3, 2), (1, 3)})
    return x ^ y ^ (4 if negative else 0)


def inverse(x):
    return x if x % 4 == 0 else x ^ 4


def phi(x):
    return int(x == 0) - int(x == 4)


def char(x, axis):
    if axis == 4:
        return phi(x)
    return 1 if axis == 0 or x % 4 in (0, axis) else -1


def matrix():
    return [[0] * 8 for _ in group]


def compose(a, b):
    return [[sum(a[i][k] * b[k][j] for k in group) for j in group] for i in group]


def trace_pair(a, b):
    return sum(a[i][j] * b[j][i] for i, j in pairs)


def check(a):
    # 每行一条空间边固定为 1，另一条为 x。直接求和两条时间链。
    weights = {x: a**(1+phi(x)) for x in group}
    full = matrix()
    marked = {h: matrix() for h in group}
    scalar = {row: matrix() for row in rows}
    for x, y in pairs:
        for u, v in pairs:
            h = multiply(u, inverse(v))
            k = multiply(multiply(multiply(v, y), inverse(u)), inverse(x))
            w = weights[h] * weights[k]
            full[x][y] += w
            marked[h][x][y] += w
            scalar[phi(h), phi(k)][x][y] += w
    half = compose(full, full)
    total = trace_pair(half, half)
    norm = sum(weights.values())
    law = {x: F(weights[x], norm) for x in group}
    r = [sum(law[x] * char(x, i) for x in group) for i in range(5)]
    z = sum(x**8 for x in r)
    # 直接求和含四条空间链和八条时间链，两侧均使用归一 Haar 积分。
    assert F(total, 8**12) == F(norm, 8)**8 * z
    marked_half = {x: compose(marked[x], full) for x in group}
    for x, y in pairs:
        probability = F(trace_pair(marked_half[x], marked_half[y]), total)
        theory = law[x] * law[y] * sum(r[i]**6 * char(x, i) * char(y, i) for i in range(5)) / z
        assert probability == theory, (a, x, y, probability, theory)
    # 不使用单面表示展开计算 8 个迹的全体概率，按迹计数聚合。
    ordered = {p+q: compose(scalar[p], scalar[q]) for p, q in product(rows, repeat=2)}
    buckets = Counter()
    for p, q in product(ordered, repeat=2):
        mass = trace_pair(ordered[p], ordered[q])
        buckets[tuple((p+q).count(x) for x in values), mass] += 1
    one = [sum(law[x] for x in group if phi(x) == v) for v in values]
    mean_char = [[sum(law[x]*char(x, i) for x in group if phi(x) == v) / one[j]
                  for j, v in enumerate(values)] for i in range(5)]
    chi2 = F(0)
    tv = F(0)
    for (counts, mass), count in buckets.items():
        def monomial(v):
            return v[0]**counts[0] * v[1]**counts[1] * v[2]**counts[2]
        free = monomial(one)
        probability = F(mass, total)
        assert probability == free * sum(monomial(v) for v in mean_char) / z
        chi2 += count * (probability-free)**2 / free
        tv += count * abs(probability-free) / 2
    gram = sum(sum(one[i]*x[i]*y[i] for i in range(3))**8
               for x, y in product(mean_char, repeat=2))
    assert sum(buckets.values()) == 3**8 and chi2 == gram/z**2 - 1 and 0 < 4*tv**2 <= chi2
    print(f"权重参数 {a}，64 组双盘和 {sum(buckets.values())} 组整面迹均一致，χ²={float(chi2):.10g}，总变差 {float(tv):.10g}。")


assert all(multiply(x, inverse(x)) == 0 for x in group)
assert all(multiply(x, multiply(y, z)) == multiply(multiply(x, y), z) for x, y, z in product(group, repeat=3))
assert multiply(1, 2) != multiply(2, 1)
for parameter in [2, 5, 11]:
    check(parameter)
